/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

#include "reks_arch.h"
#include "reks_layout_hash.h"  // generated: constexpr uint64_t REKS_LAYOUT_HASH

#include "reks_cassette.h"
#include "reks_studio_eval.h"
#include "reks_si_types.h"
#include "reks_math.h"

#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

namespace {

std::filesystem::path catalog_dir() {
    return std::filesystem::path(Process::environment.get_datadir()) / "reks_catalog";
}
std::filesystem::path catalog_blob_path(int N, int M) {
    return catalog_dir() / ("reks" + std::to_string(N) + std::to_string(M) + ".bin");
}

}  // namespace

// Filesystem probe only: must not map or validate the blob here.
bool variant_supported(int N, int M) {
    std::error_code ec;
    return std::filesystem::exists(catalog_blob_path(N, M), ec);
}

// List installed active spaces by scanning reks_catalog/ for reks{N}{M}.bin.
// N == M, so the active-space digits split in half.
std::string supported_variants_str() {
    std::error_code ec;
    std::vector<std::string> found;
    for (const auto& entry : std::filesystem::directory_iterator(catalog_dir(), ec)) {
        const std::string name = entry.path().filename().string();
        if (name.rfind("reks", 0) != 0) continue;
        const auto bin_pos = name.rfind(".bin");
        if (bin_pos == std::string::npos || bin_pos <= 4) continue;
        const std::string nm = name.substr(4, bin_pos - 4);
        if (nm.size() < 2 || nm.size() % 2 != 0) continue;
        if (nm.find_first_not_of("0123456789") != std::string::npos) continue;
        found.push_back("[" + nm.substr(0, nm.size() / 2) + "," + nm.substr(nm.size() / 2) + "]");
    }
    std::sort(found.begin(), found.end());
    std::string out;
    for (size_t i = 0; i < found.size(); ++i) {
        if (i) out += ", ";
        out += found[i];
    }
    return out.empty() ? "(none found in " + catalog_dir().string() + ")" : out;
}

namespace {

// Blob preamble constants; the loader validates them and fails closed on mismatch.
constexpr uint32_t kBlobMagic     = 0x31534B52u;  // 'RKS1'
constexpr uint32_t kBlobVersion   = 8u;
constexpr uint32_t kEndianTag     = 0x04030201u;
// Layout hash from reks_layout.json (build-generated into reks_layout_hash.h).
constexpr uint64_t kReksLayoutHash = REKS_LAYOUT_HASH;
// magic+version+endian+reserved (u32*4) + hash (u64) + blob_size (u64). The reserved
// word puts both 8-byte values on their own alignment and leaves the header 8-aligned.
constexpr size_t   kPreambleSize   = 32;

void validate_preamble(const uint8_t* base, size_t size) {
    // Reject a truncated file before any header read goes out of bounds: the
    // preamble + the fixed CatalogData header must both fit.
    if (size < kPreambleSize + sizeof(CatalogData))
        throw PSIEXCEPTION("REKS catalog blob: file too small (truncated)");
    uint32_t magic, version, endian;
    uint64_t hash, blob_size;
    std::memcpy(&magic,     base + 0,  4);
    std::memcpy(&version,   base + 4,  4);
    std::memcpy(&endian,    base + 8,  4);
    std::memcpy(&hash,      base + 16, 8);
    std::memcpy(&blob_size, base + 24, 8);
    if (magic != kBlobMagic)       throw PSIEXCEPTION("REKS catalog blob: bad magic");
    if (version != kBlobVersion)   throw PSIEXCEPTION("REKS catalog blob: format version mismatch");
    if (endian != kEndianTag)      throw PSIEXCEPTION("REKS catalog blob: endian mismatch");
    if (hash != kReksLayoutHash)   throw PSIEXCEPTION("REKS catalog blob: layout hash mismatch");
    if (blob_size != size)         throw PSIEXCEPTION("REKS catalog blob: size mismatch");
}

// The ten pools the blob numbers per sector: sector b owns the rows between its own
// origin and the next sector's, and the last sector runs to the header count. Every id
// a sector emits into one of these is relative to its origin.
struct SectorPool {
    uint64_t SectorEntry::*origin;
    int64_t  CatalogData::*count;
    const char* name;
};

enum SectorPoolId {
    kSPEVal = 0, kSPFockIdxPart, kSPFockValPart, kSPFockPack,
    kSPEriIdxPart, kSPEriValPart, kSPEriPack, kSPLagrRow, kSPSRow, kSPFonIdx
};

constexpr SectorPool kSectorPools[] = {
    {&SectorEntry::base_e_val,        &CatalogData::n_e_val_pool,     "e_val_pool"},
    {&SectorEntry::base_fock_idxpart, &CatalogData::n_fock_idxpart,   "fock_idxpart"},
    {&SectorEntry::base_fock_valpart, &CatalogData::n_fock_valpart,   "fock_valpart"},
    {&SectorEntry::base_fock_pack,    &CatalogData::n_fock_pack_rows, "fock_pack"},
    {&SectorEntry::base_eri_idxpart,  &CatalogData::n_eri_idxpart,    "eri_idxpart"},
    {&SectorEntry::base_eri_valpart,  &CatalogData::n_eri_valpart,    "eri_valpart"},
    {&SectorEntry::base_eri_pack,     &CatalogData::n_eri_pack_rows,  "eri_pack"},
    {&SectorEntry::base_lagr_row,     &CatalogData::n_lagr_pool,      "lagr_row_pool"},
    {&SectorEntry::base_s_row,        &CatalogData::n_s_row_pool,     "s_row_pool"},
    {&SectorEntry::base_fon_idx,      &CatalogData::n_fon_idx,        "fon_idx"},
};

long long sector_rows(const SectorEntry* se, int n_sectors, int b, const CatalogData* h,
                      SectorPoolId id) {
    const SectorPool& pool = kSectorPools[id];
    const long long lo = static_cast<long long>(se[b].*(pool.origin));
    const long long hi = (b + 1 < n_sectors) ? static_cast<long long>(se[b + 1].*(pool.origin))
                                             : h->*(pool.count);
    return hi - lo;
}

// The origins partition each pool: they start at zero, ascend, and stay inside the
// count the header declares. Everything that rebases an id off them rests on this.
void validate_sector_origins(const SectorEntry* se, int n_sectors, const CatalogData* h) {
    for (const SectorPool& pool : kSectorPools) {
        long long prev = 0;
        for (int b = 0; b < n_sectors; ++b) {
            const long long o = static_cast<long long>(se[b].*(pool.origin));
            if (o < prev || o > h->*(pool.count) || (b == 0 && o != 0))
                throw PSIEXCEPTION(std::string("REKS catalog blob: sector origins of '") +
                                   pool.name + "' do not partition the pool");
            prev = o;
        }
    }
}

// The two dimensions the record strides are computed from. Checked before any stride
// is taken, so a corrupt value cannot wrap the arithmetic below into a stride that
// passes the bounds checks.
void validate_record_dimensions(const CatalogData* h) {
    if (h->n_active_orbitals < 1 || h->n_active_orbitals > kMaxActiveOrb)
        throw PSIEXCEPTION("REKS catalog blob: n_active_orbitals=" +
                           std::to_string(h->n_active_orbitals) + " outside [1, " +
                           std::to_string(kMaxActiveOrb) + "], this build's bound");
    if (h->n_generations < 0 || h->n_generations > kMaxGen)
        throw PSIEXCEPTION("REKS catalog blob: n_generations=" +
                           std::to_string(h->n_generations) + " outside [0, " +
                           std::to_string(kMaxGen) + "], this build's bound");
    // K_i is not stored per pair: it is the CSR row covering the pair, so the row
    // pointer must span every config plus the end marker.
    if (h->n_pair_rows != h->n_configs + 1)
        throw PSIEXCEPTION("REKS catalog blob: n_pair_rows=" +
                           std::to_string(h->n_pair_rows) + ", expected n_configs+1=" +
                           std::to_string(h->n_configs + 1));
}

// Byte stride of the three record pools the blob sizes by its own dimensions rather
// than by a fixed maximum: one occupation byte per active orbital per spin string,
// one window slot per FON generation, one geminal count per FON generation. Mirrors
// reks_layout.json Microstate/DiagDeps/PairShape.
size_t microstate_stride(const CatalogData* h) { return 2u * h->n_active_orbitals + 4u; }
size_t diag_deps_stride(const CatalogData* h)  { return 16u + 16u * h->n_generations; }
size_t pair_shape_stride(const CatalogData* h) { return 32u + 4u * h->n_generations; }

// One int32 of a LEB128 zigzag varint stream: seven value bits per byte, low group
// first, bit 7 set on every byte but the last; the unsigned result unzigzags to the
// signed value. `off` advances past the element. The streams carry int32 pool ids, so
// a delta between two of them spans at most 33 bits -- five groups. The writer codes
// the zigzag over int64, so an element that decodes outside int32 is a stream this
// reader has no room for; that, a stream ending mid-element, and an over-long element
// are all a wrong offset upstream, and fail closed here rather than yielding a
// half-formed value.
int varint_next(const uint8_t* data, uint64_t& off, uint64_t end, const char* what) {
    constexpr int kMaxGroups = 5;
    uint64_t acc = 0;
    int shift = 0;
    for (;;) {
        if (off >= end)
            throw PSIEXCEPTION(std::string("REKS catalog blob: varint stream '") + what +
                               "' ends inside an element");
        const uint8_t byte = data[off++];
        acc |= static_cast<uint64_t>(byte & 0x7Fu) << shift;
        if (byte < 0x80u) break;
        shift += 7;
        if (shift >= 7 * kMaxGroups)
            throw PSIEXCEPTION(std::string("REKS catalog blob: varint element in '") + what +
                               "' exceeds " + std::to_string(kMaxGroups) + " bytes");
    }
    const int64_t v = static_cast<int64_t>((acc >> 1) ^ (~(acc & 1ull) + 1ull));
    if (v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max())
        throw PSIEXCEPTION(std::string("REKS catalog blob: varint element in '") + what +
                           "' is " + std::to_string(v) +
                           ", outside the int32 the pools are indexed at");
    return static_cast<int>(v);
}

// `n` values of one varint window appended to `out`; `delta` decodes first
// differences, the mode every ascending window is written in.
void varint_window(const uint8_t* data, uint64_t& off, uint64_t end, long long n, bool delta,
                   std::vector<int>& out, const char* what) {
    int prev = 0;
    for (long long k = 0; k < n; ++k) {
        int v = varint_next(data, off, end, what);
        if (delta) { v += prev; prev = v; }
        out.push_back(v);
    }
}

// Fail-closed bounds against the mapped blob: `span` for a pool or nested window of
// `count` elements at an absolute byte offset, `str` for a string offset relative to
// the string table. A corrupt-but-right-size blob is rejected at load instead of
// dereferencing out of bounds in the hot loops.
struct BlobBounds {
    uint64_t data_start;
    uint64_t blob_size;
    uint64_t str_room;

    void span(uint64_t off, long long count, size_t elem, const char* what) const {
        if (count <= 0) return;  // absent pool: off==0, accessor returns nullptr
        const uint64_t end = off + static_cast<uint64_t>(count) * elem;
        if (off < data_start || end > blob_size)
            throw PSIEXCEPTION(std::string("REKS catalog blob: pool '") + what + "' out of bounds");
    }
    void str(uint32_t rel, const char* what) const {
        if (rel >= str_room)
            throw PSIEXCEPTION(std::string("REKS catalog blob: string offset '") + what + "' out of bounds");
    }
};

// The string table must be placed before any offset into it can be range-checked.
BlobBounds make_bounds(uint64_t blob_size, const CatalogData* h) {
    const uint64_t data_start = kPreambleSize + sizeof(CatalogData);
    if (h->string_table_off < data_start || h->string_table_off >= blob_size)
        throw PSIEXCEPTION("REKS catalog blob: string_table out of bounds");
    return BlobBounds{ data_start, blob_size, blob_size - h->string_table_off };
}

// Every pool span reachable from the header. Runs before the decode, which reads the
// three variable-stride pools; the windows nested inside those records are checked
// afterwards, off the decoded copies (validate_decoded_records).
void validate_blob_offsets(const uint8_t* base, const BlobBounds& bd, const CatalogData* h) {
    bd.span(h->off_microstates,       h->n_microstates,      microstate_stride(h),          "microstates");
    bd.span(h->off_geminal_templates, h->n_geminals,         sizeof(GeminalTemplate),       "geminal_templates");
    bd.span(h->off_lagrangian_pairs,  h->n_lagrangian_pairs, sizeof(LagrangianPair),        "lagrangian_pairs");
    bd.span(h->off_diag_deps,         h->n_configs,          diag_deps_stride(h),           "diag_deps");
    bd.span(h->off_si_config_names,   h->n_configs,          sizeof(uint32_t),              "si_config_names");
    bd.span(h->off_si_config_defs,    h->has_si_config_defs ? h->n_configs : 0,
                                                             sizeof(uint32_t),              "si_config_defs");
    bd.span(h->off_delta_specs,       h->n_delta_specs,      sizeof(DeltaSpec),             "delta_specs");
    bd.span(h->off_pair_row_ptr,      h->n_pair_rows,        sizeof(int),                   "pair_row_ptr");
    bd.span(h->off_pair_key_j,        h->n_pairs,            sizeof(int),                   "pair_key_j");
    bd.span(h->off_pair_shape,        h->n_pairs,            sizeof(uint32_t),              "pair_shape");
    bd.span(h->off_pair_win_off,      h->n_pairs,            sizeof(uint64_t),              "pair_win_off");
    bd.span(h->off_pair_shapes,       h->n_pair_shapes,      pair_shape_stride(h),          "pair_shapes");
    bd.span(h->off_pair_win_data,     h->pair_win_bytes ? 1 : 0, h->pair_win_bytes,         "pair_win_data");
    bd.span(h->off_fon_pool,          h->n_fon_pool,         sizeof(FonFactor),             "fon_pool");
    bd.span(h->off_fon_idx,           h->n_fon_idx,          sizeof(int),                   "fon_idx");
    bd.span(h->off_fock_idxpart,      h->n_fock_idxpart,     sizeof(coupling::FockIdxPart), "fock_idxpart");
    bd.span(h->off_fock_valpart,      h->n_fock_valpart,     sizeof(coupling::FockValPart), "fock_valpart");
    bd.span(h->off_fock_pack,         h->fock_pack_bytes ? 1 : 0, h->fock_pack_bytes,       "fock_pack");
    bd.span(h->off_eri_idxpart,       h->n_eri_idxpart,      sizeof(coupling::EriIdxPart),  "eri_idxpart");
    bd.span(h->off_eri_valpart,       h->n_eri_valpart,      sizeof(coupling::EriValPart),  "eri_valpart");
    bd.span(h->off_eri_pack,          h->eri_pack_bytes ? 1 : 0, h->eri_pack_bytes,         "eri_pack");
    bd.span(h->off_lagr_row_pool,     h->n_lagr_pool,        sizeof(coupling::LagrTerm),    "lagr_row_pool");
    bd.span(h->off_e_val_pool,        h->n_e_val_pool,       sizeof(coupling::ETermVal),    "e_val_pool");
    bd.span(h->off_s_row_pool,        h->n_s_row_pool,       sizeof(coupling::STerm),       "s_row_pool");
    bd.span(h->off_weight_elems,      h->n_weight_elems,     sizeof(BlockRow),              "weight_elems");
    bd.span(h->off_rdm_elems,         h->n_rdm_elems,        sizeof(BlockRow),              "rdm_elems");
    bd.span(h->off_fon_slot_pool,     h->n_fon_slot_pool,    sizeof(FonSlot),               "fon_slot_pool");
    bd.span(h->off_fon_slot_idx,      h->n_fon_slot_idx,     sizeof(int),                   "fon_slot_idx");
    bd.span(h->off_diag_fon_idx,      h->n_diag_fon_idx,     sizeof(int),                   "diag_fon_idx");
    bd.span(h->off_cell_pq,           h->n_cell_pq,          sizeof(CellPq),                "cell_pq");
    bd.span(h->off_cell_win,          h->n_cell_win,         sizeof(CellWin),               "cell_win");
    bd.span(h->off_cell_pack,         h->n_cell_pack,        sizeof(int),                   "cell_pack");
    bd.span(h->off_term_coeff,        h->n_term_coeff,       sizeof(TermCoeff),             "term_coeff");
    bd.span(h->off_term_win,          h->n_term_win,         sizeof(TermWin),               "term_win");
    bd.span(h->off_term_pack,         h->n_term_pack,        sizeof(int),                   "term_pack");
    bd.span(h->off_sectors,           h->n_sectors,          sizeof(SectorEntry),           "sectors");

    // Per-sector sa_default windows and pool origins (read only after the sectors pool
    // span is validated).
    const auto* secs = reinterpret_cast<const SectorEntry*>(base + h->off_sectors);
    const int n_sectors = static_cast<int>(h->n_sectors);
    for (int b = 0; b < n_sectors; ++b)
        bd.span(secs[b].off_sa_default, secs[b].n_sa_default, sizeof(int), "sector.sa_default");
    validate_sector_origins(secs, n_sectors, h);

    // String offsets of the fixed-stride pools; the microstate labels come with the decode.
    const auto* ds = reinterpret_cast<const DeltaSpec*>(base + h->off_delta_specs);
    for (long long i = 0; i < h->n_delta_specs; ++i) bd.str(ds[i].label_off, "delta.label");
    const auto* names = reinterpret_cast<const uint32_t*>(base + h->off_si_config_names);
    for (long long K = 0; K < h->n_configs; ++K) bd.str(names[K], "si_config_name");
    if (h->has_si_config_defs) {
        const auto* defs = reinterpret_cast<const uint32_t*>(base + h->off_si_config_defs);
        for (long long K = 0; K < h->n_configs; ++K) bd.str(defs[K], "si_config_def");
    }
}

// Read-only mmap of a catalog blob file; every accessor resolves offsets off
// the base pointer.
class MappedBlob {
    const uint8_t* p_ = nullptr;
    size_t         n_ = 0;

  public:
    MappedBlob() = default;
    MappedBlob(const MappedBlob&) = delete;
    MappedBlob& operator=(const MappedBlob&) = delete;
    MappedBlob(MappedBlob&& o) noexcept : p_(o.p_), n_(o.n_) { o.p_ = nullptr; o.n_ = 0; }
    MappedBlob& operator=(MappedBlob&& o) noexcept {
        if (this != &o) {
            reset();
            p_ = o.p_; n_ = o.n_;
            o.p_ = nullptr; o.n_ = 0;
        }
        return *this;
    }
    ~MappedBlob() { reset(); }

    void reset() {
        if (p_ != nullptr) ::munmap(const_cast<uint8_t*>(p_), n_);
        p_ = nullptr;
        n_ = 0;
    }

    void map(const std::string& path) {
        reset();
        const int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0)
            throw PSIEXCEPTION("REKS catalog blob not found: " + path +
                               " (expected an installed reks_catalog/*.bin in the Psi4 data dir)");
        struct stat st {};
        if (::fstat(fd, &st) != 0 || st.st_size <= 0) {
            ::close(fd);
            throw PSIEXCEPTION("REKS catalog blob: cannot size " + path);
        }
        void* addr = ::mmap(nullptr, static_cast<size_t>(st.st_size), PROT_READ, MAP_PRIVATE, fd, 0);
        ::close(fd);  // the mapping keeps its own reference
        if (addr == MAP_FAILED)
            throw PSIEXCEPTION("REKS catalog blob: mmap failed: " + path);
        p_ = static_cast<const uint8_t*>(addr);
        n_ = static_cast<size_t>(st.st_size);
    }

    const uint8_t* data() const { return p_; }
    size_t         size() const { return n_; }
};

struct CatalogRegistryEntry {
    MappedBlob           buf;
    CatalogData          hdr;
    // Decoded copies of the pools the blob sizes by its own dimensions or stores
    // varint-coded. pair_win holds every pair's windows end to end; the record
    // offsets index into it. fock_pack / eri_pack are the two varint columns
    // zipped back into the interleaved (idxpart id, valpart id) rows.
    std::vector<Microstate>             microstates;
    std::vector<DiagDeps>               diag_deps;
    std::vector<coupling::PairCoupling> pairs;
    std::vector<coupling::PairShape>    pair_shapes;
    std::vector<int>                    pair_win;
    std::vector<int>                    fock_pack;
    std::vector<int>                    eri_pack;
};

// One spin string of a microstate record into its fixed-width occupation array; the
// tail up to kMaxActiveOrb stays zero. The width the blob declares bounds the write,
// so it is checked against the array here rather than left to a caller's ordering.
void copy_occupations(std::array<int8_t, kMaxActiveOrb>& dst, const uint8_t* src, int n) {
    if (n < 0 || n > kMaxActiveOrb)
        throw PSIEXCEPTION("REKS catalog blob: microstate string of " + std::to_string(n) +
                           " orbitals exceeds kMaxActiveOrb=" + std::to_string(kMaxActiveOrb) +
                           ", this build's bound");
    for (int k = 0; k < n; ++k) dst[k] = static_cast<int8_t>(src[k]);
}

// Dependency windows of one pair, decoded from its varint block. The block opens with
// the five value channels, so those are stepped over first; `scratch` then holds the
// dependency run the returned spans point into.
PairDepsView decode_pair_deps_impl(const uint8_t* base, uint64_t block_off, uint64_t win_hi,
                                   const coupling::PairShape& sh, std::vector<int>& scratch) {
    scratch.clear();
    uint64_t off = block_off;
    std::vector<int> skip;
    varint_window(base, off, win_hi, 2 * sh.n_e, false, skip, "pair.e_pack");
    varint_window(base, off, win_hi, sh.n_fock,  true,  skip, "pair.fock_idx");
    varint_window(base, off, win_hi, sh.n_lagr,  true,  skip, "pair.lagr_idx");
    varint_window(base, off, win_hi, sh.n_eri,   true,  skip, "pair.eri_idx");
    varint_window(base, off, win_hi, sh.n_s,     true,  skip, "pair.s_idx");

    varint_window(base, off, win_hi, sh.deps.fock_n, true, scratch, "pair.deps.fock");
    for (int g = 0; g < kMaxGen; ++g)
        varint_window(base, off, win_hi, sh.deps.gem_n[g], true, scratch, "pair.deps.gem");
    varint_window(base, off, win_hi, sh.deps.delta_n, true, scratch, "pair.deps.delta");

    size_t at = 0;
    auto take = [&](uint32_t n) {
        const IntSpan sp{ n ? scratch.data() + at : nullptr, static_cast<int>(n) };
        at += n;
        return sp;
    };
    PairDepsView v;
    v.fock_footprint = take(sh.deps.fock_n);
    for (int g = 0; g < kMaxGen; ++g) v.geminal_reads[g] = take(sh.deps.gem_n[g]);
    v.delta_reads = take(sh.deps.delta_n);
    return v;
}

// Widen the variable-stride pools into the fixed-layout records the runtime indexes
// and decode the varint streams. The blob carries n_active_orbitals occupations per
// spin string and one window slot per FON generation it declares; the tail up to
// kMaxActiveOrb / kMaxGen stays zero, which reads as an empty window everywhere it
// is looped over.
void decode_records(CatalogRegistryEntry& e) {
    const uint8_t*     base = e.buf.data();
    const CatalogData* h    = &e.hdr;
    const int n_orb = static_cast<int>(h->n_active_orbitals);
    const int n_gen = static_cast<int>(h->n_generations);
    const size_t ms_stride = microstate_stride(h);
    const size_t dd_stride = diag_deps_stride(h);

    e.microstates.assign(h->n_microstates, Microstate{});
    for (long long i = 0; i < h->n_microstates; ++i) {
        const uint8_t* r = base + h->off_microstates + i * ms_stride;
        Microstate& m = e.microstates[i];
        copy_occupations(m.alpha, r, n_orb);
        copy_occupations(m.beta, r + n_orb, n_orb);
        std::memcpy(&m.label_off, r + 2 * n_orb, sizeof(uint32_t));
    }

    e.diag_deps.assign(h->n_configs, DiagDeps{});
    for (long long K = 0; K < h->n_configs; ++K) {
        const uint8_t* r = base + h->off_diag_deps + K * dd_stride;
        DiagDeps& d = e.diag_deps[K];
        std::memcpy(&d.mw_off, r, 2 * sizeof(uint64_t));
        for (int g = 0; g < n_gen; ++g)
            std::memcpy(&d.gem[g], r + 16 + 16 * g, 2 * sizeof(uint64_t));
    }

    // Shape palette: (has_scaling, the six window counts, one geminal count per
    // generation, the delta count). Checked whole before any count is used, so a
    // corrupt entry cannot drive a decode loop; the same pass measures each shape's
    // block of the window pool, e_pack at two ints per element and the rest at one.
    const int shape_w = 8 + n_gen;
    const size_t shape_stride = pair_shape_stride(h);
    const auto* shapes = h->n_pair_shapes > 0
                             ? reinterpret_cast<const int*>(base + h->off_pair_shapes)
                             : nullptr;
    std::vector<uint64_t> shape_win_len(static_cast<size_t>(h->n_pair_shapes), 0);
    e.pair_shapes.assign(static_cast<size_t>(h->n_pair_shapes), coupling::PairShape{});
    for (long long s = 0; s < h->n_pair_shapes; ++s) {
        const int* row = reinterpret_cast<const int*>(
            reinterpret_cast<const uint8_t*>(shapes) + s * shape_stride);
        if (row[0] != 0 && row[0] != 1)
            throw PSIEXCEPTION("REKS catalog blob: pair shape has_scaling not 0/1");
        for (int k = 1; k < shape_w; ++k)
            if (row[k] < 0)
                throw PSIEXCEPTION("REKS catalog blob: pair shape has a negative count");
        // Value channels only (e/fock/lagr/eri/s): the dependency windows that close
        // the block are decoded on demand and never enter the resident pool.
        uint64_t len = 2ull * static_cast<uint64_t>(row[1]);
        for (int k = 2; k <= 5; ++k) len += static_cast<uint64_t>(row[k]);
        shape_win_len[s] = len;

        // Widen the blob's n_gen geminal counts to kMaxGen; the tail reads as empty.
        coupling::PairShape& ps = e.pair_shapes[s];
        ps.has_scaling = row[0];
        ps.n_e    = row[1];
        ps.n_fock = row[2];
        ps.n_lagr = row[3];
        ps.n_eri  = row[4];
        ps.n_s    = row[5];
        ps.deps.fock_n = static_cast<uint32_t>(row[6]);
        for (int g = 0; g < n_gen; ++g)
            ps.deps.gem_n[g] = static_cast<uint32_t>(row[7 + g]);
        ps.deps.delta_n = static_cast<uint32_t>(row[7 + n_gen]);
    }

    const int n_pairs = static_cast<int>(h->n_pairs);
    const auto* row_ptr  = reinterpret_cast<const int*>(base + h->off_pair_row_ptr);
    const auto* key_j    = n_pairs ? reinterpret_cast<const int*>(base + h->off_pair_key_j) : nullptr;
    const auto* shape_id = n_pairs ? reinterpret_cast<const uint32_t*>(base + h->off_pair_shape) : nullptr;
    const auto* win_off  = n_pairs ? reinterpret_cast<const uint64_t*>(base + h->off_pair_win_off) : nullptr;
    const uint64_t win_lo = h->off_pair_win_data;
    const uint64_t win_hi = win_lo + h->pair_win_bytes;

    // Pair window lengths are already in the palette, so their sum is the pool's
    // exact final size, reserved once before the decode loop below.
    uint64_t total_win = 0;
    for (int p = 0; p < n_pairs; ++p) {
        if (shape_id[p] >= h->n_pair_shapes)
            throw PSIEXCEPTION("REKS catalog blob: pair shape id out of range");
        total_win += shape_win_len[shape_id[p]];
    }

    e.pairs.assign(n_pairs, coupling::PairCoupling{});
    e.pair_win.clear();
    e.pair_win.reserve(total_win);
    std::vector<int> deps_sink;
    for (int p = 0; p < n_pairs; ++p) {
        const coupling::PairShape& ps = e.pair_shapes[shape_id[p]];

        coupling::PairCoupling& pc = e.pairs[p];
        pc.K_j   = key_j[p];
        pc.shape = shape_id[p];
        pc.win_off = e.pair_win.size();
        uint64_t off = win_off[p];
        if (off < win_lo || off > win_hi)
            throw PSIEXCEPTION("REKS catalog blob: pair window offset outside pair_win_data");
        // Windows follow in the order reks_layout.json pair_windows fixes; e_pack is
        // plain-coded and holds two ints per element, every other window is a
        // delta-coded ascending run.
        auto win = [&](int n, bool delta, const char* what) {
            varint_window(base, off, win_hi, n, delta, e.pair_win, what);
        };
        win(2 * ps.n_e, false, "pair.e_pack");
        win(ps.n_fock,  true,  "pair.fock_idx");
        win(ps.n_lagr,  true,  "pair.lagr_idx");
        win(ps.n_eri,   true,  "pair.eri_idx");
        win(ps.n_s,     true,  "pair.s_idx");
        // The dependency windows are decoded but discarded: they close the block, so
        // stepping over them is what makes the tiling check below exact, and cassette
        // construction re-decodes the few it needs (Catalog::pair_deps).
        deps_sink.clear();
        varint_window(base, off, win_hi, ps.deps.fock_n, true, deps_sink, "pair.deps.fock");
        for (int g = 0; g < n_gen; ++g)
            varint_window(base, off, win_hi, ps.deps.gem_n[g], true, deps_sink, "pair.deps.gem");
        varint_window(base, off, win_hi, ps.deps.delta_n, true, deps_sink, "pair.deps.delta");

        // Decoding is the only way to learn where a block ends, so this is also the
        // check that the blocks tile pair_win_data exactly.
        const uint64_t stop = (p + 1 < n_pairs) ? win_off[p + 1] : win_hi;
        if (off != stop)
            throw PSIEXCEPTION("REKS catalog blob: pair " + std::to_string(p) +
                               " decodes to byte " + std::to_string(off) +
                               " but its block ends at " + std::to_string(stop) +
                               "; the window blocks do not tile pair_win_data");
    }

    // Selector rows: the whole idxpart column, then the whole valpart column,
    // zipped into interleaved (idxpart, valpart) rows.
    auto decode_pack = [base](long long rows, uint64_t off0, long long nbytes,
                              std::vector<int>& out, const char* what) {
        out.clear();
        if (rows <= 0) return;
        out.assign(2 * static_cast<size_t>(rows), 0);
        std::vector<int> col;
        col.reserve(static_cast<size_t>(rows));
        uint64_t off = off0;
        const uint64_t end = off0 + static_cast<uint64_t>(nbytes);
        for (int c = 0; c < 2; ++c) {
            col.clear();
            varint_window(base, off, end, rows, true, col, what);
            for (long long t = 0; t < rows; ++t) out[2 * t + c] = col[t];
        }
        if (off != end)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what +
                               "' decodes to byte " + std::to_string(off) +
                               " but its region ends at " + std::to_string(end));
    };
    decode_pack(h->n_fock_pack_rows, h->off_fock_pack, h->fock_pack_bytes,
                e.fock_pack, "fock_pack");
    decode_pack(h->n_eri_pack_rows, h->off_eri_pack, h->eri_pack_bytes,
                e.eri_pack, "eri_pack");
}

// Unbound Catalog over a registry entry; the decoded pools use the null sentinel of
// the blob-resolved ones, so an absent pool reads as nullptr either way.
Catalog bind_catalog(const CatalogRegistryEntry& e) {
    Catalog cat;
    cat.base         = e.buf.data();
    cat.data         = &e.hdr;
    cat.microstates_ = e.microstates.empty() ? nullptr : e.microstates.data();
    cat.diag_deps_   = e.diag_deps.empty()   ? nullptr : e.diag_deps.data();
    cat.pairs_       = e.pairs.empty()       ? nullptr : e.pairs.data();
    cat.pair_shapes_ = e.pair_shapes.empty() ? nullptr : e.pair_shapes.data();
    cat.pair_win_    = e.pair_win.empty()    ? nullptr : e.pair_win.data();
    cat.fock_pack_   = e.fock_pack.empty()   ? nullptr : e.fock_pack.data();
    cat.eri_pack_    = e.eri_pack.empty()    ? nullptr : e.eri_pack.data();
    return cat;
}

// Windows and string offsets carried inside the decoded records.
void validate_decoded_records(const BlobBounds& bd, const CatalogRegistryEntry& e) {
    for (const Microstate& m : e.microstates) bd.str(m.label_off, "microstate.label");
    for (const DiagDeps& d : e.diag_deps) {
        bd.span(d.mw_off, d.mw_n, sizeof(int), "diag.mw");
        for (int g = 0; g < kMaxGen; ++g)
            bd.span(d.gem[g].off, d.gem[g].n, sizeof(int), "diag.gem");
    }
    // A varint window carries no byte span to bound, so what stands in for the span
    // check is the range of the values themselves: every one of them indexes a pool
    // whose size the header declares, and a stream decoded off a wrong offset lands
    // outside it. An id into a sector-numbered pool is bounded by the rows its OWN
    // sector holds, which is the tighter statement and the one the rebasing rests on.
    const CatalogData* h = &e.hdr;
    const SectorEntry* se = reinterpret_cast<const SectorEntry*>(e.buf.data() + h->off_sectors);
    const int n_sectors = static_cast<int>(h->n_sectors);
    const int* win = e.pair_win.data();
    // `owner` names the record the window hangs off -- the pair for the pair windows,
    // the pack row for the selector columns -- so a violation is locatable.
    auto in_range = [](const int* w, long long n, long long lim, const char* what,
                       long long owner) {
        for (long long k = 0; k < n; ++k)
            if (w[k] < 0 || w[k] >= lim)
                throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what +
                                   "' index " + std::to_string(w[k]) +
                                   " outside [0, " + std::to_string(lim) + ") at record " +
                                   std::to_string(owner));
    };
    // The sector table blocks the configs, so walking the CSR rows in order names the
    // sector whose numbering a pair's ids are in without the pair storing K_i.
    const int* row_ptr = reinterpret_cast<const int*>(e.buf.data() + h->off_pair_row_ptr);
    const coupling::PairShape* shapes = e.pair_shapes.data();
    const uint64_t* win_off_col = h->n_pairs > 0
        ? reinterpret_cast<const uint64_t*>(e.buf.data() + h->off_pair_win_off) : nullptr;
    const uint64_t win_hi = h->off_pair_win_data + h->pair_win_bytes;
    std::vector<int> deps_scratch;
    int sec = 0;
    for (long long K_i = 0; K_i + 1 < h->n_pair_rows; ++K_i) {
        while (sec + 1 < n_sectors && se[sec + 1].config_start <= K_i) ++sec;
        const long long n_e_val = sector_rows(se, n_sectors, sec, h, kSPEVal);
        for (int p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
            const coupling::PairRef pr{&e.pairs[p], shapes + e.pairs[p].shape};
            const coupling::PairShape& ps = *pr.sh;
            for (int t = 0; t < ps.n_e; ++t) {
                in_range(win + pr.e_win() + 2 * t,     1, h->n_microstates, "pair.e_pack.L",   p);
                in_range(win + pr.e_win() + 2 * t + 1, 1, n_e_val,          "pair.e_pack.val", p);
            }
            in_range(win + pr.fock_win(), ps.n_fock, sector_rows(se, n_sectors, sec, h, kSPFockPack), "pair.fock_idx", p);
            in_range(win + pr.lagr_win(), ps.n_lagr, sector_rows(se, n_sectors, sec, h, kSPLagrRow),  "pair.lagr_idx", p);
            in_range(win + pr.eri_win(),  ps.n_eri,  sector_rows(se, n_sectors, sec, h, kSPEriPack),  "pair.eri_idx",  p);
            in_range(win + pr.s_win(),    ps.n_s,    sector_rows(se, n_sectors, sec, h, kSPSRow),     "pair.s_idx",    p);
            const PairDepsView pd = decode_pair_deps_impl(e.buf.data(), win_off_col[p], win_hi,
                                                          ps, deps_scratch);
            in_range(pd.fock_footprint.data, pd.fock_footprint.n, h->n_microstates, "pair.deps.fock", p);
            for (int g = 0; g < kMaxGen; ++g)
                in_range(pd.geminal_reads[g].data, pd.geminal_reads[g].n, h->n_geminals, "pair.deps.gem", p);
            in_range(pd.delta_reads.data, pd.delta_reads.n, h->n_delta_specs, "pair.deps.delta", p);
        }
    }
    // A selector row names its two column parts in the numbering of the sector that
    // emitted it, which is the sector whose slice of the pack the row falls in.
    auto check_pack = [&](const std::vector<int>& pack, SectorPoolId row_pool,
                          SectorPoolId idx_pool, SectorPoolId val_pool,
                          const char* idx_what, const char* val_what) {
        for (int b = 0; b < n_sectors; ++b) {
            const long long lo    = static_cast<long long>(se[b].*(kSectorPools[row_pool].origin));
            const long long rows  = sector_rows(se, n_sectors, b, h, row_pool);
            const long long n_idx = sector_rows(se, n_sectors, b, h, idx_pool);
            const long long n_val = sector_rows(se, n_sectors, b, h, val_pool);
            for (long long t = lo; t < lo + rows; ++t) {
                in_range(pack.data() + 2 * t,     1, n_idx, idx_what, t);
                in_range(pack.data() + 2 * t + 1, 1, n_val, val_what, t);
            }
        }
    };
    check_pack(e.fock_pack, kSPFockPack, kSPFockIdxPart, kSPFockValPart,
               "fock_pack.idxpart", "fock_pack.valpart");
    check_pack(e.eri_pack, kSPEriPack, kSPEriIdxPart, kSPEriValPart,
               "eri_pack.idxpart", "eri_pack.valpart");
}

}  // namespace

PairDepsView decode_pair_deps(const uint8_t* base, uint64_t block_off, uint64_t win_hi,
                              const coupling::PairShape& sh, std::vector<int>& scratch) {
    return decode_pair_deps_impl(base, block_off, win_hi, sh, scratch);
}

// FON Hessian is block-diagonal across generations iff each C_L^(K) reads geminals
// from a single generation (cross-gen mixed second derivatives vanish term by term).
// A config spanning two generations makes the cross block nonzero; reject at load.
static void assert_fon_layer_separability(const Catalog& s) {
    const uint8_t* base = s.base;
    for (int K = 0; K < s.data->n_configs; ++K) {
        const DiagDepsView dd = s.diag_deps_view(base, K);
        int n_nonempty = 0;
        for (int gen = 0; gen < kMaxGen; ++gen)
            if (!dd.geminal_reads[gen].empty()) ++n_nonempty;
        if (n_nonempty > 1)
            throw PSIEXCEPTION(
                "make_catalog: config K=" + std::to_string(K) +
                " reads geminals from more than one FON generation; the block-diagonal "
                "FON Hessian invariant the gradient engine (reks_gradient_engine) "
                "depends on does not hold for this catalog");
    }
}

char generation_letter(int gen) {
    static const char letters[kMaxGen] = {'n', 'm', 'u', 'v', 'w', 'x', 'y', 'z'};
    if (gen < 0 || gen >= kMaxGen)
        throw PSIEXCEPTION("generation_letter: gen " + std::to_string(gen) +
                           " out of range [0," + std::to_string(kMaxGen) + ")");
    return letters[gen];
}

std::string fon_array_name(int gen) {
    if (gen == 0) return "REKS FON";
    const char up = static_cast<char>(generation_letter(gen) - 'a' + 'A');
    return std::string("REKS ") + up + "_FON";
}

std::string fon_channel_name(int gen, int run_sector, int scheme) {
    std::string s(1, generation_letter(gen));
    if (scheme >= 0) s += std::to_string(scheme);
    // run_sector 0 adds no suffix: single-sector display stays byte-stable.
    if (run_sector > 0) s += "t" + std::to_string(run_sector);
    return s;
}

// Blob sector index whose spin2 == spin, or throw with the available manifolds.
static int resolve_sector(const Catalog& cat, const std::filesystem::path& path, int spin) {
    const SectorEntry* se = cat.sectors(cat.base);
    std::string avail;
    for (int b = 0; b < cat.data->n_sectors; ++b) {
        if (se[b].spin2 == spin) return b;
        if (b) avail += ", ";
        avail += std::to_string(se[b].spin2);
    }
    throw PSIEXCEPTION("REKS catalog blob " + path.string() + " has no 2S=" +
                       std::to_string(spin) + " spin manifold (available 2S: " + avail + ").");
}

// Loads (or returns the cached) merged (N,M) blob as an unbound Catalog
// (active_sector == -1); caller binds a sector before use.
static Catalog load_catalog_blob(int N, int M) {
    // std::map nodes are pointer-stable; buf.data()/&hdr stay valid for process
    // lifetime. Buffer is immutable after init; reads are lock-free. One merged blob
    // per (N,M) carries every spin sector, so the registry is keyed by (N,M).
    static std::mutex mtx;
    static std::map<std::pair<int, int>, CatalogRegistryEntry> registry;

    std::lock_guard<std::mutex> lock(mtx);
    const auto key = std::make_pair(N, M);
    auto it = registry.find(key);
    const std::filesystem::path path = catalog_blob_path(N, M);
    if (it == registry.end()) {
        CatalogRegistryEntry entry;
        // mmap alignment is page-granular, so it satisfies every double-bearing pool.
        entry.buf.map(path.string());

        // Fail-closed: reject any magic/version/endian/layout-hash/size mismatch.
        validate_preamble(entry.buf.data(), entry.buf.size());
        std::memcpy(&entry.hdr, entry.buf.data() + kPreambleSize, sizeof(CatalogData));
        // The filename is the only binding of bytes to (N,M); cross-check the active-space
        // identity so a mislabeled blob fails closed instead of loading wrong dimensions.
        if (entry.hdr.n_electrons != N)
            throw PSIEXCEPTION("REKS catalog blob: electron-count mismatch for " + path.string() +
                               " (header n_electrons=" + std::to_string(entry.hdr.n_electrons) +
                               ", requested N=" + std::to_string(N) + ")");
        if (entry.hdr.n_active_orbitals != M)
            throw PSIEXCEPTION("REKS catalog blob: active-space mismatch for " + path.string() +
                               " (header n_active_orbitals=" + std::to_string(entry.hdr.n_active_orbitals) +
                               ", requested M=" + std::to_string(M) + ")");
        it = registry.emplace(key, std::move(entry)).first;

        // Fail-closed: every offset reachable from the header must stay inside the blob,
        // then the same for the windows the decoded records carry.
        const uint8_t* base = it->second.buf.data();
        const CatalogData* hd = &it->second.hdr;
        validate_record_dimensions(hd);
        const BlobBounds bounds = make_bounds(static_cast<uint64_t>(it->second.buf.size()), hd);
        validate_blob_offsets(base, bounds, hd);
        decode_records(it->second);
        validate_decoded_records(bounds, it->second);

        // Fail-closed: every 8-aligned (double-bearing) pool start must be aligned.
        auto check8 = [&](uint64_t off, int64_t count) {
            if (count > 0 && (reinterpret_cast<uintptr_t>(base) + off) % 8 != 0)
                throw PSIEXCEPTION("REKS catalog blob: pool misaligned");
        };
        check8(hd->off_term_coeff,   hd->n_term_coeff);
        check8(hd->off_lagr_row_pool, hd->n_lagr_pool);
        check8(hd->off_fock_valpart, hd->n_fock_valpart);
        check8(hd->off_eri_valpart,  hd->n_eri_valpart);
        check8(hd->off_e_val_pool,   hd->n_e_val_pool);
        check8(hd->off_s_row_pool,   hd->n_s_row_pool);

        // FON-layer separability is a whole-blob property (per-config, spans all sectors);
        // validate once at load over the merged config list.
        Catalog whole = bind_catalog(it->second);
        assert_fon_layer_separability(whole);
    }

    return bind_catalog(it->second);
}

Catalog make_catalog(int N, int M, int spin) {
    Catalog cat = load_catalog_blob(N, M);
    cat.active_sector = resolve_sector(cat, catalog_blob_path(N, M), spin);
    return cat;
}

Catalog make_catalog(int N, int M) {
    Catalog cat = load_catalog_blob(N, M);
    cat.active_sector = 0;  // lowest available 2S by sector-table order
    return cat;
}

// Global config indices of the selected sector's block: [config_start, config_start + count).
std::vector<std::vector<int>> default_si_indices(const Catalog& s) {
    const int start = s.sector_config_start();
    const int count = s.sector_config_count();
    std::vector<int> Ks;
    Ks.reserve(count);
    for (int i = 0; i < count; ++i) Ks.push_back(start + i);
    return { std::move(Ks) };
}

std::vector<double> uniform_weights(int n) {
    if (n <= 0) return {};
    return std::vector<double>(static_cast<size_t>(n), 1.0 / static_cast<double>(n));
}

// Global config range to search for names: the bound sector's block, or the whole
// catalog when unbound (active_sector < 0). Returns [begin, end).
static std::pair<int, int> name_scan_range(const Catalog& s) {
    if (s.active_sector < 0) return {0, s.data->n_configs};
    const int start = s.sector_config_start();
    return {start, start + s.sector_config_count()};
}

int find_config_index(const Catalog& s, const std::string& name) {
    std::string upper = name;
    std::transform(upper.begin(), upper.end(), upper.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    const auto [begin, end] = name_scan_range(s);
    for (int K = begin; K < end; ++K) {
        const char* nm = s.si_config_name(K);
        if (nm && upper == nm) return K;
    }
    return -1;
}

std::string config_names_csv(const Catalog& s) {
    const auto [begin, end] = name_scan_range(s);
    std::string out;
    for (int K = begin; K < end; ++K) {
        if (K > begin) out += ", ";
        const char* nm = s.si_config_name(K);
        out += nm ? nm : "";
    }
    return out;
}

std::string config_type_of(const std::string& name) {
    size_t end = name.size();
    while (end > 0 && std::isdigit(static_cast<unsigned char>(name[end - 1]))) --end;
    if (end > 0 && end < name.size() && name[end - 1] == '_') --end;
    return name.substr(0, end);
}

std::string config_types_csv(const Catalog& s) {
    const auto [begin, end] = name_scan_range(s);
    std::vector<std::string> seen;
    for (int K = begin; K < end; ++K) {
        const char* nm = s.si_config_name(K);
        if (!nm) continue;
        std::string ty = config_type_of(nm);
        if (std::find(seen.begin(), seen.end(), ty) == seen.end()) seen.push_back(ty);
    }
    std::string out;
    for (size_t i = 0; i < seen.size(); ++i) {
        if (i) out += ", ";
        out += seen[i];
    }
    return out;
}

std::vector<int> expand_config_token(const Catalog& s, const std::string& token) {
    std::string up = token;
    std::transform(up.begin(), up.end(), up.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    const auto [begin, end] = name_scan_range(s);
    std::vector<int> out;
    if (up == "FULL") {
        out.reserve(end - begin);
        for (int K = begin; K < end; ++K) out.push_back(K);
        return out;
    }
    for (int K = begin; K < end; ++K) {
        const char* nm = s.si_config_name(K);
        if (nm && config_type_of(nm) == up) out.push_back(K);
    }
    return out;
}

int config_index_by_name(const Catalog& s, const std::string& name) {
    const int K = find_config_index(s, name);
    if (K < 0)
        throw PSIEXCEPTION("Unknown REKS config name '" + name +
                           "'. Valid names: " + config_names_csv(s) + ".");
    return K;
}

bool has_diabatic_rdm(const Catalog& cat) {
    return cat.data && cat.data->n_rdm_elems > 0;
}

std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&  cassette) {
    std::set<std::pair<int,int>> pairs;
    const int n_specs = cassette.n_delta_specs();
    for (DeltaKey d : cassette.deltas_active) {
        if (d < 0 || d >= n_specs) continue;
        const DeltaSpec& s = cassette.delta_spec(d);
        // K2b_Fock carries the {-1,-1,-1,-1} sentinel; both ERI forms read a tile.
        if (s.kind == DeltaKind::K2b_Fock) continue;
        int k = s.eri_idx[2];
        int l = s.eri_idx[3];
        if (k > l) std::swap(k, l);
        pairs.emplace(k, l);
    }
    return {pairs.begin(), pairs.end()};
}

std::vector<LagrangianPair> lagrangian_pairs_view(const Catalog& cat) {
    const LagrangianPair* lp = cat.lagrangian_pairs(cat.base);
    return std::vector<LagrangianPair>(lp, lp + cat.data->n_lagrangian_pairs);
}

namespace coupling {

// H_{KL} for one SI coupling pair: sum over e/fock/lagr/eri term classes,
//   each term c_t * prod(FONs_t) * X_t, X_t in {E_L, F_pq, lagrangian, (pq|rs)}.
double eval_pair_H(const PairRef& pair,
                   const int* pair_win,
                   const FonFactor* fon_pool,
                   const int* fon_idx,
                   const FonSlot* slot_pool,
                   const int* slot_idx,
                   const ETermVal* e_val_pool,
                   const FockIdxPart* fock_idxpart,
                   const FockValPart* fock_valpart,
                   const int* fock_pack,
                   const EriIdxPart* eri_idxpart,
                   const EriValPart* eri_valpart,
                   const int* eri_pack,
                   const LagrTerm* lagr_row_pool,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<SharedMatrix>& F_arows_a_L,
                   const std::vector<SharedMatrix>& F_arows_b_L,
                   const std::vector<int>& active_mo_indices,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians,
                   const double* fon_cache) {
    // Resolve the pair's per-channel int windows once (element indices into the pool).
    const PairShape& sh = *pair.sh;
    const int* e_pack   = sh.n_e    ? pair_win + pair.e_win()    : nullptr;
    const int* fock_idx = sh.n_fock ? pair_win + pair.fock_win() : nullptr;
    const int* lagr_idx = sh.n_lagr ? pair_win + pair.lagr_win() : nullptr;
    const int* eri_idx  = sh.n_eri  ? pair_win + pair.eri_win()  : nullptr;
    double v = 0.0;
    for (int t = 0; t < sh.n_e; ++t) {
        const int L = e_pack[2 * t];
        const ETermVal& e = e_val_pool[e_pack[2 * t + 1]];
        v += e.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, e.fon_off, e.fon_n, fons, &f_interp, fon_cache)
               * E_L[L];
    }
    for (int t = 0; t < sh.n_fock; ++t) {
        const FockTerm f = gather_fock(fock_idxpart, fock_valpart, fock_pack,
                                       fock_idx[t]);
        // F_arows: row = f.p (active order), col = active_mo_indices[f.q].
        const double fval = (*F_arows_a_L[f.L])(f.p, active_mo_indices[f.q])
                          - (*F_arows_b_L[f.L])(f.p, active_mo_indices[f.q]);
        v += f.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, f.fon_off, f.fon_n, fons, &f_interp, fon_cache) * fval;
    }
    for (int t = 0; t < sh.n_lagr; ++t) {
        const LagrTerm& w = lagr_row_pool[lagr_idx[t]];
        v += w.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, w.fon_off, w.fon_n, fons, &f_interp, fon_cache)
               * lagrangians[w.w];
    }
    for (int t = 0; t < sh.n_eri; ++t) {
        const EriTerm g = gather_eri(eri_idxpart, eri_valpart, eri_pack,
                                     eri_idx[t]);
        v += g.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, g.fon_off, g.fon_n, fons, &f_interp, fon_cache)
               * active_eri.at(g.p, g.q, g.r, g.s);
    }
    return v;
}

// S_{KL} for one SI overlap pair: sum over pure-FON terms, each term c_t * prod(FONs_t).
double eval_pair_S(const PairRef& pair, const int* pair_win, const FonFactor* fon_pool,
                   const int* fon_idx, const FonSlot* slot_pool, const int* slot_idx,
                   const STerm* s_row_pool, const FONSnapshot& fons,
                   const double* fon_cache) {
    const int* s_idx = pair.sh->n_s ? pair_win + pair.s_win() : nullptr;
    double v = 0.0;
    for (int t = 0; t < pair.sh->n_s; ++t) {
        const STerm& s = s_row_pool[s_idx[t]];
        v += s.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, s.fon_off, s.fon_n, fons, &f_interp, fon_cache);
    }
    return v;
}

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
