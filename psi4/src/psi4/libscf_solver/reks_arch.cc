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
#include "reks_report_level.h"
#include "reks_studio_eval.h"
#include "reks_si_types.h"
#include "reks_math.h"

#include "psi4/psi4-dec.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <atomic>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

namespace coupling {

// The packed value-record field a ValRow (and a LagrTerm) carries: the low
// REKS_COEFF_BITS are the row's index into the coefficient palette, the next
// REKS_FON_N_BITS the length of its FON window, and the sign bit stays clear.
static_assert(REKS_COEFF_BITS + REKS_FON_N_BITS < 32, "value meta leaves the sign bit clear");
constexpr int kCoeffMask = (1 << REKS_COEFF_BITS) - 1;

inline int meta_coeff_id(int meta) { return meta & kCoeffMask; }
inline int meta_fon_n(int meta)    { return meta >> REKS_COEFF_BITS; }

// Reassemble a Fock row from its two sub-pools, selected by the (idxpart_id,
// valpart_id) pack entry, with the coefficient resolved through the palette.
inline FockTerm gather_fock(const FockIdxPart* idxpart, const ValRow* valpart,
                            const int* pack, const Coeff* coeffs, int t) {
    const FockIdxPart& ip = idxpart[pack[2 * t]];
    const ValRow&      vp = valpart[pack[2 * t + 1]];
    return FockTerm{ip.L, ip.p, ip.q, coeffs[meta_coeff_id(vp.meta)].coeff,
                    vp.fon_off, meta_fon_n(vp.meta)};
}

inline EriTerm gather_eri(const EriIdxPart* idxpart, const ValRow* valpart,
                          const int* pack, const Coeff* coeffs, int t) {
    const EriIdxPart& ip = idxpart[pack[2 * t]];
    const ValRow&     vp = valpart[pack[2 * t + 1]];
    return EriTerm{ip.p, ip.q, ip.r, ip.s, coeffs[meta_coeff_id(vp.meta)].coeff,
                   vp.fon_off, meta_fon_n(vp.meta)};
}

}  // namespace coupling

namespace {

std::filesystem::path catalog_dir() {
    return std::filesystem::path(Process::environment.get_datadir()) / "reks_catalog";
}
std::filesystem::path catalog_blob_path(int N, int M) {
    return catalog_dir() / ("reks" + std::to_string(N) + std::to_string(M) + ".bin");
}

}  // namespace

// Must not map or validate the blob here.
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
        if (bin_pos + 4 != name.size()) continue;  // a sidecar beside the blob is not a blob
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
constexpr uint32_t kBlobVersion   = 9u;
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

// The preamble names the file in O(1); the walk over the pools reads every byte of
// it. The walk runs once per file and leaves its verdict beside the blob, keyed on
// what identifies these bytes: walk revision, layout hash, size, mtime. A blob
// whose key differs from the stored one -- regenerated, replaced, truncated -- is walked
// again and the verdict rewritten; deleting the verdict file walks a blob whose bytes
// are suspect for any other reason.
constexpr const char* kVerdictTag = "REKS-CATALOG-WALK";
// Bumping this invalidates every stored verdict; raise it whenever a walk below learns
// to reject something it used to accept.
constexpr unsigned kWalkRevision = 1u;

struct BlobKey {
    uint64_t layout_hash = 0;
    uint64_t size = 0;
    long long mtime = 0;  // 0 = unreadable, never matches and never stored
};

std::filesystem::path verdict_path(const std::filesystem::path& blob) {
    return std::filesystem::path(blob).concat(".walked");
}

BlobKey blob_key(const std::filesystem::path& blob, uint64_t size) {
    std::error_code ec;
    const auto stamp = std::filesystem::last_write_time(blob, ec);
    if (ec) return {kReksLayoutHash, size, 0};
    return {kReksLayoutHash, size, static_cast<long long>(stamp.time_since_epoch().count())};
}

bool verdict_covers(const std::filesystem::path& blob, const BlobKey& key) {
    if (key.mtime == 0) return false;
    std::ifstream in(verdict_path(blob));
    std::string tag;
    unsigned revision = 0;
    uint64_t hash = 0, size = 0;
    long long mtime = 0;
    in >> tag >> revision >> hash >> size >> mtime;
    if (!in) return false;
    return tag == kVerdictTag && revision == kWalkRevision && hash == key.layout_hash &&
           size == key.size && mtime == key.mtime;
}

// Written to a private name and renamed over the verdict: two runs walking the same
// blob at once each see either a whole verdict or none.
void store_verdict(const std::filesystem::path& blob, const BlobKey& key) {
    if (key.mtime == 0) return;
    const std::filesystem::path final_path = verdict_path(blob);
    std::filesystem::path tmp = final_path;
    tmp.concat("." + std::to_string(static_cast<long long>(::getpid())) + ".part");
    std::error_code ec;
    bool wrote = false;
    {
        std::ofstream out(tmp);
        out << kVerdictTag << ' ' << kWalkRevision << ' ' << key.layout_hash << ' '
            << key.size << ' ' << key.mtime << '\n';
        wrote = static_cast<bool>(out);
    }
    if (wrote) {
        std::filesystem::rename(tmp, final_path, ec);
        if (!ec) return;
    }
    const std::string why = ec ? ec.message() : "cannot write " + tmp.string();
    std::filesystem::remove(tmp, ec);
    outfile->Printf(
        "  REKS catalog: the walk passed but its verdict could not be stored at %s (%s);\n"
        "                every run will repeat the walk until that path is writable.\n",
        final_path.string().c_str(), why.c_str());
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
// count the header declares.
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

// The two dimensions the record strides are computed from; checked before any
// stride is taken.
void validate_record_dimensions(const CatalogData* h) {
    if (h->n_active_orbitals < 1 || h->n_active_orbitals > kMaxActiveOrb)
        throw PSIEXCEPTION("REKS catalog blob: n_active_orbitals=" +
                           std::to_string(h->n_active_orbitals) + " outside [1, " +
                           std::to_string(kMaxActiveOrb) + "], this build's bound");
    if (h->n_generations < 0 || h->n_generations > kMaxGen)
        throw PSIEXCEPTION("REKS catalog blob: n_generations=" +
                           std::to_string(h->n_generations) + " outside [0, " +
                           std::to_string(kMaxGen) + "], this build's bound");
    // K_i is not stored per pair: it is the CSR row covering the pair. The row
    // pointer spans every config plus the end marker.
    if (h->n_pair_rows != h->n_configs + 1)
        throw PSIEXCEPTION("REKS catalog blob: n_pair_rows=" +
                           std::to_string(h->n_pair_rows) + ", expected n_configs+1=" +
                           std::to_string(h->n_configs + 1));
}

// Byte stride of the three record pools, sized from the header's own dimensions:
// one occupation byte per active orbital per spin string, one window slot per FON
// generation, one geminal count per FON generation. Mirrors reks_layout.json
// Microstate/DiagDeps/PairShape.
size_t microstate_stride(const CatalogData* h) { return 2u * h->n_active_orbitals; }
size_t diag_deps_stride(const CatalogData* h)  { return 16u + 16u * h->n_generations; }
size_t pair_shape_stride(const CatalogData* h) { return 32u + 4u * h->n_generations; }

// Byte cap of one varint element: five seven-bit groups cover int32 after zigzag.
constexpr int kVarintMaxGroups = 5;

// One int32 of a LEB128 zigzag varint stream: seven value bits per byte, low group
// first, bit 7 set on every byte but the last. Unzigzags via v = (acc>>1) ^ -(acc&1).
// `off` advances past the decoded element.
int varint_next(const uint8_t* data, uint64_t& off, uint64_t end, const char* what) {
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
        if (shift >= 7 * kVarintMaxGroups)
            throw PSIEXCEPTION(std::string("REKS catalog blob: varint element in '") + what +
                               "' exceeds " + std::to_string(kVarintMaxGroups) + " bytes");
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

// Advances `off` past `n` varint elements, parsed but not delta-folded or stored.
void varint_skip(const uint8_t* data, uint64_t& off, uint64_t end, long long n,
                 const char* what) {
    for (long long k = 0; k < n; ++k) varint_next(data, off, end, what);
}

// Fail-closed bounds against the mapped blob: `span` checks a pool or nested window
// of `count` elements at an absolute byte offset; `str` checks a string offset
// relative to the string table.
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
    bd.span(h->off_fock_valpart,      h->n_fock_valpart,     sizeof(coupling::ValRow),      "fock_valpart");
    bd.span(h->off_fock_pack,         h->fock_pack_bytes ? 1 : 0, h->fock_pack_bytes,       "fock_pack");
    bd.span(h->off_eri_idxpart,       h->n_eri_idxpart,      sizeof(coupling::EriIdxPart),  "eri_idxpart");
    bd.span(h->off_eri_valpart,       h->n_eri_valpart,      sizeof(coupling::ValRow),      "eri_valpart");
    bd.span(h->off_eri_pack,          h->eri_pack_bytes ? 1 : 0, h->eri_pack_bytes,         "eri_pack");
    bd.span(h->off_lagr_row_pool,     h->n_lagr_pool,        sizeof(coupling::LagrTerm),    "lagr_row_pool");
    bd.span(h->off_e_val_pool,        h->n_e_val_pool,       sizeof(coupling::ValRow),      "e_val_pool");
    bd.span(h->off_s_row_pool,        h->n_s_row_pool,       sizeof(coupling::ValRow),      "s_row_pool");
    bd.span(h->off_weight_elems,      h->n_weight_elems,     sizeof(WeightRow),             "weight_elems");
    bd.span(h->off_rdm_row_ptr,       h->n_rdm_rows,         sizeof(int),                   "rdm_row_ptr");
    bd.span(h->off_rdm_elems,         h->n_rdm_elems,        sizeof(RdmRow),                "rdm_elems");
    bd.span(h->off_fon_slot_pool,     h->n_fon_slot_pool,    sizeof(FonSlot),               "fon_slot_pool");
    bd.span(h->off_fon_slot_idx,      h->n_fon_slot_idx,     sizeof(int),                   "fon_slot_idx");
    bd.span(h->off_diag_fon_idx,      h->n_diag_fon_idx,     sizeof(int),                   "diag_fon_idx");
    bd.span(h->off_cell_pq,           h->n_cell_pq,          sizeof(CellPq),                "cell_pq");
    // A boundary array holds one entry more than the windows it bounds.
    bd.span(h->off_cell_win,          h->n_cell_win ? h->n_cell_win + 1 : 0, sizeof(int),   "cell_win");
    bd.span(h->off_cell_pack,         h->n_cell_pack,        sizeof(int),                   "cell_pack");
    bd.span(h->off_coeff_pool,        h->n_coeff_pool,       sizeof(Coeff),                 "coeff_pool");
    bd.span(h->off_term_win,          h->n_term_win ? h->n_term_win + 1 : 0, sizeof(int),   "term_win");
    bd.span(h->off_term_pack,         h->n_term_pack,        sizeof(int),                   "term_pack");
    bd.span(h->off_sectors,           h->n_sectors,          sizeof(SectorEntry),           "sectors");

    // Per-sector sa_default windows and pool origins (read only after the sectors pool
    // span is validated).
    const auto* secs = reinterpret_cast<const SectorEntry*>(base + h->off_sectors);
    const int n_sectors = static_cast<int>(h->n_sectors);
    for (int b = 0; b < n_sectors; ++b)
        bd.span(secs[b].off_sa_default, secs[b].n_sa_default, sizeof(int), "sector.sa_default");
    validate_sector_origins(secs, n_sectors, h);

    // String offsets of the fixed-stride pools.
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
    // Widened copies of the three pools the blob stores at its own (variable) stride.
    std::vector<Microstate>             microstates;
    std::vector<DiagDeps>               diag_deps;
    std::vector<coupling::PairShape>    pair_shapes;
};

// One spin string of a microstate record into its fixed-width occupation array; the
// tail up to kMaxActiveOrb stays zero.
void copy_occupations(std::array<int8_t, kMaxActiveOrb>& dst, const uint8_t* src, int n) {
    if (n < 0 || n > kMaxActiveOrb)
        throw PSIEXCEPTION("REKS catalog blob: microstate string of " + std::to_string(n) +
                           " orbitals exceeds kMaxActiveOrb=" + std::to_string(kMaxActiveOrb) +
                           ", this build's bound");
    for (int k = 0; k < n; ++k) dst[k] = static_cast<int8_t>(src[k]);
}

// Elements the five value channels occupy: e_pack is plain-coded at two ints per
// element, the other four are one each.
long long pair_value_elements(const coupling::PairShape& sh) {
    return 2ll * sh.n_e + sh.n_fock + sh.n_lagr + sh.n_eri + sh.n_s;
}

// Widen the three variable-stride pools into the fixed-layout records the runtime
// indexes. The blob carries n_active_orbitals occupations per spin string and one
// window slot per FON generation it declares; the tail up to kMaxActiveOrb / kMaxGen
// stays zero, which reads as an empty window everywhere it is looped over.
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
    }

    e.diag_deps.assign(h->n_configs, DiagDeps{});
    for (long long K = 0; K < h->n_configs; ++K) {
        const uint8_t* r = base + h->off_diag_deps + K * dd_stride;
        DiagDeps& d = e.diag_deps[K];
        std::memcpy(&d.mw_off, r, 2 * sizeof(uint64_t));
        for (int g = 0; g < n_gen; ++g)
            std::memcpy(&d.gem[g], r + 16 + 16 * g, 2 * sizeof(uint64_t));
    }

    // Shape palette: (has_scaling, six window counts, one geminal count per
    // generation, the delta count); checked whole before any count is used.
    const int shape_w = 8 + n_gen;
    const size_t shape_stride = pair_shape_stride(h);
    const auto* shapes = h->n_pair_shapes > 0
                             ? reinterpret_cast<const int*>(base + h->off_pair_shapes)
                             : nullptr;
    e.pair_shapes.assign(static_cast<size_t>(h->n_pair_shapes), coupling::PairShape{});
    for (long long s = 0; s < h->n_pair_shapes; ++s) {
        const int* row = reinterpret_cast<const int*>(
            reinterpret_cast<const uint8_t*>(shapes) + s * shape_stride);
        if (row[0] != 0 && row[0] != 1)
            throw PSIEXCEPTION("REKS catalog blob: pair shape has_scaling not 0/1");
        for (int k = 1; k < shape_w; ++k)
            if (row[k] < 0)
                throw PSIEXCEPTION("REKS catalog blob: pair shape has a negative count");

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

}

// Checks w[0..n) lie in [0, lim). `owner` names the record the index belongs to,
// reported in the exception on failure.
void in_range(const int* w, long long n, long long lim, const char* what,
              long long owner) {
    for (long long k = 0; k < n; ++k)
        if (w[k] < 0 || w[k] >= lim)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what +
                               "' index " + std::to_string(w[k]) +
                               " outside [0, " + std::to_string(lim) + ") at record " +
                               std::to_string(owner));
}

// Unbound Catalog over a registry entry; empty decoded pools null out, the same
// sentinel the blob-resolved pools use.
Catalog bind_catalog(const CatalogRegistryEntry& e) {
    Catalog cat;
    cat.base         = e.buf.data();
    cat.data         = &e.hdr;
    cat.microstates_ = e.microstates.empty() ? nullptr : e.microstates.data();
    cat.diag_deps_   = e.diag_deps.empty()   ? nullptr : e.diag_deps.data();
    cat.pair_shapes_ = e.pair_shapes.empty() ? nullptr : e.pair_shapes.data();
    return cat;
}

// Windows carried inside the decoded records.
void validate_decoded_records(const BlobBounds& bd, const CatalogRegistryEntry& e) {
    for (const DiagDeps& d : e.diag_deps) {
        bd.span(d.mw_off, d.mw_n, sizeof(int), "diag.mw");
        for (int g = 0; g < kMaxGen; ++g)
            bd.span(d.gem[g].off, d.gem[g].n, sizeof(int), "diag.gem");
    }
    // An id into a sector-numbered pool is bounded by the rows its OWN sector holds.
    const CatalogData* h = &e.hdr;
    const SectorEntry* se = reinterpret_cast<const SectorEntry*>(e.buf.data() + h->off_sectors);
    const int n_sectors = static_cast<int>(h->n_sectors);
    // Sector of config K_i found by walking the sector table; pairs do not store
    // their own sector id. Each pair's block is decoded into scratch and discarded,
    // used only for the checks below.
    const uint8_t* base = e.buf.data();
    const int* row_ptr = reinterpret_cast<const int*>(base + h->off_pair_row_ptr);
    const coupling::PairShape* shapes = e.pair_shapes.data();
    const uint32_t* shape_id = h->n_pairs > 0
        ? reinterpret_cast<const uint32_t*>(base + h->off_pair_shape) : nullptr;
    const uint64_t* win_off_col = h->n_pairs > 0
        ? reinterpret_cast<const uint64_t*>(base + h->off_pair_win_off) : nullptr;
    const uint64_t win_lo = h->off_pair_win_data;
    const uint64_t win_hi = win_lo + h->pair_win_bytes;
    // pair_row_ptr partitions [0, n_pairs): non-descending, opening at zero, closing
    // at the pair count.
    if (h->n_pair_rows > 0) {
        for (long long K = 0; K + 1 < h->n_pair_rows; ++K)
            if (row_ptr[K] > row_ptr[K + 1])
                throw PSIEXCEPTION("REKS catalog blob: pair_row_ptr descends at row " +
                                   std::to_string(K));
        if (row_ptr[0] != 0 || row_ptr[h->n_pair_rows - 1] != h->n_pairs)
            throw PSIEXCEPTION("REKS catalog blob: pair_row_ptr spans [" +
                               std::to_string(row_ptr[0]) + ", " +
                               std::to_string(row_ptr[h->n_pair_rows - 1]) +
                               "), expected [0, " + std::to_string(h->n_pairs) + ")");
    }
    // Rows split across OpenMP threads in arbitrary order; each row's sector is
    // resolved from the sector table. Exceptions cannot cross the parallel region:
    // the first failure is captured to a string and rethrown once it closes.
    std::atomic<bool> failed{false};
    std::string first_error;
    // The last row pointer closes the final row and owns no pairs of its own.
    const long long n_pair_rows_owning = h->n_pair_rows - 1;
#pragma omp parallel
    {
        std::vector<int> val_scratch, deps_scratch;
#pragma omp for schedule(dynamic, 64)
        for (long long K_i = 0; K_i < n_pair_rows_owning; ++K_i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                int sec = 0;
                while (sec + 1 < n_sectors && se[sec + 1].config_start <= K_i) ++sec;
                const long long n_e_val = sector_rows(se, n_sectors, sec, h, kSPEVal);
                for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
                    if (shape_id[p] >= h->n_pair_shapes)
                        throw PSIEXCEPTION("REKS catalog blob: pair shape id out of range");
                    const coupling::PairShape& ps = shapes[shape_id[p]];
                    uint64_t off = win_off_col[p];
                    if (off < win_lo || off > win_hi)
                        throw PSIEXCEPTION("REKS catalog blob: pair window offset outside pair_win_data");

                    const coupling::PairValues vw = decode_pair_values(base, off, win_hi, ps, val_scratch);
                    for (int t = 0; t < ps.n_e; ++t) {
                        in_range(vw.e_pack.data + 2 * t,     1, h->n_microstates, "pair.e_pack.L",   p);
                        in_range(vw.e_pack.data + 2 * t + 1, 1, n_e_val,          "pair.e_pack.val", p);
                    }
                    in_range(vw.fock_idx.data, vw.fock_idx.n, sector_rows(se, n_sectors, sec, h, kSPFockPack), "pair.fock_idx", p);
                    in_range(vw.lagr_idx.data, vw.lagr_idx.n, sector_rows(se, n_sectors, sec, h, kSPLagrRow),  "pair.lagr_idx", p);
                    in_range(vw.eri_idx.data,  vw.eri_idx.n,  sector_rows(se, n_sectors, sec, h, kSPEriPack),  "pair.eri_idx",  p);
                    in_range(vw.s_idx.data,    vw.s_idx.n,    sector_rows(se, n_sectors, sec, h, kSPSRow),     "pair.s_idx",    p);

                    const PairDepsView pd = decode_pair_deps(base, off, win_hi, ps, deps_scratch);
                    in_range(pd.fock_footprint.data, pd.fock_footprint.n, h->n_microstates, "pair.deps.fock", p);
                    for (int g = 0; g < kMaxGen; ++g)
                        in_range(pd.geminal_reads[g].data, pd.geminal_reads[g].n, h->n_geminals, "pair.deps.gem", p);
                    in_range(pd.delta_reads.data, pd.delta_reads.n, h->n_delta_specs, "pair.deps.delta", p);

                    // off after decoding is the block's actual end; checked against stop
                    // (the next pair's start) to confirm the blocks tile pair_win_data exactly.
                    const uint64_t stop = (p + 1 < h->n_pairs) ? win_off_col[p + 1] : win_hi;
                    if (off != stop)
                        throw PSIEXCEPTION("REKS catalog blob: pair " + std::to_string(p) +
                                           " decodes to byte " + std::to_string(off) +
                                           " but its block ends at " + std::to_string(stop) +
                                           "; the window blocks do not tile pair_win_data");
                }
            } catch (const std::exception& e) {
                if (!failed.exchange(true)) {
#pragma omp critical
                    first_error = e.what();
                }
            }
        }
    }
    if (failed.load()) throw PSIEXCEPTION(first_error);
}

// Each coupling value row packs (coefficient id, FON window length) into `meta` at
// int offset `lead` within a `stride`-int record, followed by the window start. The
// id indexes the catalog-wide coefficient palette; the window indexes the emitting
// sector's fon_idx rows. LagrTerm rows lead with a pair index, so lead=1 there.
void validate_value_pool(const uint8_t* base, uint64_t off, long long lo, long long hi,
                         int stride, int lead, long long n_coeff, long long n_fon_idx,
                         const char* what) {
    const auto* col = reinterpret_cast<const int*>(base + off);
    for (long long r = lo; r < hi; ++r) {
        const int meta    = col[r * stride + lead];
        const int fon_off = col[r * stride + lead + 1];
        if (meta < 0)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' row " +
                               std::to_string(r) + " has a negative value meta");
        const int cid = coupling::meta_coeff_id(meta);
        if (cid >= n_coeff)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' row " +
                               std::to_string(r) + " names coefficient " +
                               std::to_string(cid) + " outside the palette's " +
                               std::to_string(n_coeff));
        const long long end = static_cast<long long>(fon_off) + coupling::meta_fon_n(meta);
        if (fon_off < 0 || end > n_fon_idx)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' row " +
                               std::to_string(r) + " spans fon_idx [" +
                               std::to_string(fon_off) + ", " + std::to_string(end) +
                               ") outside its sector's " + std::to_string(n_fon_idx));
    }
}

// The five coupling value pools, checked sector by sector against each sector's
// own origin and row count.
void validate_value_pools(const uint8_t* base, const CatalogData* h) {
    const auto* se = reinterpret_cast<const SectorEntry*>(base + h->off_sectors);
    const int n_sectors = static_cast<int>(h->n_sectors);
    struct ValPool { SectorPoolId id; uint64_t CatalogData::*off; int stride, lead; const char* name; };
    static constexpr ValPool kPools[] = {
        {kSPEVal,        &CatalogData::off_e_val_pool,    2, 0, "e_val_pool"},
        {kSPFockValPart, &CatalogData::off_fock_valpart,  2, 0, "fock_valpart"},
        {kSPEriValPart,  &CatalogData::off_eri_valpart,   2, 0, "eri_valpart"},
        {kSPSRow,        &CatalogData::off_s_row_pool,    2, 0, "s_row_pool"},
        {kSPLagrRow,     &CatalogData::off_lagr_row_pool, 3, 1, "lagr_row_pool"},
    };
    for (int b = 0; b < n_sectors; ++b) {
        const long long n_fon_idx = sector_rows(se, n_sectors, b, h, kSPFonIdx);
        for (const ValPool& vp : kPools) {
            const long long lo = static_cast<long long>(se[b].*(kSectorPools[vp.id].origin));
            validate_value_pool(base, h->*(vp.off), lo,
                                lo + sector_rows(se, n_sectors, b, h, vp.id),
                                vp.stride, vp.lead, h->n_coeff_pool, n_fon_idx, vp.name);
        }
    }
}

// A CSR boundary array over `pool_rows`: non-descending, opening at zero, closing
// at the pool it tiles. Window w is [bnd[w], bnd[w+1]).
void validate_window_bounds(const int* bnd, long long n_win, long long pool_rows,
                            const char* what) {
    if (n_win <= 0) return;
    for (long long w = 0; w < n_win; ++w)
        if (bnd[w] > bnd[w + 1])
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what +
                               "' descends at window " + std::to_string(w));
    if (bnd[0] != 0 || bnd[n_win] != pool_rows)
        throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' tiles [" +
                           std::to_string(bnd[0]) + ", " + std::to_string(bnd[n_win]) +
                           "), expected [0, " + std::to_string(pool_rows) + ")");
}

// Block-evaluator pools, two levels of indirection: a cell row selects a (p, q) and
// a Term window, a term row a palette entry and a FON window, a block row a run of
// cells -- each an element index into another pool, not a byte span.
void validate_block_pools(const uint8_t* base, const CatalogData* h) {
    const auto* cell_win = reinterpret_cast<const int*>(base + h->off_cell_win);
    const auto* term_win = reinterpret_cast<const int*>(base + h->off_term_win);
    const auto* cell_pack = reinterpret_cast<const int*>(base + h->off_cell_pack);
    const auto* term_pack = reinterpret_cast<const int*>(base + h->off_term_pack);
    const long long n_cells = h->n_cell_pack / 2;
    const long long n_terms = h->n_term_pack / 2;
    if (h->n_cell_pack % 2 != 0 || h->n_term_pack % 2 != 0)
        throw PSIEXCEPTION("REKS catalog blob: a selector pack holds a half row");

    validate_window_bounds(cell_win, h->n_cell_win, n_terms, "cell_win");
    validate_window_bounds(term_win, h->n_term_win, h->n_diag_fon_idx, "term_win");

    for (long long c = 0; c < n_cells; ++c) {
        in_range(cell_pack + 2 * c,     1, h->n_cell_pq,  "cell_pack.pq",  c);
        in_range(cell_pack + 2 * c + 1, 1, h->n_cell_win, "cell_pack.win", c);
    }
    for (long long t = 0; t < n_terms; ++t) {
        in_range(term_pack + 2 * t,     1, h->n_coeff_pool, "term_pack.coeff", t);
        in_range(term_pack + 2 * t + 1, 1, h->n_term_win,   "term_pack.win",   t);
    }

    // A block row's cell window is (start, count), not a CSR tiling: rows from
    // different configs may name the same cells.
    auto cell_window = [&](int off, int n, long long row, const char* what) {
        if (off < 0 || n < 0 || off + static_cast<long long>(n) > n_cells)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' row " +
                               std::to_string(row) + " spans cells [" +
                               std::to_string(off) + ", " + std::to_string(off + n) +
                               ") outside the " + std::to_string(n_cells) + " it holds");
    };
    const auto* wr = reinterpret_cast<const WeightRow*>(base + h->off_weight_elems);
    for (long long K = 0; K < h->n_weight_elems; ++K)
        cell_window(wr[K].cell_off, wr[K].cell_n, K, "weight_elems");

    if (h->n_rdm_elems <= 0) return;
    // K_i is not stored per row: it is the CSR row covering the row. The pointer
    // partitions [0, n_rdm_elems); K_j ascends within a row.
    if (h->n_rdm_rows != h->n_configs + 1)
        throw PSIEXCEPTION("REKS catalog blob: n_rdm_rows=" +
                           std::to_string(h->n_rdm_rows) + ", expected n_configs+1=" +
                           std::to_string(h->n_configs + 1));
    const auto* ptr = reinterpret_cast<const int*>(base + h->off_rdm_row_ptr);
    for (long long K = 0; K + 1 < h->n_rdm_rows; ++K)
        if (ptr[K] > ptr[K + 1])
            throw PSIEXCEPTION("REKS catalog blob: rdm_row_ptr descends at row " +
                               std::to_string(K));
    if (ptr[0] != 0 || ptr[h->n_rdm_rows - 1] != h->n_rdm_elems)
        throw PSIEXCEPTION("REKS catalog blob: rdm_row_ptr spans [" +
                           std::to_string(ptr[0]) + ", " +
                           std::to_string(ptr[h->n_rdm_rows - 1]) + "), expected [0, " +
                           std::to_string(h->n_rdm_elems) + ")");
    const auto* rr = reinterpret_cast<const RdmRow*>(base + h->off_rdm_elems);
    for (long long K = 0; K + 1 < h->n_rdm_rows; ++K) {
        for (long long r = ptr[K]; r < ptr[K + 1]; ++r) {
            if (rr[r].key_j < 0 || rr[r].key_j >= h->n_configs)
                throw PSIEXCEPTION("REKS catalog blob: rdm_elems row " + std::to_string(r) +
                                   " keys config " + std::to_string(rr[r].key_j) +
                                   ", which the catalog's " + std::to_string(h->n_configs) +
                                   " configs do not hold");
            if (r > ptr[K] && rr[r - 1].key_j >= rr[r].key_j)
                throw PSIEXCEPTION("REKS catalog blob: rdm_elems row " + std::to_string(r) +
                                   " repeats or descends in K_j inside config " +
                                   std::to_string(K));
            cell_window(rr[r].cell_off, rr[r].cell_n, r, "rdm_elems");
        }
    }
}

// One byte chunk of a pack region, pulled forward onto the first element starting
// inside it. `count` elements begin in [begin, next chunk's begin) and `first` is where
// they land on the region's element axis. The region's bytes alone fix all three.
struct PackChunk {
    uint64_t  begin = 0;
    long long count = 0;
    long long first = 0;
};

// What one band adds to a chunk: `sum[c]` folds the deltas of the chunk's elements in
// column c, `org[c]` is the column's running value where the chunk opens.
struct PackBandState {
    long long sum[2]  = {0, 0};
    long long org[2]  = {0, 0};
    bool      decoded = false;
};

// Malformation found inside a parallel pass, raised after it joins: 2 id outside its
// sector sub-pool, 3 running value outside int32.
struct PackFault {
    int       kind   = 0;
    int       column = 0;
    long long row    = 0;
    long long value  = 0;
};

// One varint of a region the element census already proved well formed: no bound test,
// the census guarantees the element closes before the region does.
long long varint_read(const uint8_t* data, uint64_t& off) {
    uint64_t acc = 0;
    int shift = 0;
    for (;;) {
        const uint8_t byte = data[off++];
        acc |= static_cast<uint64_t>(byte & 0x7Fu) << shift;
        if (byte < 0x80u) break;
        shift += 7;
    }
    // zigzag decode: (acc >> 1) xor -(acc & 1), negation done as unsigned wraparound.
    return static_cast<long long>((acc >> 1) ^ (~(acc & 1ull) + 1ull));
}

// A varint closes on a byte with bit 7 clear, so element boundaries are recoverable
// from any byte offset: an element starts at off0 and after every such byte. That makes
// the census possible, and with it the column-1 origin without decoding column 0.
//
// Chunk table of one pack region, built on first use and kept for the process. The
// region's bytes fix the table, so every band decoded from that region reuses it: the
// sweep reads the whole region, which the bands do not. The sweep also carries the
// region's whole-extent checks, and a region that fails one is never tabled.
const std::vector<PackChunk>& pack_census(const uint8_t* base, long long rows, uint64_t off0,
                                          long long nbytes, const char* what) {
    // Nodes are pointer-stable and never erased, so a table stays valid once returned.
    static std::mutex mtx;
    static std::map<std::pair<const uint8_t*, uint64_t>, std::vector<PackChunk>> tables;

    std::lock_guard<std::mutex> lock(mtx);
    const auto key = std::make_pair(base, off0);
    const auto known = tables.find(key);
    if (known != tables.end()) return known->second;

    const uint64_t end = off0 + static_cast<uint64_t>(nbytes);
    if (nbytes <= 0 || base[end - 1] >= 0x80u)
        throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' spans " +
                           std::to_string(nbytes) +
                           " bytes, which do not close an element");

    // Chunks sized for load balance across the pool, not for cache: the sweep below reads
    // every byte, the decode after it touches only the chunks the bands reach.
    constexpr long long kChunkBytes = 1 << 18;
    const int n_chunks = static_cast<int>(
        std::min<long long>(std::max<long long>(1, nbytes / kChunkBytes), 8192));
    std::vector<PackChunk> ch(n_chunks);
    std::vector<int> overlong(n_chunks, 0);
    ch[0].begin = off0;
    for (int k = 1; k < n_chunks; ++k) {
        const uint64_t at = off0 + static_cast<uint64_t>((nbytes * k) / n_chunks);
        uint64_t j = at - 1;
        while (j < end && base[j] >= 0x80u) ++j;
        ch[k].begin = std::max(ch[k - 1].begin, (j < end) ? j + 1 : end);
    }

    // Terminator bytes count the elements a chunk holds, and a run of continuation bytes
    // longer than the cap is the malformation varint_read cannot see.
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n_chunks; ++k) {
        const uint64_t hi = (k + 1 < n_chunks) ? ch[k + 1].begin : end;
        long long cnt = 0;
        int run = 0;
        for (uint64_t j = ch[k].begin; j < hi; ++j) {
            if (base[j] < 0x80u) { ++cnt; run = 0; }
            else if (++run >= kVarintMaxGroups) { overlong[k] = 1; break; }
        }
        ch[k].count = cnt;
    }
    long long total = 0;
    for (int k = 0; k < n_chunks; ++k) {
        if (overlong[k])
            throw PSIEXCEPTION(std::string("REKS catalog blob: varint element in '") + what +
                               "' exceeds " + std::to_string(kVarintMaxGroups) + " bytes");
        ch[k].first = total;
        total += ch[k].count;
    }
    // The sweep found `total` elements; it equals 2 * rows exactly when idxpart
    // and valpart between them close the region with no gap or overrun.
    if (total != 2 * rows)
        throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' holds " +
                           std::to_string(total) + " elements over its " +
                           std::to_string(nbytes) + " bytes, expected 2 * " +
                           std::to_string(rows));
    return tables.emplace(key, std::move(ch)).first->second;
}

// Rows [lo, lo + n) of one selector column, decoded into `out` as interleaved
// (idxpart id, valpart id) pairs. The region holds the full idxpart column then the
// full valpart column, each a delta chain from row 0. Rows [lo, lo+n) are the sector's
// own, so each wanted band is a PREFIX of its column and the chain reaching it is
// self-contained: rows past lo+n carry nothing the sector reads.
void decode_pack_rows(const uint8_t* base, long long rows, uint64_t off0, long long nbytes,
                      long long lo, long long n, long long n_idx, long long n_val,
                      std::vector<int>& out, const char* what) {
    out.clear();
    if (rows <= 0) return;
    if (n < 0 || lo < 0 || lo + n > rows)
        throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "' band [" +
                           std::to_string(lo) + ", " + std::to_string(lo + n) +
                           ") leaves the column's " + std::to_string(rows) + " rows");

    const std::vector<PackChunk>& ch = pack_census(base, rows, off0, nbytes, what);
    if (n == 0) return;
    out.assign(2 * static_cast<size_t>(n), 0);

    const int n_chunks = static_cast<int>(ch.size());
    std::vector<PackBandState> st(n_chunks);
    std::vector<PackFault> fault(n_chunks);
    const long long lim[2] = {n_idx, n_val};
    const char* part[2] = {"idxpart", "valpart"};
    const long long col_lo[2]  = {0, rows};
    const long long want_hi[2] = {lo + n, rows + lo + n};

    // Only the chunks the two bands reach are decoded; values come out relative to the
    // chunk, which the fold below lifts onto the column.
#pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < n_chunks; ++k) {
        const long long g0 = ch[k].first;
        const long long g1 = g0 + ch[k].count;
        if (g1 == g0) continue;
        if (!(g0 < want_hi[0] || (g1 > col_lo[1] && g0 < want_hi[1]))) continue;
        st[k].decoded = true;
        uint64_t off = ch[k].begin;
        long long run[2] = {0, 0};
        for (long long g = g0; g < g1; ++g) {
            const int c = (g < rows) ? 0 : 1;
            const long long t = g - col_lo[c];
            run[c] += varint_read(base, off);
            if (run[c] < std::numeric_limits<int>::min() ||
                run[c] > std::numeric_limits<int>::max()) {
                fault[k] = {3, c, t, run[c]};
                break;
            }
            if (t < lo || t >= lo + n) continue;
            out[2 * (t - lo) + c] = static_cast<int>(run[c]);
        }
        st[k].sum[0] = run[0];
        st[k].sum[1] = run[1];
    }

    // Chunks past a band are never decoded and fold in as zero, and no decoded chunk
    // follows them in that column, so each column's running value stays exact.
    long long acc[2] = {0, 0};
    for (int k = 0; k < n_chunks; ++k) {
        st[k].org[0] = acc[0];
        st[k].org[1] = acc[1];
        acc[0] += st[k].sum[0];
        acc[1] += st[k].sum[1];
    }

    // Each stored id is checked against the sub-pool of the sector the rows belong to.
#pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < n_chunks; ++k) {
        if (!st[k].decoded || fault[k].kind) continue;
        const long long g0 = ch[k].first;
        const long long g1 = g0 + ch[k].count;
        for (int c = 0; c < 2; ++c) {
            // t is this chunk's rows in column c, clipped to the decoded band [lo, lo+n).
            const long long t_lo = std::max(std::max(g0 - col_lo[c], 0LL), lo);
            const long long t_hi = std::min(std::min(g1 - col_lo[c], rows), lo + n);
            for (long long t = t_lo; t < t_hi; ++t) {
                const long long v = out[2 * (t - lo) + c] + st[k].org[c];
                if (v < 0 || v >= lim[c]) {
                    fault[k] = {2, c, t, v};
                    break;
                }
                out[2 * (t - lo) + c] = static_cast<int>(v);
            }
        }
    }
    for (int k = 0; k < n_chunks; ++k) {
        if (fault[k].kind == 2)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "." +
                               part[fault[k].column] + "' index " +
                               std::to_string(fault[k].value) + " outside [0, " +
                               std::to_string(lim[fault[k].column]) + ") at row " +
                               std::to_string(fault[k].row));
        if (fault[k].kind == 3)
            throw PSIEXCEPTION(std::string("REKS catalog blob: '") + what + "." +
                               part[fault[k].column] + "' folds to " +
                               std::to_string(fault[k].value) + " at row " +
                               std::to_string(fault[k].row) +
                               ", outside the int32 the pools are indexed at");
    }
}

}  // namespace

SelectorPacks decode_selector_packs(const Catalog& cat, const SelectorDemand& demand) {
    const uint8_t*     base = cat.base;
    const CatalogData* h    = cat.data;
    const SectorEntry* se = reinterpret_cast<const SectorEntry*>(base + h->off_sectors);
    const int n_sectors = static_cast<int>(h->n_sectors);
    const int b = cat.active_sector;

    // The demand is read off pair windows the load already bounded to the sector's
    // own rows; a demand past them signals a broken invariant.
    auto checked = [&](long long want, SectorPoolId pool, const char* what) {
        const long long have = sector_rows(se, n_sectors, b, h, pool);
        if (want > have)
            throw PSIEXCEPTION(std::string("REKS catalog: SI pool reaches ") +
                               std::to_string(want) + " '" + what + "' rows, sector " +
                               std::to_string(b) + " holds " + std::to_string(have));
        return want;
    };

    // Bounds first: decode_pack_rows takes them as given inside its parallel passes.
    const long long fock_want = checked(demand.fock_rows, kSPFockPack, "fock_pack");
    const long long eri_want  = checked(demand.eri_rows, kSPEriPack, "eri_pack");
    const long long fock_idx_rows = sector_rows(se, n_sectors, b, h, kSPFockIdxPart);
    const long long fock_val_rows = sector_rows(se, n_sectors, b, h, kSPFockValPart);
    const long long eri_idx_rows  = sector_rows(se, n_sectors, b, h, kSPEriIdxPart);
    const long long eri_val_rows  = sector_rows(se, n_sectors, b, h, kSPEriValPart);

    // fock_pack and eri_pack are independent byte regions, decoded one after the
    // other so each decode_pack_rows call spreads across the whole thread pool.
    SelectorPacks p;
    decode_pack_rows(base, h->n_fock_pack_rows, h->off_fock_pack, h->fock_pack_bytes,
                     static_cast<long long>(se[b].base_fock_pack), fock_want,
                     fock_idx_rows, fock_val_rows, p.fock, "fock_pack");
    decode_pack_rows(base, h->n_eri_pack_rows, h->off_eri_pack, h->eri_pack_bytes,
                     static_cast<long long>(se[b].base_eri_pack), eri_want,
                     eri_idx_rows, eri_val_rows, p.eri, "eri_pack");
    return p;
}

void skip_pair_values(const uint8_t* base, uint64_t& off, uint64_t win_hi,
                      const coupling::PairShape& sh) {
    varint_skip(base, off, win_hi, pair_value_elements(sh), "pair.values");
}

coupling::PairValues decode_pair_values(const uint8_t* base, uint64_t& off, uint64_t win_hi,
                                        const coupling::PairShape& sh,
                                        std::vector<int>& scratch) {
    scratch.clear();
    scratch.reserve(static_cast<size_t>(pair_value_elements(sh)));
    // Channel order is the one reks_layout.json pair_windows fixes; e_pack is
    // plain-coded and holds two ints per element, every other window is a delta-coded
    // ascending run.
    varint_window(base, off, win_hi, 2 * sh.n_e, false, scratch, "pair.e_pack");
    varint_window(base, off, win_hi, sh.n_fock,  true,  scratch, "pair.fock_idx");
    varint_window(base, off, win_hi, sh.n_lagr,  true,  scratch, "pair.lagr_idx");
    varint_window(base, off, win_hi, sh.n_eri,   true,  scratch, "pair.eri_idx");
    varint_window(base, off, win_hi, sh.n_s,     true,  scratch, "pair.s_idx");

    size_t at = 0;
    auto take = [&](int n) {
        const IntSpan sp{ n ? scratch.data() + at : nullptr, n };
        at += static_cast<size_t>(n);
        return sp;
    };
    coupling::PairValues v;
    v.e_pack   = take(2 * sh.n_e);
    v.fock_idx = take(sh.n_fock);
    v.lagr_idx = take(sh.n_lagr);
    v.eri_idx  = take(sh.n_eri);
    v.s_idx    = take(sh.n_s);
    return v;
}

PairDepsView decode_pair_deps(const uint8_t* base, uint64_t& off, uint64_t win_hi,
                              const coupling::PairShape& sh, std::vector<int>& scratch) {
    scratch.clear();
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
// (active_sector == -1); a sector must be bound before use.
static Catalog load_catalog_blob(int N, int M) {
    // std::map nodes are pointer-stable; buf.data()/&hdr stay valid for process
    // lifetime. Buffer is immutable after init; reads are lock-free. One merged blob
    // per (N,M) carries every spin sector.
    static std::mutex mtx;
    static std::map<std::pair<int, int>, CatalogRegistryEntry> registry;

    std::lock_guard<std::mutex> lock(mtx);
    const auto key = std::make_pair(N, M);
    auto it = registry.find(key);
    const std::filesystem::path path = catalog_blob_path(N, M);
    if (it == registry.end()) {
        CatalogRegistryEntry entry;
        // mmap's base is page-aligned, so a pool offset that is itself 8-aligned
        // reaches an 8-aligned address.
        entry.buf.map(path.string());

        // Fail-closed: reject any magic/version/endian/layout-hash/size mismatch.
        validate_preamble(entry.buf.data(), entry.buf.size());
        std::memcpy(&entry.hdr, entry.buf.data() + kPreambleSize, sizeof(CatalogData));
        // The filename is the only binding of bytes to (N,M); cross-check the
        // active-space identity against the header.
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

        // The three pool walks below read the whole file; they run only for a blob no
        // verdict beside it covers. Deleting the verdict forces the walk back.
        const BlobKey key = blob_key(path, static_cast<uint64_t>(it->second.buf.size()));
        if (!verdict_covers(path, key)) {
            if (report::reports(2))
                outfile->Printf(
                    "  REKS catalog: walking %s (%.1f GB) once; later runs read its verdict.\n",
                    path.filename().string().c_str(),
                    static_cast<double>(it->second.buf.size()) / 1.0e9);
            validate_decoded_records(bounds, it->second);
            validate_block_pools(base, hd);
            validate_value_pools(base, hd);
            store_verdict(path, key);
        }

        // Fail-closed: the coefficient palette is the one pool that bears a double,
        // so its start must be 8-aligned; every other value pool is a run of int32.
        if (hd->n_coeff_pool > 0 &&
            (reinterpret_cast<uintptr_t>(base) + hd->off_coeff_pool) % 8 != 0)
            throw PSIEXCEPTION("REKS catalog blob: coeff_pool misaligned");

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
    cat.active_sector = 0;
    return cat;
}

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

// Geminal-multiplicity markers of the catalog generator's two-orbital naming
// convention: the marker counts the geminals of its kind, "PPS" names the
// perfectly-paired remainder, a run of "T" the sector's triplet background and
// "SPS" the spin-projection tag.
struct MarkerCount {
    const char* marker;
    int         count;
};
static constexpr MarkerCount kOssMarkers[] = {
    {"OSS", 1}, {"DOSS", 2}, {"TOSS", 3}, {"QOSS", 4}, {"QUOSS", 5},
    {"SOSS", 6}, {"SPOSS", 7}, {"OOSS", 8}, {"NOSS", 9}};
static constexpr MarkerCount kDesMarkers[] = {
    {"DES", 1}, {"DDES", 2}, {"TDES", 3}, {"QDES", 4}, {"QUDES", 5},
    {"SDES", 6}, {"SPDES", 7}, {"ODES", 8}, {"NDES", 9}};

// Geminal counts a config type name carries: Psi_1 (open-shell singlet) and
// Psi_2 (doubly excited closed singlet) multiplicities, plus the SPS tag. A
// spin-projected config is built from one parent expansion and carries no Psi_2
// count, so sps forces n_psi2 to zero.
struct ConfigSignature {
    int  n_psi1 = 0;
    int  n_psi2 = 0;
    bool sps    = false;
};

// Signature of a config type name; false when a part of the name matches no
// marker of the two-orbital convention.
static bool config_signature_of(const std::string& type_name, ConfigSignature& sig) {
    sig = ConfigSignature{};
    std::string up = type_name;
    std::transform(up.begin(), up.end(), up.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    for (size_t pos = 0; pos <= up.size();) {
        const size_t sep  = up.find('_', pos);
        const size_t stop = (sep == std::string::npos) ? up.size() : sep;
        const std::string part = up.substr(pos, stop - pos);
        pos = stop + 1;
        if (part.empty()) return false;
        if (part == "SPS") {
            sig.sps = true;
            continue;
        }
        if (part == "PPS") continue;
        if (part.find_first_not_of('T') == std::string::npos) continue;
        bool matched = false;
        for (const MarkerCount& m : kOssMarkers)
            if (part == m.marker) {
                sig.n_psi1 = m.count;
                matched    = true;
                break;
            }
        if (matched) continue;
        for (const MarkerCount& m : kDesMarkers)
            if (part == m.marker) {
                sig.n_psi2 = m.count;
                matched    = true;
                break;
            }
        if (!matched) return false;
    }
    if (sig.sps) sig.n_psi2 = 0;
    return true;
}

// Pairing schemes of the catalog, numbered 0 .. n-1 over the geminal slots.
static int catalog_n_schemes(const Catalog& s) {
    const GeminalTemplate* gems = s.geminal_templates(s.base);
    if (gems == nullptr) return 0;
    int hi = -1;
    for (int64_t g = 0; g < s.data->n_geminals; ++g) hi = std::max(hi, gems[g].scheme);
    return hi + 1;
}

// Pairing scheme of a config: the scheme of any geminal slot it reads, the slots
// of one config sharing a scheme. Spin-projected configs read no slot and belong
// to no single scheme -- they span all of them -- and get -1; a one-scheme catalog
// leaves nothing to resolve, so everything there is scheme 0.
static int config_scheme_of(const Catalog& s, int K) {
    const GeminalTemplate* gems = s.geminal_templates(s.base);
    if (gems == nullptr) return 0;
    const DiagDepsView dv = s.diag_deps_view(s.base, K);
    for (int gen = 0; gen < kMaxGen; ++gen)
        for (int slot : dv.geminal_reads[gen])
            if (slot >= 0 && slot < s.data->n_geminals) return gems[slot].scheme;
    return catalog_n_schemes(s) == 1 ? 0 : -1;
}

// Name of the scanned block: "the catalog" when unbound, else the active
// sector's 2S manifold.
static std::string scan_range_label(const Catalog& s) {
    if (s.active_sector < 0) return "the catalog";
    return "the 2S=" + std::to_string(s.sector_entry(s.active_sector).spin2) + " manifold";
}

// Which configs of the listed schemes a scheme token keeps. The spin-projected
// family belongs to no single scheme and is the manifold's base: both modes take
// it whole and neither repeats it, which also keeps a one-scheme selection the
// same size whichever scheme it names.
enum class SchemeMode {
    Whole,  ///< single-scheme: the configs of the schemes, plus the base
    Mixed   ///< mixed-scheme: their single excitations, plus every open-shell singlet of the manifold
};

// The scheme tokens, spelled with '-' between the words.
struct SchemeToken {
    const char* base;
    SchemeMode  mode;
};
static constexpr SchemeToken kSchemeTokens[] = {{"MIXED-SCHEME", SchemeMode::Mixed},
                                                {"SINGLE-SCHEME", SchemeMode::Whole}};

// Scheme-token selection over the scanned block, taking the union over the
// listed schemes:
//   single-scheme:N = the configs of scheme N, plus the spin-projected base
//   mixed-scheme:N  = the single-excitation configs of scheme N, every
//                     open-shell-singlet config and the base
static std::vector<int> expand_scheme_token(const Catalog& s, SchemeMode mode,
                                            const std::vector<int>& schemes,
                                            const std::string& token) {
    if (s.data->n_orbitals_per_geminal != 2)
        throw PSIEXCEPTION("REKS config token '" + token + "' needs two-orbital geminals; "
                           "this catalog carries " +
                           std::to_string(s.data->n_orbitals_per_geminal) +
                           " orbitals per geminal and names its configs by sub-pair.");
    const int n_schemes = catalog_n_schemes(s);
    for (int scheme : schemes)
        if (scheme < 0 || scheme >= n_schemes)
            throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                               std::to_string(scheme) + " is outside [0, " +
                               std::to_string(n_schemes) + ") of this catalog.");
    const auto [begin, end] = name_scan_range(s);
    std::vector<int> out;
    for (int K = begin; K < end; ++K) {
        const char* nm = s.si_config_name(K);
        if (nm == nullptr) continue;
        const std::string type = config_type_of(nm);
        ConfigSignature sig;
        if (!config_signature_of(type, sig))
            throw PSIEXCEPTION("REKS config token '" + token + "': config type '" + type +
                               "' carries no geminal-multiplicity marker.");
        const int scheme = config_scheme_of(s, K);
        if (scheme < 0 && !sig.sps)
            throw PSIEXCEPTION("REKS config token '" + token + "': config '" +
                               std::string(nm) +
                               "' reads no geminal and is not spin-projected, so its "
                               "pairing scheme cannot be resolved.");
        const bool in_scheme = std::find(schemes.begin(), schemes.end(), scheme) != schemes.end();
        const bool single_ex = sig.n_psi1 + sig.n_psi2 <= 1;
        const bool open_sing = sig.n_psi1 >= 1 && sig.n_psi2 == 0;
        const bool keep = (mode == SchemeMode::Mixed)
                              ? ((in_scheme && single_ex) || open_sing || sig.sps)
                              : (in_scheme || sig.sps);
        if (keep) out.push_back(K);
    }
    if (out.empty())
        throw PSIEXCEPTION("REKS config token '" + token + "' selects no configuration of " +
                           scan_range_label(s) +
                           ". An empty list declares a manifold without configs.");
    return out;
}

// Case-insensitive match of a whole name against a pattern whose '*' stands for
// any run of characters and '?' for one.
static bool glob_match(const char* pat, const char* str) {
    const char* star = nullptr;
    const char* mark = nullptr;
    auto upper = [](char c) { return static_cast<char>(std::toupper(static_cast<unsigned char>(c))); };
    while (*str != '\0') {
        if (*pat == '?' || (*pat != '\0' && upper(*pat) == upper(*str))) {
            ++pat;
            ++str;
        } else if (*pat == '*') {
            star = pat++;
            mark = str;
        } else if (star != nullptr) {
            pat = star + 1;
            str = ++mark;
        } else {
            return false;
        }
    }
    while (*pat == '*') ++pat;
    return *pat == '\0';
}

std::vector<int> expand_config_token(const Catalog& s, const std::string& token) {
    std::string up = token;
    std::transform(up.begin(), up.end(), up.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    // The spin-projected base, and name patterns.
    const bool is_pattern =
        up.find('*') != std::string::npos || up.find('?') != std::string::npos;
    if (up == "SPS" || is_pattern) {
        const auto [pbegin, pend] = name_scan_range(s);
        std::vector<int> hits;
        for (int K = pbegin; K < pend; ++K) {
            const char* nm = s.si_config_name(K);
            if (nm == nullptr) continue;
            if (is_pattern) {
                if (glob_match(up.c_str(), nm)) hits.push_back(K);
                continue;
            }
            ConfigSignature sig;
            if (config_signature_of(config_type_of(nm), sig) && sig.sps) hits.push_back(K);
        }
        if (hits.empty())
            throw PSIEXCEPTION("REKS config token '" + token + "' matches no configuration of " +
                               scan_range_label(s) + ".");
        return hits;
    }

    // A scheme token is its base followed by the scheme indices, each behind
    // ':', '-', '_' or ',' -- all four equivalent. Config type names carry '_',
    // so the separators are folded on a copy. No index means scheme 0.
    std::string norm = up;
    for (char& c : norm)
        if (c == '_' || c == ':' || c == ',') c = '-';
    for (const SchemeToken& st : kSchemeTokens) {
        const std::string base(st.base);
        if (norm.rfind(base, 0) != 0) continue;
        std::vector<int> schemes;
        for (size_t pos = base.size(); pos < norm.size();) {
            const size_t stop   = norm.find('-', pos + 1);
            const size_t argend = (stop == std::string::npos) ? norm.size() : stop;
            const std::string arg = norm.substr(pos + 1, argend - pos - 1);
            if (norm[pos] != '-' || arg.empty() || arg.size() > 9 ||
                arg.find_first_not_of("0123456789") != std::string::npos)
                throw PSIEXCEPTION("REKS config token '" + token + "': '" + base +
                                   "' takes scheme indices (non-negative integers) behind "
                                   "':', '-', '_' or ',', and nothing else.");
            const int scheme = std::stoi(arg);
            if (std::find(schemes.begin(), schemes.end(), scheme) != schemes.end())
                throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                                   std::to_string(scheme) + " is listed twice.");
            schemes.push_back(scheme);
            pos = argend;
        }
        if (schemes.empty()) schemes.push_back(0);
        return expand_scheme_token(s, st.mode, schemes, token);
    }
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
double eval_pair_H(const PairValues& win,
                   const FonFactor* fon_pool,
                   const int* fon_idx,
                   const FonSlot* slot_pool,
                   const int* slot_idx,
                   const Coeff* coeff_pool,
                   const ValRow* e_val_pool,
                   const FockIdxPart* fock_idxpart,
                   const ValRow* fock_valpart,
                   const int* fock_pack,
                   const EriIdxPart* eri_idxpart,
                   const ValRow* eri_valpart,
                   const int* eri_pack,
                   const LagrTerm* lagr_row_pool,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<int>& fock_aa_row,
                   const std::vector<double>& fock_aa,
                   int n_active,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians,
                   const double* fon_cache) {
    double v = 0.0;
    const int n_e = win.e_pack.n / 2;   // e_pack holds (L, val_id) per element
    for (int t = 0; t < n_e; ++t) {
        const int L = win.e_pack[2 * t];
        const ValRow& e = e_val_pool[win.e_pack[2 * t + 1]];
        v += coeff_pool[meta_coeff_id(e.meta)].coeff
               * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, e.fon_off, meta_fon_n(e.meta), fons, &f_interp, fon_cache)
               * E_L[L];
    }
    for (int t = 0; t < win.fock_idx.n; ++t) {
        const FockTerm f = gather_fock(fock_idxpart, fock_valpart, fock_pack, coeff_pool,
                                       win.fock_idx[t]);
        // Active block of F_MO_a - F_MO_b: row = f.p, column = f.q, both in active order.
        const double fval = fock_aa[static_cast<size_t>(fock_aa_row[f.L]) * n_active * n_active
                                    + static_cast<size_t>(f.p) * n_active + f.q];
        v += f.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, f.fon_off, f.fon_n, fons, &f_interp, fon_cache) * fval;
    }
    for (int t = 0; t < win.lagr_idx.n; ++t) {
        const LagrTerm& w = lagr_row_pool[win.lagr_idx[t]];
        v += coeff_pool[meta_coeff_id(w.meta)].coeff
               * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, w.fon_off, meta_fon_n(w.meta), fons, &f_interp, fon_cache)
               * lagrangians[w.w];
    }
    for (int t = 0; t < win.eri_idx.n; ++t) {
        const EriTerm g = gather_eri(eri_idxpart, eri_valpart, eri_pack, coeff_pool,
                                     win.eri_idx[t]);
        v += g.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, g.fon_off, g.fon_n, fons, &f_interp, fon_cache)
               * active_eri.at(g.p, g.q, g.r, g.s);
    }
    return v;
}

// S_{KL} for one SI overlap pair: sum over pure-FON terms, each term c_t * prod(FONs_t).
double eval_pair_S(const IntSpan& s_idx, const FonFactor* fon_pool,
                   const int* fon_idx, const FonSlot* slot_pool, const int* slot_idx,
                   const Coeff* coeff_pool, const ValRow* s_row_pool,
                   const FONSnapshot& fons, const double* fon_cache) {
    double v = 0.0;
    for (int t = 0; t < s_idx.n; ++t) {
        const ValRow& s = s_row_pool[s_idx[t]];
        v += coeff_pool[meta_coeff_id(s.meta)].coeff
               * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, s.fon_off, meta_fon_n(s.meta), fons, &f_interp, fon_cache);
    }
    return v;
}

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
