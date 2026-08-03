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
#include <cctype>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <tuple>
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
constexpr uint32_t kBlobVersion   = 4u;
constexpr uint32_t kEndianTag     = 0x04030201u;
// Layout hash from reks_layout.json (build-generated into reks_layout_hash.h).
constexpr uint64_t kReksLayoutHash = REKS_LAYOUT_HASH;
constexpr size_t   kPreambleSize   = 24;  // magic+version+endian (u32*3) + hash (u64) + blob_size (u32)

void validate_preamble(const uint8_t* base, size_t size) {
    // Reject a truncated file before any header read goes out of bounds: the
    // preamble + the fixed CatalogData header must both fit.
    if (size < kPreambleSize + sizeof(CatalogData))
        throw PSIEXCEPTION("REKS catalog blob: file too small (truncated)");
    uint32_t magic, version, endian, blob_size;
    uint64_t hash;
    std::memcpy(&magic,     base + 0,  4);
    std::memcpy(&version,   base + 4,  4);
    std::memcpy(&endian,    base + 8,  4);
    std::memcpy(&hash,      base + 12, 8);
    std::memcpy(&blob_size, base + 20, 4);
    if (magic != kBlobMagic)       throw PSIEXCEPTION("REKS catalog blob: bad magic");
    if (version != kBlobVersion)   throw PSIEXCEPTION("REKS catalog blob: format version mismatch");
    if (endian != kEndianTag)      throw PSIEXCEPTION("REKS catalog blob: endian mismatch");
    if (hash != kReksLayoutHash)   throw PSIEXCEPTION("REKS catalog blob: layout hash mismatch");
    if (blob_size != size)         throw PSIEXCEPTION("REKS catalog blob: size mismatch");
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
}

// Byte stride of the three record pools the blob sizes by its own dimensions rather
// than by a fixed maximum: one occupation byte per active orbital per spin string,
// one window slot per FON generation. Mirrors reks_layout.json Microstate/DiagDeps/
// PairDeps.
size_t microstate_stride(const CatalogData* h) { return 2u * h->n_active_orbitals + 4u; }
size_t diag_deps_stride(const CatalogData* h)  { return 8u + 8u * h->n_generations; }
size_t pair_stride(const CatalogData* h)       { return 52u + 8u * (2u + h->n_generations); }

// Fail-closed bounds against the mapped blob: `span` for a pool or nested window of
// `count` elements at an absolute byte offset, `str` for a string offset relative to
// the string table. A corrupt-but-right-size blob is rejected at load instead of
// dereferencing out of bounds in the hot loops.
struct BlobBounds {
    uint64_t data_start;
    uint64_t blob_size;
    uint64_t str_room;

    void span(uint32_t off, long long count, size_t elem, const char* what) const {
        if (count <= 0) return;  // absent pool: off==0, accessor returns nullptr
        const uint64_t end = static_cast<uint64_t>(off) + static_cast<uint64_t>(count) * elem;
        if (off < data_start || end > blob_size)
            throw PSIEXCEPTION(std::string("REKS catalog blob: pool '") + what + "' out of bounds");
    }
    void str(uint32_t rel, const char* what) const {
        if (rel >= str_room)
            throw PSIEXCEPTION(std::string("REKS catalog blob: string offset '") + what + "' out of bounds");
    }
};

// The string table must be placed before any offset into it can be range-checked.
BlobBounds make_bounds(uint32_t blob_size, const CatalogData* h) {
    const uint64_t data_start = kPreambleSize + sizeof(CatalogData);
    if (h->string_table_off < data_start || h->string_table_off >= blob_size)
        throw PSIEXCEPTION("REKS catalog blob: string_table out of bounds");
    return BlobBounds{ data_start, blob_size,
                       static_cast<uint64_t>(blob_size) - h->string_table_off };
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
    bd.span(h->off_b50_pairs,         h->n_b50_pairs,        sizeof(B50Pair),               "b50_pairs");
    bd.span(h->off_pairs,             h->n_pairs,            pair_stride(h),                "pairs");
    bd.span(h->off_fon_pool,          h->n_fon_pool,         sizeof(FonFactor),             "fon_pool");
    bd.span(h->off_fon_idx,           h->n_fon_idx,          sizeof(int),                   "fon_idx");
    bd.span(h->off_fock_idxpart,      h->n_fock_idxpart,     sizeof(coupling::FockIdxPart), "fock_idxpart");
    bd.span(h->off_fock_valpart,      h->n_fock_valpart,     sizeof(coupling::FockValPart), "fock_valpart");
    bd.span(h->off_fock_pack,         h->n_fock_pack,        sizeof(int),                   "fock_pack");
    bd.span(h->off_eri_idxpart,       h->n_eri_idxpart,      sizeof(coupling::EriIdxPart),  "eri_idxpart");
    bd.span(h->off_eri_valpart,       h->n_eri_valpart,      sizeof(coupling::EriValPart),  "eri_valpart");
    bd.span(h->off_eri_pack,          h->n_eri_pack,         sizeof(int),                   "eri_pack");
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

    // Per-sector sa_default windows (read only after the sectors pool span is validated).
    const auto* secs = reinterpret_cast<const SectorEntry*>(base + h->off_sectors);
    for (int b = 0; b < h->n_sectors; ++b)
        bd.span(secs[b].off_sa_default, secs[b].n_sa_default, sizeof(int), "sector.sa_default");

    // String offsets of the fixed-stride pools; the microstate labels come with the decode.
    const auto* ds = reinterpret_cast<const DeltaSpec*>(base + h->off_delta_specs);
    for (int i = 0; i < h->n_delta_specs; ++i) bd.str(ds[i].label_off, "delta.label");
    const auto* names = reinterpret_cast<const uint32_t*>(base + h->off_si_config_names);
    for (int K = 0; K < h->n_configs; ++K) bd.str(names[K], "si_config_name");
    if (h->has_si_config_defs) {
        const auto* defs = reinterpret_cast<const uint32_t*>(base + h->off_si_config_defs);
        for (int K = 0; K < h->n_configs; ++K) bd.str(defs[K], "si_config_def");
    }
}

struct CatalogRegistryEntry {
    std::vector<uint8_t> buf;
    CatalogData          hdr;
    // Decoded copies of the pools the blob sizes by its own dimensions.
    std::vector<Microstate>             microstates;
    std::vector<DiagDeps>               diag_deps;
    std::vector<coupling::PairCoupling> pairs;
};

// Widen the three variable-stride pools into the fixed-layout records the runtime
// indexes. The blob carries n_active_orbitals occupations per spin string and one
// window slot per FON generation it declares; the tail up to kMaxActiveOrb / kMaxGen
// stays zero, which reads as an empty window everywhere it is looped over.
void decode_records(CatalogRegistryEntry& e) {
    const uint8_t*     base = e.buf.data();
    const CatalogData* h    = &e.hdr;
    const int n_orb = h->n_active_orbitals;
    const int n_gen = h->n_generations;
    const size_t ms_stride = microstate_stride(h);
    const size_t dd_stride = diag_deps_stride(h);
    const size_t pc_stride = pair_stride(h);

    e.microstates.assign(h->n_microstates, Microstate{});
    for (int i = 0; i < h->n_microstates; ++i) {
        const uint8_t* r = base + h->off_microstates + i * ms_stride;
        Microstate& m = e.microstates[i];
        for (int k = 0; k < n_orb; ++k) {
            m.alpha[k] = static_cast<int8_t>(r[k]);
            m.beta[k]  = static_cast<int8_t>(r[n_orb + k]);
        }
        std::memcpy(&m.label_off, r + 2 * n_orb, sizeof(uint32_t));
    }

    e.diag_deps.assign(h->n_configs, DiagDeps{});
    for (int K = 0; K < h->n_configs; ++K) {
        const uint8_t* r = base + h->off_diag_deps + K * dd_stride;
        DiagDeps& d = e.diag_deps[K];
        std::memcpy(&d.mw_off, r, 2 * sizeof(uint32_t));
        for (int g = 0; g < n_gen; ++g)
            std::memcpy(&d.gem[g], r + 8 + 8 * g, 2 * sizeof(uint32_t));
    }

    e.pairs.assign(h->n_pairs, coupling::PairCoupling{});
    for (int p = 0; p < h->n_pairs; ++p) {
        const uint8_t* r = base + h->off_pairs + p * pc_stride;
        coupling::PairCoupling& pc = e.pairs[p];
        // K_i .. n_s: same 13 four-byte words in the blob and in the struct.
        std::memcpy(&pc, r, offsetof(coupling::PairCoupling, deps));
        const uint8_t* d = r + offsetof(coupling::PairCoupling, deps);
        std::memcpy(&pc.deps.fock_off, d, 2 * sizeof(uint32_t));
        for (int g = 0; g < n_gen; ++g)
            std::memcpy(&pc.deps.gem[g], d + 8 + 8 * g, 2 * sizeof(uint32_t));
        std::memcpy(&pc.deps.delta_off, d + 8 + 8 * n_gen, 2 * sizeof(uint32_t));
    }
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
    for (const coupling::PairCoupling& pc : e.pairs) {
        bd.span(pc.e_off,    2LL * pc.n_e, sizeof(int), "pair.e_pack");
        bd.span(pc.fock_off, pc.n_fock,    sizeof(int), "pair.fock_idx");
        bd.span(pc.lagr_off, pc.n_lagr,    sizeof(int), "pair.lagr_idx");
        bd.span(pc.eri_off,  pc.n_eri,     sizeof(int), "pair.eri_idx");
        bd.span(pc.s_off,    pc.n_s,       sizeof(int), "pair.s_idx");
        bd.span(pc.deps.fock_off, pc.deps.fock_n, sizeof(int), "pair.deps.fock");
        for (int g = 0; g < kMaxGen; ++g)
            bd.span(pc.deps.gem[g].off, pc.deps.gem[g].n, sizeof(int), "pair.deps.gem");
        bd.span(pc.deps.delta_off, pc.deps.delta_n, sizeof(int), "pair.deps.delta");
    }
}

}  // namespace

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
        std::ifstream f(path, std::ios::binary | std::ios::ate);
        if (!f)
            throw PSIEXCEPTION("REKS catalog blob not found: " + path.string() +
                               " (expected an installed reks_catalog/*.bin in the Psi4 data dir)");
        const std::streamsize size = f.tellg();
        f.seekg(0, std::ios::beg);
        CatalogRegistryEntry entry;
        // Default allocator alignment (>=8 bytes) is sufficient for all double-bearing pools.
        entry.buf.resize(static_cast<size_t>(size));
        if (!f.read(reinterpret_cast<char*>(entry.buf.data()), size))
            throw PSIEXCEPTION("REKS catalog blob: read failed: " + path.string());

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
        const BlobBounds bounds = make_bounds(static_cast<uint32_t>(it->second.buf.size()), hd);
        validate_blob_offsets(base, bounds, hd);
        decode_records(it->second);
        validate_decoded_records(bounds, it->second);

        // Fail-closed: every 8-aligned (double-bearing) pool start must be aligned.
        auto check8 = [&](uint32_t off, int count) {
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
double eval_pair_H(const PairCoupling& pair,
                   const uint8_t* base,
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
                   const std::vector<double>& lagrangians) {
    // Resolve the pair's per-channel int windows once (KIND-1 absolute byte offsets).
    const int* e_pack   = pair.n_e    ? reinterpret_cast<const int*>(base + pair.e_off)    : nullptr;
    const int* fock_idx = pair.n_fock ? reinterpret_cast<const int*>(base + pair.fock_off) : nullptr;
    const int* lagr_idx = pair.n_lagr ? reinterpret_cast<const int*>(base + pair.lagr_off) : nullptr;
    const int* eri_idx  = pair.n_eri  ? reinterpret_cast<const int*>(base + pair.eri_off)  : nullptr;
    double v = 0.0;
    for (int t = 0; t < pair.n_e; ++t) {
        const int L = e_pack[2 * t];
        const ETermVal& e = e_val_pool[e_pack[2 * t + 1]];
        v += e.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, e.fon_off, e.fon_n, fons, &f_interp)
               * E_L[L];
    }
    for (int t = 0; t < pair.n_fock; ++t) {
        const FockTerm f = gather_fock(fock_idxpart, fock_valpart, fock_pack,
                                       fock_idx[t]);
        // F_arows: row = f.p (active order), col = active_mo_indices[f.q].
        const double fval = (*F_arows_a_L[f.L])(f.p, active_mo_indices[f.q])
                          - (*F_arows_b_L[f.L])(f.p, active_mo_indices[f.q]);
        v += f.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, f.fon_off, f.fon_n, fons, &f_interp) * fval;
    }
    for (int t = 0; t < pair.n_lagr; ++t) {
        const LagrTerm& w = lagr_row_pool[lagr_idx[t]];
        v += w.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, w.fon_off, w.fon_n, fons, &f_interp)
               * lagrangians[w.w];
    }
    for (int t = 0; t < pair.n_eri; ++t) {
        const EriTerm g = gather_eri(eri_idxpart, eri_valpart, eri_pack,
                                     eri_idx[t]);
        v += g.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, g.fon_off, g.fon_n, fons, &f_interp)
               * active_eri.at(g.p, g.q, g.r, g.s);
    }
    return v;
}

// S_{KL} for one SI overlap pair: sum over pure-FON terms, each term c_t * prod(FONs_t).
double eval_pair_S(const PairCoupling& pair, const uint8_t* base, const FonFactor* fon_pool,
                   const int* fon_idx, const FonSlot* slot_pool, const int* slot_idx,
                   const STerm* s_row_pool, const FONSnapshot& fons) {
    const int* s_idx = pair.n_s ? reinterpret_cast<const int*>(base + pair.s_off) : nullptr;
    double v = 0.0;
    for (int t = 0; t < pair.n_s; ++t) {
        const STerm& s = s_row_pool[s_idx[t]];
        v += s.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, s.fon_off, s.fon_n, fons, &f_interp);
    }
    return v;
}

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
