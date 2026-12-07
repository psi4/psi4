/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#include "reks_input.h"

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/libpsi4util.h"
#include "psi4/liboptions/liboptions.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

namespace {

// REKS input templates for the Python API and the PSithon (.dat) front-ends.
std::string input_usage_examples() {
    return
"\n"
"  How to set up a REKS(M,M) calculation (reks [M, M]: M active electrons\n"
"  in M active orbitals):\n"
"\n"
"  Python API:\n"
"      psi4.set_options({\n"
"          'reference':       'reks',\n"
"          'reks':            [4, 4],\n"
"          'sa_reks_configs': ['PPS1', 'OSS1', 'OSS2'],\n"
"          'sa_reks_weights': [0.5, 0.25, 0.25],\n"
"          'si_reks_configs': [['PPS1', 'OSS1'], ['PPS2', 'OSS3']],\n"
"      })\n"
"      psi4.energy('scf')\n"
"\n"
"  PSithon (.dat) input:\n"
"      set {\n"
"          reference        reks\n"
"          reks             [ 4, 4 ]\n"
"          sa_reks_configs  [ PPS1, OSS1, OSS2 ]\n"
"          sa_reks_weights  [ 0.5, 0.25, 0.25 ]\n"
"          si_reks_configs  [ [PPS1, OSS1], [PPS2, OSS3] ]\n"
"      }\n"
"      energy('scf')\n"
"\n"
"  Optional: sa_reks_configs and si_reks_configs default to the default SA-REKS\n"
"  ensemble and SSR pool of the catalogue; sa_reks_weights defaults to equal\n"
"  weights; sa_reks_extra appends determinants [alpha(M)|beta(M)] to the SA-REKS\n"
"  ensemble only.\n"
"\n"
"  Tokens (in place of indices/names): 'full' selects every configuration of the\n"
"  spin sector; a configuration type ('PPS', 'OSS', ...) selects every\n"
"  configuration of that type, e.g. si_reks_configs [['full']] or [['PPS', 'OSS']].\n"
"  'single-scheme:N' selects the configurations of pairing scheme N;\n"
"  'mixed-scheme:N' selects the PPS and DES configurations of pairing scheme N and\n"
"  the open-shell configurations (OSS, DOSS, ...) of every pairing scheme. Both\n"
"  include every SPS configuration, default to scheme 0 and take several schemes\n"
"  ('single-scheme-1-2-3' selects the union of the three) or scheme classes\n"
"  relative to scheme 0: 'T' (one transposition of antibonding partners), 'D<k>'\n"
"  (k disjoint transpositions), 'C<l>' (an l-cycle), e.g.\n"
"  si_reks_configs [[['mixed-scheme', 'single-scheme-0-T-D2']]]. Quote them, and\n"
"  in a PSithon input write the indices behind '-' or '_', since the PSithon array\n"
"  parser splits an element on ':'.\n"
"  'sps' selects the SPS configurations; a pattern with '*' or '?' selects the\n"
"  names it matches. In an SSR pool, 'exclude:X' removes the configurations that X\n"
"  selects, e.g. si_reks_configs [[['full', 'exclude:sps']]].\n";
}

}  // namespace

void input_error(const std::string& detail, bool show_usage) {
    const std::string usage = show_usage ? input_usage_examples() : std::string();
    outfile->Printf("\n");
    outfile->Printf(
        "  ========================= REKS INPUT ERROR =========================\n");
    outfile->Printf("  %s\n", detail.c_str());
    if (show_usage) outfile->Printf("%s", usage.c_str());
    outfile->Printf(
        "  ====================================================================\n\n");
    throw PSIEXCEPTION("REKS input error: " + detail + usage);
}

namespace studio {

namespace {

// Default SI si_cassettes: single si_cassette holding the bound sector's config block,
// [config_start, config_start + config_count) in GLOBAL config indices.
std::vector<std::vector<int>> default_si_indices(const Catalog& s) {
    const int start = s.sector_config_start();
    const int count = s.sector_config_count();
    std::vector<int> Ks;
    Ks.reserve(count);
    for (int i = 0; i < count; ++i) Ks.push_back(start + i);
    return { std::move(Ks) };
}

// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
// vector when n <= 0.
std::vector<double> uniform_weights(int n) {
    if (n <= 0) return {};
    return std::vector<double>(static_cast<size_t>(n), 1.0 / static_cast<double>(n));
}

// Global config range of the bound sector's block, [begin, end).
std::pair<int, int> name_scan_range(const Catalog& s) {
    const int start = s.sector_config_start();
    return {start, start + s.sector_config_count()};
}

// si_config_names display name -> global config index K (case-insensitive),
// or -1 if the name is not in the catalog.
int find_config_index(const Catalog& s, const std::string& name) {
    const std::string upper = to_upper_copy(name);
    const auto [begin, end] = name_scan_range(s);
    for (int K = begin; K < end; ++K) {
        const char* nm = s.si_config_name(K);
        if (nm && upper == nm) return K;
    }
    return -1;
}

// si_config_names joined as "NAME1, NAME2, ..." in catalog order.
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

// Config type of a display name: the name minus its trailing running index
// (_?[0-9]+). "PPS1"->"PPS", "DOSS_SPS_0"->"DOSS_SPS".
std::string config_type_of(const std::string& name) {
    size_t end = name.size();
    while (end > 0 && std::isdigit(static_cast<unsigned char>(name[end - 1]))) --end;
    if (end > 0 && end < name.size() && name[end - 1] == '_') --end;
    return name.substr(0, end);
}

// Distinct config types of the bound sector's block, joined "TYPE1, TYPE2, ..."
// in first-occurrence catalog order.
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

// Geminal-count markers of config type names; "PPS" = perfectly paired remainder, a run of "T" = triplet
// background, "SPS" = spin-projection tag.
struct MarkerCount {
    const char* marker;
    int         count;
};
constexpr MarkerCount kOssMarkers[] = {
    {"OSS", 1}, {"DOSS", 2}, {"TOSS", 3}, {"QOSS", 4}, {"QUOSS", 5},
    {"SOSS", 6}, {"SPOSS", 7}, {"OOSS", 8}, {"NOSS", 9}};
constexpr MarkerCount kDesMarkers[] = {
    {"DES", 1}, {"DDES", 2}, {"TDES", 3}, {"QDES", 4}, {"QUDES", 5},
    {"SDES", 6}, {"SPDES", 7}, {"ODES", 8}, {"NDES", 9}};

// Psi_1 (open-shell singlet) and Psi_2 (doubly excited singlet) counts of a config type name and the
// SPS tag; sps forces n_psi2 = 0.
struct ConfigSignature {
    int  n_psi1 = 0;
    int  n_psi2 = 0;
    bool sps    = false;
};

// Signature of a config type name; false when a part of the name matches no
// marker of the two-orbital convention.
bool config_signature_of(const std::string& type_name, ConfigSignature& sig) {
    sig = ConfigSignature{};
    const std::string up = to_upper_copy(type_name);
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
int catalog_n_schemes(const Catalog& s) {
    const GeminalTemplate* gems = s.geminal_templates(s.base);
    if (gems == nullptr) return 0;
    int hi = -1;
    for (int64_t g = 0; g < s.data->n_geminals; ++g) hi = std::max(hi, gems[g].scheme);
    return hi + 1;
}

// Pairing scheme of a config = scheme of any geminal slot it reads; -1 for spin-projected configs
// (no slot), 0 in a one-scheme catalog.
int config_scheme_of(const Catalog& s, int K) {
    const GeminalTemplate* gems = s.geminal_templates(s.base);
    if (gems == nullptr) return 0;
    const DiagDepsView dv = s.diag_deps_view(K);
    for (int gen = 0; gen < kMaxGen; ++gen)
        if (!dv.geminal_reads[gen].empty()) return gems[dv.geminal_reads[gen][0]].scheme;
    return catalog_n_schemes(s) == 1 ? 0 : -1;
}

// Name of the bound spin sector.
std::string scan_range_label(const Catalog& s) {
    return "the 2S=" + std::to_string(s.sector_entry(s.active_sector).spin2) + " spin sector";
}

// Configs a scheme token keeps; both modes take the spin-projected base whole, once.
enum class SchemeMode {
    Whole,  ///< single-scheme: the configs of the schemes, plus the base
    Mixed   ///< mixed-scheme: their single excitations, plus every open-shell singlet of the manifold
};

// The scheme tokens, spelled with '-' between the words.
struct SchemeToken {
    const char* base;
    SchemeMode  mode;
};
constexpr SchemeToken kSchemeTokens[] = {{"MIXED-SCHEME", SchemeMode::Mixed},
                                         {"SINGLE-SCHEME", SchemeMode::Whole}};

// Union over the listed schemes N: single = configs of N; mixed = single-excitation configs of N and
// every open-shell-singlet config; both add the spin-projected base.
std::vector<int> expand_scheme_token(const Catalog& s, SchemeMode mode,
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
        ConfigSignature sig;
        config_signature_of(config_type_of(nm), sig);
        const int scheme = config_scheme_of(s, K);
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
                           ". An empty list declares a spin sector without configurations.");
    return out;
}

// Case-insensitive match of a whole name against a pattern whose '*' stands for
// any run of characters and '?' for one.
bool glob_match(const char* pat, const char* str) {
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

// Value of a non-negative integer of at most 9 decimal digits, false for any other string.
bool parse_index(const std::string& digits, int& value) {
    if (digits.empty() || digits.size() > 9 || digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    value = std::stoi(digits);
    return true;
}

// Cycle type of a scheme class, false otherwise: T = (2), D<k> = k disjoint transpositions,
// C<l>[X<l>...] = cycles of those lengths (k, l >= 2), ascending.
bool scheme_class_of(const std::string& arg, std::vector<int>& cycle) {
    auto count = [](const std::string& digits, int& value) { return parse_index(digits, value) && value >= 2; };
    cycle.clear();
    if (arg == "T") {
        cycle = {2};
        return true;
    }
    if (arg.size() < 2) return false;
    const std::string body = arg.substr(1);
    int k = 0;
    if (arg[0] == 'D') {
        if (!count(body, k)) return false;
        cycle.assign(k, 2);
        return true;
    }
    if (arg[0] != 'C') return false;
    for (size_t pos = 0; pos <= body.size();) {
        const size_t stop = std::min(body.find('X', pos), body.size());
        if (!count(body.substr(pos, stop - pos), k)) return false;
        cycle.push_back(k);
        pos = stop + 1;
    }
    std::sort(cycle.begin(), cycle.end());
    return true;
}

// Cycle type of each scheme s vs scheme 0 from the geminal templates (b = lower orbital, a_s(b) its
// partner): ascending cycle lengths >= 2 of tau_s : a_0(b) -> a_s(b).
std::map<int, std::vector<int>> scheme_cycle_types(const Catalog& s) {
    std::map<int, std::map<int, int>> partners;
    if (const GeminalTemplate* gems = s.geminal_templates(s.base))
        for (int64_t g = 0; g < s.data->n_geminals; ++g) {
            const auto [lo, hi] = std::minmax(gems[g].orbitals[0], gems[g].orbitals[1]);
            partners[gems[g].scheme][lo] = hi;
        }
    std::map<int, std::vector<int>> types;
    // A catalog without geminals has no scheme classes.
    if (partners.empty()) return types;
    const std::map<int, int>& ref = partners.find(0)->second;
    for (const auto& [scheme, own] : partners) {
        std::map<int, int> tau;
        for (const auto& [b, a0] : ref) tau[a0] = own.find(b)->second;
        std::vector<int> lengths;
        std::set<int> seen;
        for (const auto& [start, unused] : tau) {
            int length = 0;
            for (int a = start; seen.insert(a).second; ++length) a = tau.find(a)->second;
            if (length >= 2) lengths.push_back(length);
        }
        std::sort(lengths.begin(), lengths.end());
        types[scheme] = std::move(lengths);
    }
    return types;
}

// Bulk token (grammar: option SA_REKS_CONFIGS) -> the bound sector's global config indices in catalog
// order; empty for an unknown type, throws on a malformed scheme token.
std::vector<int> expand_config_token(const Catalog& s, const std::string& token) {
    const std::string up = to_upper_copy(token);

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

    // Scheme token = base, then indices and classes behind ':', '-', '_' or ',' (folded on a copy, type
    // names carry '_'); a class adds its schemes in catalog order, no argument means scheme 0.
    std::string norm = up;
    for (char& c : norm)
        if (c == '_' || c == ':' || c == ',') c = '-';
    for (const SchemeToken& st : kSchemeTokens) {
        const std::string base(st.base);
        if (norm.rfind(base, 0) != 0) continue;
        std::vector<int> schemes;
        std::map<int, std::vector<int>> types;
        for (size_t pos = base.size(); pos < norm.size();) {
            const size_t stop   = norm.find('-', pos + 1);
            const size_t argend = (stop == std::string::npos) ? norm.size() : stop;
            const std::string arg = norm.substr(pos + 1, argend - pos - 1);
            std::vector<int> picked;
            std::vector<int> cycle;
            int index = 0;
            if (norm[pos] == '-' && parse_index(arg, index)) {
                picked.push_back(index);
            } else if (norm[pos] == '-' && scheme_class_of(arg, cycle)) {
                if (types.empty()) types = scheme_cycle_types(s);
                for (const auto& [scheme, type] : types)
                    if (type == cycle) picked.push_back(scheme);
                if (picked.empty())
                    throw PSIEXCEPTION("REKS config token '" + token + "': scheme class '" + arg +
                                       "' has no scheme among the " +
                                       std::to_string(types.size()) + " of this catalog.");
            } else {
                throw PSIEXCEPTION("REKS config token '" + token + "': '" + base +
                                   "' takes scheme indices (non-negative integers) and scheme "
                                   "classes (T, D<k>, C<l>[X<l>...]) behind ':', '-', '_' or ',', "
                                   "and nothing else.");
            }
            for (int scheme : picked) {
                if (std::find(schemes.begin(), schemes.end(), scheme) != schemes.end())
                    throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                                       std::to_string(scheme) + " is reached twice.");
                schemes.push_back(scheme);
            }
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

}  // namespace

}  // namespace studio

namespace {

// Returns true iff user assigned a value to either form of an alias pair.
bool alias_changed(Options& opts,
                   const std::string& primary,
                   const std::string& alias) {
    return opts[primary].has_changed() || opts[alias].has_changed();
}

// Data entry of whichever alias the user set, throws if both are set; without
// alias_changed() it is the primary's default.
Data& read_alias(Options& opts,
                 const std::string& primary,
                 const std::string& alias) {
    const bool p = opts[primary].has_changed();
    const bool a = opts[alias].has_changed();
    if (p && a) {
        reks::input_error("Specify only one of '" + primary + "' and '" + alias +
                          "' (both were set).");
    }
    return a ? opts[alias] : opts[primary];
}

// One config-pool entry -> its global K indices: a bulk token ("full", a config type, "sps", a scheme
// token, a '*'/'?' pattern) names many, a config name one.
std::vector<int> resolve_config_entry(const reks::studio::Catalog& cat,
                                      const std::string& tok) {
    std::vector<int> bulk = reks::studio::expand_config_token(cat, tok);
    if (!bulk.empty()) return bulk;
    const int K = reks::studio::find_config_index(cat, tok);
    if (K < 0)
        reks::input_error(
            "Unknown REKS config token '" + tok +
            "'. Use the keyword 'full', 'sps', 'single-scheme[:N]', 'mixed-scheme[:N]', "
            "a name pattern with '*' or '?', a config type (" +
            reks::studio::config_types_csv(cat) +
            "), or a config name (" +
            reks::studio::config_names_csv(cat) + ").");
    return {K};
}

// "exclude:X" (also 'exclude-X' / 'exclude_X', since the PSithon array parser
// splits an element on ':') -> X, else empty.
std::string exclude_payload(const std::string& tok) {
    const std::string key = "exclude";
    if (tok.size() <= key.size() + 1) return {};
    for (size_t i = 0; i < key.size(); ++i)
        if (std::tolower(static_cast<unsigned char>(tok[i])) != key[i]) return {};
    const char sep = tok[key.size()];
    if (sep != ':' && sep != '-' && sep != '_') return {};
    return tok.substr(key.size() + 1);
}

// Config-pool array (SA list or SI row) -> global K: strings are entries or "exclude:<entry>" (subtracted,
// order-free), numbers are sector-local indices (+ config_start). Every kept K is range-checked against the
// sector; no dup check.
std::vector<int> parse_config_indices(Data& arr, const reks::studio::Catalog& cat,
                                      bool allow_exclude, const std::string& optname,
                                      const std::string& where) {
    const int config_start = cat.sector_config_start();
    const int config_count = cat.sector_config_count();
    std::vector<int> out;
    std::set<int> dropped;
    const int n = static_cast<int>(arr.size());
    out.reserve(n);
    for (int i = 0; i < n; ++i) {
        const std::string t = arr[i].type();
        if (t != "string" && t != "istring") {
            out.push_back(config_start + static_cast<int>(arr[i].to_double()));
            continue;
        }
        const std::string tok = arr[i].to_string();
        const std::string drop = exclude_payload(tok);
        if (drop.empty()) {
            const std::vector<int> add = resolve_config_entry(cat, tok);
            out.insert(out.end(), add.begin(), add.end());
            continue;
        }
        if (!allow_exclude)
            reks::input_error(
                "SA_REKS_CONFIGS: '" + tok +
                "' is not allowed in an SA block, whose weights follow the typed "
                "order; list the configs the block keeps instead.");
        const std::vector<int> gone = resolve_config_entry(cat, drop);
        dropped.insert(gone.begin(), gone.end());
    }
    if (!dropped.empty()) {
        std::vector<int> kept;
        kept.reserve(out.size());
        for (int K : out)
            if (dropped.count(K) == 0) kept.push_back(K);
        out.swap(kept);
    }
    for (int K : out)
        if (K < config_start || K >= config_start + config_count)
            reks::input_error(
                optname + ": config index (local) " + std::to_string(K - config_start) +
                " is out of range [0, " + std::to_string(config_count) + ") for " + where + ".");
    return out;
}

// Nesting depth of one option entry: scalar = 0, list of scalars (or empty
// list) = 1, list of lists = 2, and so on.
int entry_depth(Data& d) {
    if (!d.is_array()) return 0;
    int mx = 0;
    for (int i = 0; i < static_cast<int>(d.size()); ++i) mx = std::max(mx, entry_depth(d[i]));
    return 1 + mx;
}

}  // namespace

std::pair<int, int> parse_active_space(Options& options, int multiplicity, int nirrep) {
    if (!options["REKS"].has_changed()) {
        reks::input_error(
            "REKS active space not specified: set the 'reks' option to [N, M].");
    }
    // Active space [N, M]; spin manifolds come from SA/SI_REKS_2SPIN or the ladder order of nested blocks.
    if (options["REKS"].size() != 2) {
        reks::input_error(
            "REKS: the 'reks' option must have exactly 2 elements [N, M], got " +
            std::to_string(options["REKS"].size()) + ".");
    }
    const int reks_N = static_cast<int>(options["REKS"][0].to_double());
    const int reks_M = static_cast<int>(options["REKS"][1].to_double());
    // Supported: REKS(N,N), N even >= 2, singlet molecule, C1.
    if (reks_N != reks_M || reks_N < 2 || reks_N % 2 != 0 || multiplicity != 1 || nirrep != 1) {
        reks::input_error(
            "REKS supports only REKS(N,N) with N even and N >= 2, molecule multiplicity 1 and C1 "
            "symmetry; got reks [" + std::to_string(reks_N) + ", " + std::to_string(reks_M) +
            "], multiplicity " + std::to_string(multiplicity) + ", " + std::to_string(nirrep) +
            " irreps. Keep multiplicity 1 and select spin sectors with SA_REKS_2SPIN / "
            "SI_REKS_2SPIN; add 'symmetry c1' to the molecule.");
    }

    if (!reks::studio::variant_supported(reks_N, reks_M)) {
        reks::input_error(
            "REKS active space [N=" + std::to_string(reks_N) + ", M=" + std::to_string(reks_M) +
            "] is not installed. Installed [N,M] active spaces: " +
            reks::studio::supported_variants_str() + ".");
    }
    return {reks_N, reks_M};
}

InputPlan resolve_input(Options& options, const studio::Catalog& cat, int N, int M) {
    // Catalog view bound to blob sector b: sector-local config indices and names
    // resolve within that manifold's config block.
    auto blob_view = [&cat](int b) { return cat.bound_to(b); };

    const int n_avail = cat.n_sectors_available();
    // Available manifolds as "0, 2, 4" for error text.
    auto avail_2s_csv = [&]() {
        std::string avail;
        for (int b = 0; b < n_avail; ++b) {
            if (b) avail += ", ";
            avail += std::to_string(cat.sector_entry(b).spin2);
        }
        return avail;
    };
    // Ladder assignment as "block 0 -> 2S=0, ..." for error text.
    auto ladder_map_csv = [&](const char* unit) {
        std::string s;
        for (int b = 0; b < n_avail; ++b) {
            if (b) s += ", ";
            s += std::string(unit) + " " + std::to_string(b) + " -> 2S=" +
                 std::to_string(cat.sector_entry(b).spin2);
        }
        return s;
    };

    // Label/ladder resolution trace appended to resolution-failure error text.
    std::string label_trace;
    auto trace_label = [&](const char* unit, int i, int spin2, bool ladder) {
        label_trace += std::string("  ") + unit + " " + std::to_string(i) + " -> 2S=" +
                       std::to_string(spin2) + (ladder ? " (by position)" : " (by 2SPIN label)") + "\n";
    };
    auto with_trace = [&](const std::string& msg) {
        return label_trace.empty() ? msg : msg + "\n  Resolved so far:\n" + label_trace;
    };

    // Nesting depth of the first non-empty element, required of every other; -1 if all are empty.
    auto probe_form = [&](const char* optname, Data& src, int max_depth) {
        int form = -1, first_i = -1;
        for (int i = 0; i < static_cast<int>(src.size()); ++i) {
            Data& e = src[i];
            if (e.is_array() && e.size() == 0) continue;
            const int d = entry_depth(e);
            if (form < 0) {
                form = d;
                first_i = i;
            } else if (d != form) {
                reks::input_error(
                    std::string(optname) + ": mixed nesting depth: element " +
                    std::to_string(first_i) + " has depth " + std::to_string(form) +
                    " but element " + std::to_string(i) + " has depth " +
                    std::to_string(d) + ".");
            }
        }
        if (form > max_depth) {
            reks::input_error(
                std::string(optname) + ": element " + std::to_string(first_i) +
                " is nested too deeply (depth " + std::to_string(form) + ", maximum " +
                std::to_string(max_depth) + " for this option).");
        }
        return form;
    };

    // Flat list of 2S labels: >= 0, pairwise distinct; manifold existence is
    // checked at blob resolution.
    auto parse_2spin = [&](const char* optname, Data& src) {
        const int n = static_cast<int>(src.size());
        if (n == 0) {
            reks::input_error(std::string(optname) +
                ": set but empty; omit it or list one 2S value per block/group.");
        }
        std::vector<int> labels;
        std::set<int> seen;
        for (int i = 0; i < n; ++i) {
            const int t = static_cast<int>(src[i].to_double());
            if (t < 0) {
                reks::input_error(std::string(optname) +
                    ": entries are 2S >= 0; got " + std::to_string(t) + ".");
            }
            if (!seen.insert(t).second) {
                reks::input_error(std::string(optname) +
                    ": entries must be pairwise distinct; 2S=" + std::to_string(t) +
                    " is repeated.");
            }
            labels.push_back(t);
        }
        return labels;
    };
    // Blob sector whose manifold is 2S=t, fail-closed with the available listing.
    auto blob_of_2s = [&](const char* optname, int t) {
        for (int b = 0; b < n_avail; ++b)
            if (cat.sector_entry(b).spin2 == t) return b;
        reks::input_error(with_trace(
            std::string(optname) + ": active space [" + std::to_string(N) + ", " +
            std::to_string(M) + "] has no 2S=" + std::to_string(t) +
            " spin sector (available 2S: " + avail_2s_csv() + ")."));
    };

    // Parse+validate one SA block's local-index/name list into global K indices.
    auto parse_block_sa = [&](Data& list, int b, const std::string& where) {
        const reks::studio::Catalog cv = blob_view(b);
        const int start = cv.sector_config_start();
        std::vector<int> Ks =
            parse_config_indices(list, cv, /*allow_exclude=*/false, "SA_REKS_CONFIGS", where);
        std::set<int> seen;
        for (int K : Ks) {
            if (!seen.insert(K).second) {
                reks::input_error(
                    "SA_REKS_CONFIGS: duplicate config (local) " + std::to_string(K - start) +
                    " in " + where + " (each config at most once per block).");
            }
        }
        return Ks;
    };
    // One SI cassette's list -> global K as a SET: a repeat keeps its first position (in the weighted SA
    // pool a repeat is an error).
    auto parse_cassette_si = [&](Data& list, int b, const std::string& where) {
        const reks::studio::Catalog cv = blob_view(b);
        const std::vector<int> parsed =
            parse_config_indices(list, cv, /*allow_exclude=*/true, "SI_REKS_CONFIGS", where);
        std::set<int> seen;
        std::vector<int> Ks;
        Ks.reserve(parsed.size());
        for (int K : parsed) {
            if (seen.insert(K).second) Ks.push_back(K);
        }
        return Ks;
    };

    // SA blocks bound to blob sectors in typed order; an empty ladder block skips its rung, an empty
    // labeled block still declares its manifold.
    struct SaBlockBind {
        int blob;
        std::vector<int> Ks;
    };
    std::vector<SaBlockBind> sa_blocks;
    bool sa_default_deferred = false;  // default pool lands on run sector 0 (resolved below)

    const bool have_sa       = alias_changed(options, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
    const bool have_sa_2spin = alias_changed(options, "SA_REKS_2SPIN", "REKS_SA_2SPIN");
    std::vector<int> sa_labels;
    if (have_sa_2spin)
        sa_labels = parse_2spin("SA_REKS_2SPIN",
                                read_alias(options, "SA_REKS_2SPIN", "REKS_SA_2SPIN"));

    if (have_sa) {
        Data& src = read_alias(options, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
        const int form = probe_form("SA_REKS_CONFIGS", src, 1);
        const bool flat = (form == 0);  // flat list of scalars/names = one block
        const int n_blocks = flat ? 1 : static_cast<int>(src.size());
        if (have_sa_2spin) {
            if (static_cast<int>(sa_labels.size()) != n_blocks) {
                std::string msg =
                    "SA_REKS_2SPIN: " + std::to_string(sa_labels.size()) + " label(s) for " +
                    std::to_string(n_blocks) + " typed SA block(s) in SA_REKS_CONFIGS; "
                    "lengths must match.";
                if (n_blocks == 0)
                    msg += " To request the default SA-REKS ensemble of sector 2S = x, OMIT sa_reks_configs "
                           "and set sa_reks_2spin [x].";
                reks::input_error(msg);
            }
            for (int i = 0; i < n_blocks; ++i) {
                const int b = blob_of_2s("SA_REKS_2SPIN", sa_labels[i]);
                trace_label("SA block", i, sa_labels[i], false);
                Data& blk = flat ? src : src[i];
                sa_blocks.push_back({b, parse_block_sa(
                    blk, b, "SA block " + std::to_string(i) + " (2S=" +
                    std::to_string(sa_labels[i]) + ")")});
            }
        } else {
            if (n_blocks > n_avail) {
                reks::input_error(
                    "SA_REKS_CONFIGS: active space [" + std::to_string(N) + ", " +
                    std::to_string(M) + "] has " + std::to_string(n_avail) +
                    " spin sectors, got " + std::to_string(n_blocks) + " SA blocks. "
                    "Without SA_REKS_2SPIN, block i belongs to the i-th available spin sector (" +
                    ladder_map_csv("block") + "); use SA_REKS_2SPIN for explicit labels.");
            }
            for (int i = 0; i < n_blocks; ++i) {
                Data& blk = flat ? src : src[i];
                if (static_cast<int>(blk.size()) == 0) continue;  // ladder []: skip rung
                const int spin2 = cat.sector_entry(i).spin2;
                trace_label("SA block", i, spin2, true);
                sa_blocks.push_back({i, parse_block_sa(
                    blk, i, "SA block " + std::to_string(i) + " (2S=" +
                    std::to_string(spin2) + ")")});
            }
        }
    } else if (have_sa_2spin) {
        if (sa_labels.size() != 1) {
            reks::input_error(
                "SA_REKS_2SPIN: " + std::to_string(sa_labels.size()) + " labels but "
                "SA_REKS_CONFIGS is absent (one synthesized default block); a single "
                "label [x] puts the default SA-REKS ensemble in spin sector 2S = x.");
        }
        const int b = blob_of_2s("SA_REKS_2SPIN", sa_labels[0]);
        trace_label("SA block", 0, sa_labels[0], false);
        sa_blocks.push_back(SaBlockBind{b, cat.sector_sa_default(b)});
    } else {
        sa_default_deferred = true;
    }

    // SI groups bound to blob sectors: 2-level = one implicit group, 3-level = one per outer entry; an
    // empty labeled group declares its manifold, ladder mode only through content.
    struct SiGroupBind {
        int blob;
        std::vector<std::vector<int>> cassettes;
    };
    std::vector<SiGroupBind> si_groups;
    bool si_default_deferred = false;  // default cassette on run sector 0 (resolved below)
    Data* si_implicit_src = nullptr;   // 2-level form; the group's sector is run sector 0

    const bool have_si       = alias_changed(options, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS");
    const bool have_si_2spin = alias_changed(options, "SI_REKS_2SPIN", "REKS_SI_2SPIN");
    std::vector<int> si_labels;
    if (have_si_2spin)
        si_labels = parse_2spin("SI_REKS_2SPIN",
                                read_alias(options, "SI_REKS_2SPIN", "REKS_SI_2SPIN"));

    // Per-cassette cap on reported SI states; entry i governs the cassette printed
    // as K=i. Validated once the final cassette list is known.
    const bool have_si_report =
        alias_changed(options, "SI_REKS_REPORT_STATES", "REKS_SI_REPORT_STATES");
    std::vector<int> si_report;
    if (have_si_report) {
        Data& src = read_alias(options, "SI_REKS_REPORT_STATES", "REKS_SI_REPORT_STATES");
        const int n_entries = static_cast<int>(src.size());
        si_report.reserve(n_entries);
        for (int i = 0; i < n_entries; ++i)
            si_report.push_back(static_cast<int>(src[i].to_double()));
    }

    // One 3-level group entry -> its non-empty cassettes.
    auto parse_si_group = [&](Data& grp, int b, int gi, int spin2) {
        std::vector<std::vector<int>> cassettes;
        for (int j = 0; j < static_cast<int>(grp.size()); ++j) {
            Data& cass = grp[j];
            if (!cass.is_array()) {
                reks::input_error(
                    "SI_REKS_CONFIGS: in the 3-level form, group " + std::to_string(gi) +
                    "'s entry must be a list of SSR pools ([[...], ...]); each pool "
                    "is itself a list of configuration indices or names.");
            }
            std::vector<int> Ks = parse_cassette_si(
                cass, b, "SI group " + std::to_string(gi) + " (2S=" +
                std::to_string(spin2) + ")");
            if (Ks.empty()) continue;
            cassettes.push_back(std::move(Ks));
        }
        return cassettes;
    };

    if (have_si) {
        Data& src = read_alias(options, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS");
        const int form = probe_form("SI_REKS_CONFIGS", src, 2);
        const int n_elems = static_cast<int>(src.size());
        if (form == 0) {
            reks::input_error(
                "SI_REKS_CONFIGS: scalar elements are not SSR pools; use a list of "
                "pools [[...], ...] (2-level) or groups of pools [[[...]], ...] "
                "(3-level).");
        }
        if (static_cast<int>(si_labels.size()) > 1 && form == 1) {
            reks::input_error(
                "SI_REKS_2SPIN has " + std::to_string(si_labels.size()) + " labels (one per "
                "SI group), which requires the 3-level SI_REKS_CONFIGS form [[[...]], ...] "
                "(one group of pools per label); got a 2-level list of pools.");
        }
        if (have_si_2spin) {
            if (form == 1) {
                // 2-level with one label: the implicit group lands on that manifold.
                const int b = blob_of_2s("SI_REKS_2SPIN", si_labels[0]);
                trace_label("SI group", 0, si_labels[0], false);
                SiGroupBind g{b, {}};
                for (int j = 0; j < n_elems; ++j) {
                    std::vector<int> Ks = parse_cassette_si(
                        src[j], b, "SI group 0 (2S=" + std::to_string(si_labels[0]) + ")");
                    if (Ks.empty()) continue;
                    g.cassettes.push_back(std::move(Ks));
                }
                si_groups.push_back(std::move(g));
            } else {
                // 3-level (or all-empty): one group per outer entry, one label per group.
                if (static_cast<int>(si_labels.size()) != n_elems) {
                    std::string msg =
                        "SI_REKS_2SPIN: " + std::to_string(si_labels.size()) +
                        " label(s) for " + std::to_string(n_elems) + " SI group(s) in "
                        "SI_REKS_CONFIGS; lengths must match.";
                    if (n_elems == 0)
                        msg += " To request the default SSR pool of sector 2S = x, OMIT "
                               "si_reks_configs and set si_reks_2spin [x].";
                    reks::input_error(msg);
                }
                for (int i = 0; i < n_elems; ++i) {
                    const int b = blob_of_2s("SI_REKS_2SPIN", si_labels[i]);
                    trace_label("SI group", i, si_labels[i], false);
                    si_groups.push_back({b, parse_si_group(src[i], b, i, si_labels[i])});
                }
            }
        } else {
            if (form < 0) {
                // Present but all-empty: explicitly no SI anywhere; no default.
            } else if (form == 1) {
                si_implicit_src = &src;  // sector known once the run set is built
            } else {
                if (n_elems > n_avail) {
                    reks::input_error(
                        "SI_REKS_CONFIGS: active space [" + std::to_string(N) + ", " +
                        std::to_string(M) + "] has " + std::to_string(n_avail) +
                        " spin sectors, got " + std::to_string(n_elems) + " SI groups. "
                        "Without SI_REKS_2SPIN, group i belongs to the i-th available spin sector (" +
                        ladder_map_csv("group") + "); use SI_REKS_2SPIN for explicit labels.");
                }
                for (int i = 0; i < n_elems; ++i) {
                    Data& grp = src[i];
                    if (static_cast<int>(grp.size()) == 0) continue;  // ladder []: skip rung
                    const int spin2 = cat.sector_entry(i).spin2;
                    trace_label("SI group", i, spin2, true);
                    SiGroupBind g{i, parse_si_group(grp, i, i, spin2)};
                    if (g.cassettes.empty()) continue;  // content-free: declares nothing
                    si_groups.push_back(std::move(g));
                }
            }
        }
    } else if (have_si_2spin) {
        if (si_labels.size() != 1) {
            reks::input_error(
                "SI_REKS_2SPIN: " + std::to_string(si_labels.size()) + " labels but "
                "SI_REKS_CONFIGS is absent (one default SSR pool); a single label [x] "
                "puts the default SSR pool in spin sector 2S = x.");
        }
        const int b = blob_of_2s("SI_REKS_2SPIN", si_labels[0]);
        trace_label("SI group", 0, si_labels[0], false);
        SiGroupBind g{b, {}};
        for (auto& sl : reks::studio::default_si_indices(blob_view(b))) {
            if (sl.empty()) continue;
            g.cassettes.push_back(std::move(sl));
        }
        si_groups.push_back(std::move(g));
    } else {
        si_default_deferred = true;
    }

    // Run set: manifolds declared by SA blocks and SI groups (empty -> the lowest one), ascending in 2S.
    std::set<int> run_blobs;
    for (const auto& blk : sa_blocks) run_blobs.insert(blk.blob);
    for (const auto& g : si_groups) run_blobs.insert(g.blob);
    if (run_blobs.empty()) run_blobs.insert(0);

    std::vector<int> declared_2S;  // run sector s -> 2S of its manifold
    const int n_run_sectors = static_cast<int>(run_blobs.size());
    std::vector<int> run_to_blob(n_run_sectors, -1);
    std::vector<int> blob_to_run_sector(n_avail, -1);
    {
        int s = 0;
        for (int b : run_blobs) {
            run_to_blob[s] = b;
            blob_to_run_sector[b] = s;
            declared_2S.push_back(cat.sector_entry(b).spin2);
            ++s;
        }
    }
    const studio::Catalog run_cat = cat.bound_to(run_to_blob[0]);

    // Deferred defaults land on run sector 0 (the run's lowest manifold).
    if (sa_default_deferred)
        sa_blocks.push_back(
            SaBlockBind{run_to_blob[0], cat.sector_sa_default(run_to_blob[0])});
    if (si_implicit_src) {
        const int b = run_to_blob[0];
        SiGroupBind g{b, {}};
        Data& src = *si_implicit_src;
        for (int j = 0; j < static_cast<int>(src.size()); ++j) {
            std::vector<int> Ks = parse_cassette_si(
                src[j], b, "SI group 0 (2S=" + std::to_string(declared_2S[0]) + ")");
            if (Ks.empty()) continue;
            g.cassettes.push_back(std::move(Ks));
        }
        if (!g.cassettes.empty()) si_groups.push_back(std::move(g));
    }
    if (si_default_deferred) {
        SiGroupBind g{run_to_blob[0], {}};
        for (auto& sl : reks::studio::default_si_indices(run_cat)) {
            if (sl.empty()) continue;
            g.cassettes.push_back(std::move(sl));
        }
        si_groups.push_back(std::move(g));
    }

    // SA pool in canonical order (blocks by ascending manifold); weight_perm maps canonical -> typed
    // positions for explicit SA_REKS_WEIGHTS.
    std::vector<int> sa_Ks;
    std::vector<int> sa_sector_counts(n_run_sectors, 0);
    std::vector<int> weight_perm;
    {
        const int nb = static_cast<int>(sa_blocks.size());
        std::vector<int> typed_off(nb, 0);
        for (int j = 1; j < nb; ++j)
            typed_off[j] = typed_off[j - 1] + static_cast<int>(sa_blocks[j - 1].Ks.size());
        std::vector<int> order(nb);
        for (int j = 0; j < nb; ++j) order[j] = j;
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return sa_blocks[a].blob < sa_blocks[b].blob; });
        for (int j : order) {
            const auto& blk = sa_blocks[j];
            sa_sector_counts[blob_to_run_sector[blk.blob]] = static_cast<int>(blk.Ks.size());
            for (int k = 0; k < static_cast<int>(blk.Ks.size()); ++k) {
                sa_Ks.push_back(blk.Ks[k]);
                weight_perm.push_back(typed_off[j] + k);
            }
        }
    }

    // SA extra determinants: one microstate [alpha(M) | beta(M)] each, in the SA ensemble only (not SI).
    const int n_active_orb = run_cat.data->n_active_orbitals;
    const int n_active_elec = run_cat.data->n_electrons;
    std::vector<reks::studio::Microstate> extra_microstates;
    if (alias_changed(options, "SA_REKS_EXTRA", "REKS_SA_EXTRA")) {
        Data& src = read_alias(options, "SA_REKS_EXTRA", "REKS_SA_EXTRA");
        const int n = static_cast<int>(src.size());
        extra_microstates.reserve(n);
        for (int i = 0; i < n; ++i) {
            Data& occ = src[i];
            if (static_cast<int>(occ.size()) != 2 * n_active_orb) {
                reks::input_error(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: expected " +
                    std::to_string(2 * n_active_orb) +
                    " occupation entries [alpha(M)|beta(M)] for the M=" +
                    std::to_string(n_active_orb) + " active orbitals, got " +
                    std::to_string(occ.size()) + ".");
            }
            reks::studio::Microstate m{};
            int n_e = 0;
            for (int j = 0; j < 2 * n_active_orb; ++j) {
                const int v = static_cast<int>(occ[j].to_double());
                if (v != 0 && v != 1) {
                    reks::input_error(
                        "SA_REKS_EXTRA[" + std::to_string(i) + "][" + std::to_string(j) +
                        "] = " + std::to_string(v) + ": occupations must be 0 or 1.");
                }
                if (j < n_active_orb) m.alpha[j] = static_cast<int8_t>(v);
                else                  m.beta[j - n_active_orb] = static_cast<int8_t>(v);
                n_e += v;
            }
            if (n_e != n_active_elec) {
                reks::input_error(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: determinant has " +
                    std::to_string(n_e) + " electrons but the active space holds N=" +
                    std::to_string(n_active_elec) + ".");
            }
            extra_microstates.push_back(m);
        }
    }
    const int n_extra = static_cast<int>(extra_microstates.size());

    // SA weights over the full pool: config weights first, then extra-determinant
    // weights. Length = n_configs_selected + n_extra; non-negative, sum to 1.
    const int n_pool = static_cast<int>(sa_Ks.size()) + n_extra;
    if (n_pool == 0) {
        reks::input_error(
            "The REKS SA ensemble is empty: SA_REKS_CONFIGS selected no configurations "
            "and SA_REKS_EXTRA supplied no determinants. The SA ensemble needs at least one.");
    }
    std::vector<double> sa_weights;
    std::vector<double> extra_weights;
    if (alias_changed(options, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS")) {
        Data& src = read_alias(options, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS");
        if (static_cast<int>(src.size()) != n_pool) {
            reks::input_error(
                "SA_REKS_WEIGHTS: expected " + std::to_string(n_pool) +
                " weights (SA_REKS_CONFIGS=" + std::to_string(sa_Ks.size()) +
                " + SA_REKS_EXTRA=" + std::to_string(n_extra) +
                "), got " + std::to_string(src.size()) + ".");
        }
        std::vector<double> all;
        all.reserve(n_pool);
        for (int i = 0; i < n_pool; ++i) all.push_back(src[i].to_double());
        double sum = 0.0;
        for (int i = 0; i < n_pool; ++i) {
            if (all[i] < 0.0) {
                reks::input_error(
                    "SA_REKS_WEIGHTS[" + std::to_string(i) +
                    "] = " + std::to_string(all[i]) + ": weights must be non-negative.");
            }
            sum += all[i];
        }
        if (std::abs(sum - 1.0) > 1.0e-8) {
            reks::input_error(
                "SA_REKS_WEIGHTS: weights sum to " + std::to_string(sum) +
                ", which differs from 1.0 by more than 1e-8.");
        }
        // Config weights arrive in typed block order; place each at its canonical
        // position. Extras stay at the tail.
        sa_weights.resize(sa_Ks.size());
        for (size_t i = 0; i < sa_Ks.size(); ++i) sa_weights[i] = all[weight_perm[i]];
        extra_weights.assign(all.begin() + sa_Ks.size(), all.end());
    } else {
        std::vector<double> all = reks::studio::uniform_weights(n_pool);
        sa_weights.assign(all.begin(), all.begin() + sa_Ks.size());
        extra_weights.assign(all.begin() + sa_Ks.size(), all.end());
    }

    // SI cassettes in canonical group order; si_lists[i] = global K of cassette i, si_sectors[i] = its run
    // sector.
    std::vector<std::vector<int>> si_lists;
    std::vector<int>              si_sectors;
    {
        const int ng = static_cast<int>(si_groups.size());
        std::vector<int> order(ng);
        for (int j = 0; j < ng; ++j) order[j] = j;
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return si_groups[a].blob < si_groups[b].blob; });
        for (int j : order) {
            const int s = blob_to_run_sector[si_groups[j].blob];
            for (auto& Ks : si_groups[j].cassettes) {
                si_lists.push_back(std::move(Ks));
                si_sectors.push_back(s);
            }
        }
    }

    // One report cap per SI cassette, each within its cassette's dimension.
    if (have_si_report) {
        if (si_report.empty()) {
            reks::input_error(
                "SI_REKS_REPORT_STATES: set but empty; omit it or list one value per SSR pool.");
        }
        if (si_lists.empty()) {
            reks::input_error(
                "SI_REKS_REPORT_STATES: set but the run has no SSR pools.");
        }
        if (si_report.size() != si_lists.size()) {
            reks::input_error(
                "SI_REKS_REPORT_STATES: " + std::to_string(si_report.size()) + " value(s) for " +
                std::to_string(si_lists.size()) +
                " SSR pool(s); list exactly one per pool.");
        }
        for (size_t i = 0; i < si_report.size(); ++i) {
            if (si_report[i] < 1) {
                reks::input_error(
                    "SI_REKS_REPORT_STATES: entry " + std::to_string(i) + " is " +
                    std::to_string(si_report[i]) + "; each value must be at least 1.");
            }
            const int dim = static_cast<int>(si_lists[i].size());
            if (si_report[i] > dim) {
                reks::input_error(
                    "SI_REKS_REPORT_STATES: entry " + std::to_string(i) + " is " +
                    std::to_string(si_report[i]) + " but SSR pool " + std::to_string(i) +
                    " has " + std::to_string(dim) + " configurations.");
            }
        }
    }

    return {.run_to_blob        = std::move(run_to_blob),
            .blob_to_run_sector = std::move(blob_to_run_sector),
            .declared_2S        = std::move(declared_2S),
            .sa_Ks              = std::move(sa_Ks),
            .sa_weights         = std::move(sa_weights),
            .sa_sector_counts   = std::move(sa_sector_counts),
            .extra_microstates  = std::move(extra_microstates),
            .extra_weights      = std::move(extra_weights),
            .si_lists           = std::move(si_lists),
            .si_sectors         = std::move(si_sectors),
            .si_report          = std::move(si_report)};
}

}  // namespace reks
}  // namespace psi
