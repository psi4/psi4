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

#include <algorithm>
#include <cctype>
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

// Global config range of the bound sector's block, [begin, end).
static std::pair<int, int> name_scan_range(const Catalog& s) {
    const int start = s.sector_config_start();
    return {start, start + s.sector_config_count()};
}

int find_config_index(const Catalog& s, const std::string& name) {
    const std::string upper = to_upper_copy(name);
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

// Geminal-count markers of config type names; "PPS" = perfectly paired remainder, a run of "T" = triplet
// background, "SPS" = spin-projection tag.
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

// Psi_1 (open-shell singlet) and Psi_2 (doubly excited singlet) counts of a config type name and the
// SPS tag; sps forces n_psi2 = 0.
struct ConfigSignature {
    int  n_psi1 = 0;
    int  n_psi2 = 0;
    bool sps    = false;
};

// Signature of a config type name; false when a part of the name matches no
// marker of the two-orbital convention.
static bool config_signature_of(const std::string& type_name, ConfigSignature& sig) {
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
static int catalog_n_schemes(const Catalog& s) {
    const GeminalTemplate* gems = s.geminal_templates(s.base);
    if (gems == nullptr) return 0;
    int hi = -1;
    for (int64_t g = 0; g < s.data->n_geminals; ++g) hi = std::max(hi, gems[g].scheme);
    return hi + 1;
}

// Pairing scheme of a config = scheme of any geminal slot it reads; -1 for spin-projected configs
// (no slot), 0 in a one-scheme catalog.
static int config_scheme_of(const Catalog& s, int K) {
    const GeminalTemplate* gems = s.geminal_templates(s.base);
    if (gems == nullptr) return 0;
    const DiagDepsView dv = s.diag_deps_view(K);
    for (int gen = 0; gen < kMaxGen; ++gen)
        if (!dv.geminal_reads[gen].empty()) return gems[dv.geminal_reads[gen][0]].scheme;
    return catalog_n_schemes(s) == 1 ? 0 : -1;
}

// Name of the bound spin sector.
static std::string scan_range_label(const Catalog& s) {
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
static constexpr SchemeToken kSchemeTokens[] = {{"MIXED-SCHEME", SchemeMode::Mixed},
                                                {"SINGLE-SCHEME", SchemeMode::Whole}};

// Union over the listed schemes N: single = configs of N; mixed = single-excitation configs of N and
// every open-shell-singlet config; both add the spin-projected base.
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

// Value of a non-negative integer of at most 9 decimal digits, false for any other string.
static bool parse_index(const std::string& digits, int& value) {
    if (digits.empty() || digits.size() > 9 || digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    value = std::stoi(digits);
    return true;
}

// Cycle type of a scheme class, false otherwise: T = (2), D<k> = k disjoint transpositions,
// C<l>[X<l>...] = cycles of those lengths (k, l >= 2), ascending.
static bool scheme_class_of(const std::string& arg, std::vector<int>& cycle) {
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
static std::map<int, std::vector<int>> scheme_cycle_types(const Catalog& s) {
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

}  // namespace studio

}  // namespace reks
}  // namespace psi
