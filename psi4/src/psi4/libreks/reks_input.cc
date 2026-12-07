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

#include <string>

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

}  // namespace reks
}  // namespace psi
