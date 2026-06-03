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

#pragma once

#include "reks_arch.h"

namespace psi {
namespace reks {
namespace studio {

// REKS(6,6) Scheme 0 Spin 0 Catalog: covers SA + SI subclasses with MAX
// dimensions (n_micro=351, n_cfg=45, n_geminals=18, n_generations=3, n_lagr=15).
//
// Config K indices (def strings, catalog order):
//   0   PPS1         A[(core) Psi_0(a,f) * Psi_0(b,e) * Psi_0(c,d) ]
//   1   OSS1         A[(core) Psi_1(a,f) * Psi_0(b,e) * Psi_0(c,d) ]
//   2   OSS2         A[(core) Psi_0(a,f) * Psi_1(b,e) * Psi_0(c,d) ]
//   3   OSS3         A[(core) Psi_0(a,f) * Psi_0(b,e) * Psi_1(c,d) ]
//   4   OSS4         A[(core) Psi_1(a,f) * Psi_0(b,d) * Psi_0(c,e) ]
//   5   OSS5         A[(core) Psi_0(a,f) * Psi_1(b,d) * Psi_0(c,e) ]
//   6   OSS6         A[(core) Psi_0(a,f) * Psi_0(b,d) * Psi_1(c,e) ]
//   7   OSS7         A[(core) Psi_1(a,e) * Psi_0(b,f) * Psi_0(c,d) ]
//   8   OSS8         A[(core) Psi_0(a,e) * Psi_1(b,f) * Psi_0(c,d) ]
//   9   OSS9         A[(core) Psi_0(a,e) * Psi_0(b,f) * Psi_1(c,d) ]
//   10  OSS10        A[(core) Psi_1(a,e) * Psi_0(b,d) * Psi_0(c,f) ]
//   11  OSS11        A[(core) Psi_0(a,e) * Psi_1(b,d) * Psi_0(c,f) ]
//   12  OSS12        A[(core) Psi_0(a,e) * Psi_0(b,d) * Psi_1(c,f) ]
//   13  OSS13        A[(core) Psi_1(a,d) * Psi_0(b,f) * Psi_0(c,e) ]
//   14  OSS14        A[(core) Psi_0(a,d) * Psi_1(b,f) * Psi_0(c,e) ]
//   15  OSS15        A[(core) Psi_0(a,d) * Psi_0(b,f) * Psi_1(c,e) ]
//   16  OSS16        A[(core) Psi_1(a,d) * Psi_0(b,e) * Psi_0(c,f) ]
//   17  OSS17        A[(core) Psi_0(a,d) * Psi_1(b,e) * Psi_0(c,f) ]
//   18  OSS18        A[(core) Psi_0(a,d) * Psi_0(b,e) * Psi_1(c,f) ]
//   19  DOSS1        A[(core) Psi_1(a,f) * Psi_1(b,e) * Psi_0(c,d) ]
//   20  DOSS2        A[(core) Psi_1(a,f) * Psi_0(b,e) * Psi_1(c,d) ]
//   21  DOSS3        A[(core) Psi_0(a,f) * Psi_1(b,e) * Psi_1(c,d) ]
//   22  DOSS4        A[(core) Psi_1(a,f) * Psi_1(b,d) * Psi_0(c,e) ]
//   23  DOSS5        A[(core) Psi_1(a,f) * Psi_0(b,d) * Psi_1(c,e) ]
//   24  DOSS6        A[(core) Psi_0(a,f) * Psi_1(b,d) * Psi_1(c,e) ]
//   25  DOSS7        A[(core) Psi_1(a,e) * Psi_1(b,f) * Psi_0(c,d) ]
//   26  DOSS8        A[(core) Psi_1(a,e) * Psi_0(b,f) * Psi_1(c,d) ]
//   27  DOSS9        A[(core) Psi_0(a,e) * Psi_1(b,f) * Psi_1(c,d) ]
//   28  DOSS10       A[(core) Psi_1(a,e) * Psi_1(b,d) * Psi_0(c,f) ]
//   29  DOSS11       A[(core) Psi_1(a,e) * Psi_0(b,d) * Psi_1(c,f) ]
//   30  DOSS12       A[(core) Psi_0(a,e) * Psi_1(b,d) * Psi_1(c,f) ]
//   31  DOSS13       A[(core) Psi_1(a,d) * Psi_1(b,f) * Psi_0(c,e) ]
//   32  DOSS14       A[(core) Psi_1(a,d) * Psi_0(b,f) * Psi_1(c,e) ]
//   33  DOSS15       A[(core) Psi_0(a,d) * Psi_1(b,f) * Psi_1(c,e) ]
//   34  DOSS16       A[(core) Psi_1(a,d) * Psi_1(b,e) * Psi_0(c,f) ]
//   35  DOSS17       A[(core) Psi_1(a,d) * Psi_0(b,e) * Psi_1(c,f) ]
//   36  DOSS18       A[(core) Psi_0(a,d) * Psi_1(b,e) * Psi_1(c,f) ]
//   37  DES1         A[(core) Psi_2(a,f) * Psi_0(b,e) * Psi_0(c,d) ]
//   38  DES2         A[(core) Psi_0(a,f) * Psi_2(b,e) * Psi_0(c,d) ]
//   39  DES3         A[(core) Psi_0(a,f) * Psi_0(b,e) * Psi_2(c,d) ]
//   40  TOSS_SPS1_0  A[(core) Psi_1(a,f) * Psi_1(b,e) * Psi_1(c,d) ] <spin-projected>
//   41  TOSS_SPS1_1  A[(core) Psi_1(a,f) * Psi_1(b,d) * Psi_1(c,e) ] <spin-projected>
//   42  TOSS_SPS1_2  A[(core) Psi_1(a,e) * Psi_1(b,f) * Psi_1(c,d) ] <spin-projected>
//   43  TOSS_SPS1_3  A[(core) Psi_1(a,e) * Psi_1(b,d) * Psi_1(c,f) ] <spin-projected>
//   44  TOSS_SPS1_4  A[(core) Psi_1(a,d) * Psi_1(b,f) * Psi_1(c,e) ] <spin-projected>
//
// Microstate L indices:
//   0 = |a,a_,b,b_,c,c_|  (CS)
//   1 = |a,a_,b,b_,d,d_|  (CS)
//   2 = |a,a_,c,c_,e,e_|  (CS)
//   3 = |a,a_,d,d_,e,e_|  (CS)
//   4 = |b,b_,c,c_,f,f_|  (CS)
//   5 = |b,b_,d,d_,f,f_|  (CS)
//   6 = |c,c_,e,e_,f,f_|  (CS)
//   7 = |d,d_,e,e_,f,f_|  (CS)
//   8 = |a,a_,b,b_,c,d_|  (OS)
//   9 = |a,a_,b,b_,c,d|  (OS)
//   10 = |a,a_,b,c,c_,e_|  (OS)
//   11 = |a,a_,b,c,c_,e|  (OS)
//   12 = |a,a_,b,c,d,e_|  (OS)
//   13 = |a,a_,b,c,d_,e_|  (OS)
//   14 = |a,a_,b,c,d_,e|  (OS)
//   15 = |a,a_,b,c_,d,e_|  (OS)
//   16 = |a,a_,b,c_,d,e|  (OS)
//   17 = |a,a_,b,c_,d_,e_|  (OS)
//   18 = |a,a_,b,d,d_,e_|  (OS)
//   19 = |a,a_,b,d,d_,e|  (OS)
//   20 = |a,a_,c,d,e,e_|  (OS)
//   21 = |a,a_,c,d_,e,e_|  (OS)
//   22 = |a,b,b_,c,c_,f_|  (OS)
//   23 = |a,b,b_,c,c_,f|  (OS)
//   24 = |a,b,b_,c,d,f_|  (OS)
//   25 = |a,b,b_,c,d_,f_|  (OS)
//   26 = |a,b,b_,c,d_,f|  (OS)
//   27 = |a,b,b_,c_,d,f_|  (OS)
//   28 = |a,b,b_,c_,d,f|  (OS)
//   29 = |a,b,b_,c_,d_,f_|  (OS)
//   30 = |a,b,b_,d,d_,f_|  (OS)
//   31 = |a,b,b_,d,d_,f|  (OS)
//   32 = |a,b,c,c_,e,f_|  (OS)
//   33 = |a,b,c,c_,e_,f_|  (OS)
//   34 = |a,b,c,c_,e_,f|  (OS)
//   35 = |a,b,d,d_,e,f_|  (OS)
//   36 = |a,b,d,d_,e_,f_|  (OS)
//   37 = |a,b,d,d_,e_,f|  (OS)
//   38 = |a,b_,c,c_,e,f_|  (OS)
//   39 = |a,b_,c,c_,e,f|  (OS)
//   40 = |a,b_,c,c_,e_,f_|  (OS)
//   41 = |a,b_,d,d_,e,f_|  (OS)
//   42 = |a,b_,d,d_,e,f|  (OS)
//   43 = |a,b_,d,d_,e_,f_|  (OS)
//   44 = |a,c,c_,e,e_,f_|  (OS)
//   45 = |a,c,c_,e,e_,f|  (OS)
//   46 = |a,c,d,e,e_,f_|  (OS)
//   47 = |a,c,d_,e,e_,f_|  (OS)
//   48 = |a,c,d_,e,e_,f|  (OS)
//   49 = |a,c_,d,e,e_,f_|  (OS)
//   50 = |a,c_,d,e,e_,f|  (OS)
//   51 = |a,c_,d_,e,e_,f_|  (OS)
//   52 = |a,d,d_,e,e_,f_|  (OS)
//   53 = |a,d,d_,e,e_,f|  (OS)
//   54 = |b,b_,c,d,f,f_|  (OS)
//   55 = |b,b_,c,d_,f,f_|  (OS)
//   56 = |b,c,c_,e,f,f_|  (OS)
//   57 = |b,c,c_,e_,f,f_|  (OS)
//   58 = |b,c,d,e_,f,f_|  (OS)
//   59 = |b,c,d_,e,f,f_|  (OS)
//   60 = |b,c,d_,e_,f,f_|  (OS)
//   61 = |b,c_,d,e,f,f_|  (OS)
//   62 = |b,c_,d,e_,f,f_|  (OS)
//   63 = |b,c_,d_,e_,f,f_|  (OS)
//   64 = |b,d,d_,e,f,f_|  (OS)
//   65 = |b,d,d_,e_,f,f_|  (OS)
//   66 = |c,d,e,e_,f,f_|  (OS)
//   67 = |c,d_,e,e_,f,f_|  (OS)
//   68 = |a,a_,b,b_,c,e_|  (OS)
//   69 = |a,a_,b,b_,c,e|  (OS)
//   70 = |a,a_,b,b_,c,f_|  (OS)
//   71 = |a,a_,b,b_,c,f|  (OS)
//   72 = |a,a_,b,c,c_,d_|  (OS)
//   73 = |a,a_,b,c,c_,d|  (OS)
//   74 = |a,a_,b,c,c_,f_|  (OS)
//   75 = |a,a_,b,c,c_,f|  (OS)
//   76 = |a,a_,b,c,d,f_|  (OS)
//   77 = |a,a_,b,c,d_,f_|  (OS)
//   78 = |a,a_,b,c,d_,f|  (OS)
//   79 = |a,a_,b,c,e,f_|  (OS)
//   80 = |a,a_,b,c,e_,f_|  (OS)
//   81 = |a,a_,b,c,e_,f|  (OS)
//   82 = |a,a_,b,c_,d,f_|  (OS)
//   83 = |a,a_,b,c_,d,f|  (OS)
//   84 = |a,a_,b,c_,d_,e|  (OS)
//   85 = |a,a_,b,c_,d_,f_|  (OS)
//   86 = |a,a_,b,c_,d_,f|  (OS)
//   87 = |a,a_,b,c_,e,f_|  (OS)
//   88 = |a,a_,b,c_,e,f|  (OS)
//   89 = |a,a_,b,c_,e_,f_|  (OS)
//   90 = |a,a_,b,c_,e_,f|  (OS)
//   91 = |a,a_,b,d,d_,f_|  (OS)
//   92 = |a,a_,b,d,d_,f|  (OS)
//   93 = |a,a_,b,d,e,e_|  (OS)
//   94 = |a,a_,b,d,e,f_|  (OS)
//   95 = |a,a_,b,d,e_,f_|  (OS)
//   96 = |a,a_,b,d,e_,f|  (OS)
//   97 = |a,a_,b,d,f,f_|  (OS)
//   98 = |a,a_,b,d_,e,e_|  (OS)
//   99 = |a,a_,b,d_,e,f_|  (OS)
//   100 = |a,a_,b,d_,e,f|  (OS)
//   101 = |a,a_,b,d_,e_,f_|  (OS)
//   102 = |a,a_,b,d_,e_,f|  (OS)
//   103 = |a,a_,b,d_,f,f_|  (OS)
//   104 = |a,a_,b,e,e_,f_|  (OS)
//   105 = |a,a_,b,e,e_,f|  (OS)
//   106 = |a,a_,b,e,f,f_|  (OS)
//   107 = |a,a_,b,e_,f,f_|  (OS)
//   108 = |a,a_,c,d,d_,e_|  (OS)
//   109 = |a,a_,c,d,d_,e|  (OS)
//   110 = |a,a_,c,d,d_,f_|  (OS)
//   111 = |a,a_,c,d,d_,f|  (OS)
//   112 = |a,a_,c,d,e,f_|  (OS)
//   113 = |a,a_,c,d,e_,f_|  (OS)
//   114 = |a,a_,c,d,e_,f|  (OS)
//   115 = |a,a_,c,d,f,f_|  (OS)
//   116 = |a,a_,c,d_,e,f_|  (OS)
//   117 = |a,a_,c,d_,e,f|  (OS)
//   118 = |a,a_,c,d_,e_,f_|  (OS)
//   119 = |a,a_,c,d_,e_,f|  (OS)
//   120 = |a,a_,c,d_,f,f_|  (OS)
//   121 = |a,a_,c,e,e_,f_|  (OS)
//   122 = |a,a_,c,e,e_,f|  (OS)
//   123 = |a,a_,c,e,f,f_|  (OS)
//   124 = |a,a_,c,e_,f,f_|  (OS)
//   125 = |a,b,b_,c,c_,d_|  (OS)
//   126 = |a,b,b_,c,c_,d|  (OS)
//   127 = |a,b,b_,c,c_,e_|  (OS)
//   128 = |a,b,b_,c,c_,e|  (OS)
//   129 = |a,b,b_,c,d,e_|  (OS)
//   130 = |a,b,b_,c,d_,e_|  (OS)
//   131 = |a,b,b_,c,d_,e|  (OS)
//   132 = |a,b,b_,c,e,f_|  (OS)
//   133 = |a,b,b_,c,e_,f_|  (OS)
//   134 = |a,b,b_,c,e_,f|  (OS)
//   135 = |a,b,b_,c_,d,e_|  (OS)
//   136 = |a,b,b_,c_,d,e|  (OS)
//   137 = |a,b,b_,c_,d_,e_|  (OS)
//   138 = |a,b,b_,c_,d_,e|  (OS)
//   139 = |a,b,b_,c_,d_,f|  (OS)
//   140 = |a,b,b_,c_,e,f_|  (OS)
//   141 = |a,b,b_,c_,e,f|  (OS)
//   142 = |a,b,b_,c_,e_,f_|  (OS)
//   143 = |a,b,b_,c_,e_,f|  (OS)
//   144 = |a,b,b_,d,d_,e_|  (OS)
//   145 = |a,b,b_,d,d_,e|  (OS)
//   146 = |a,b,b_,d,e,e_|  (OS)
//   147 = |a,b,b_,d,e,f_|  (OS)
//   148 = |a,b,b_,d,e_,f_|  (OS)
//   149 = |a,b,b_,d,e_,f|  (OS)
//   150 = |a,b,b_,d,f,f_|  (OS)
//   151 = |a,b,b_,d_,e,e_|  (OS)
//   152 = |a,b,b_,d_,e,f_|  (OS)
//   153 = |a,b,b_,d_,e,f|  (OS)
//   154 = |a,b,b_,d_,e_,f_|  (OS)
//   155 = |a,b,b_,d_,e_,f|  (OS)
//   156 = |a,b,b_,d_,f,f_|  (OS)
//   157 = |a,b,b_,e,e_,f_|  (OS)
//   158 = |a,b,b_,e,e_,f|  (OS)
//   159 = |a,b,b_,e,f,f_|  (OS)
//   160 = |a,b,b_,e_,f,f_|  (OS)
//   161 = |a,b,c,c_,d,e_|  (OS)
//   162 = |a,b,c,c_,d,f_|  (OS)
//   163 = |a,b,c,c_,d_,e_|  (OS)
//   164 = |a,b,c,c_,d_,e|  (OS)
//   165 = |a,b,c,c_,d_,f_|  (OS)
//   166 = |a,b,c,c_,d_,f|  (OS)
//   167 = |a,b,c,d,d_,e_|  (OS)
//   168 = |a,b,c,d,d_,f_|  (OS)
//   169 = |a,b,c,d,e_,f_|  (OS)
//   170 = |a,b,c,d_,e,e_|  (OS)
//   171 = |a,b,c,d_,e,f_|  (OS)
//   172 = |a,b,c,d_,e_,f_|  (OS)
//   173 = |a,b,c,d_,e_,f|  (OS)
//   174 = |a,b,c,d_,f,f_|  (OS)
//   175 = |a,b,c,e,e_,f_|  (OS)
//   176 = |a,b,c,e_,f,f_|  (OS)
//   177 = |a,b,c_,d,d_,e_|  (OS)
//   178 = |a,b,c_,d,d_,e|  (OS)
//   179 = |a,b,c_,d,d_,f_|  (OS)
//   180 = |a,b,c_,d,d_,f|  (OS)
//   181 = |a,b,c_,d,e,e_|  (OS)
//   182 = |a,b,c_,d,e,f_|  (OS)
//   183 = |a,b,c_,d,e_,f_|  (OS)
//   184 = |a,b,c_,d,e_,f|  (OS)
//   185 = |a,b,c_,d,f,f_|  (OS)
//   186 = |a,b,c_,d_,e,e_|  (OS)
//   187 = |a,b,c_,d_,e,f_|  (OS)
//   188 = |a,b,c_,d_,e,f|  (OS)
//   189 = |a,b,c_,d_,e_,f_|  (OS)
//   190 = |a,b,c_,d_,e_,f|  (OS)
//   191 = |a,b,c_,d_,f,f_|  (OS)
//   192 = |a,b,c_,e,e_,f_|  (OS)
//   193 = |a,b,c_,e,e_,f|  (OS)
//   194 = |a,b,c_,e,f,f_|  (OS)
//   195 = |a,b,c_,e_,f,f_|  (OS)
//   196 = |a,b,d,e,e_,f_|  (OS)
//   197 = |a,b,d,e_,f,f_|  (OS)
//   198 = |a,b,d_,e,e_,f_|  (OS)
//   199 = |a,b,d_,e,e_,f|  (OS)
//   200 = |a,b,d_,e,f,f_|  (OS)
//   201 = |a,b,d_,e_,f,f_|  (OS)
//   202 = |a,b_,c,c_,d,e_|  (OS)
//   203 = |a,b_,c,c_,d,e|  (OS)
//   204 = |a,b_,c,c_,d,f_|  (OS)
//   205 = |a,b_,c,c_,d,f|  (OS)
//   206 = |a,b_,c,c_,d_,e_|  (OS)
//   207 = |a,b_,c,c_,d_,e|  (OS)
//   208 = |a,b_,c,c_,d_,f_|  (OS)
//   209 = |a,b_,c,c_,d_,f|  (OS)
//   210 = |a,b_,c,c_,e_,f|  (OS)
//   211 = |a,b_,c,d,d_,e_|  (OS)
//   212 = |a,b_,c,d,d_,e|  (OS)
//   213 = |a,b_,c,d,d_,f_|  (OS)
//   214 = |a,b_,c,d,d_,f|  (OS)
//   215 = |a,b_,c,d,e,e_|  (OS)
//   216 = |a,b_,c,d,e,f_|  (OS)
//   217 = |a,b_,c,d,e_,f_|  (OS)
//   218 = |a,b_,c,d,e_,f|  (OS)
//   219 = |a,b_,c,d,f,f_|  (OS)
//   220 = |a,b_,c,d_,e,e_|  (OS)
//   221 = |a,b_,c,d_,e,f_|  (OS)
//   222 = |a,b_,c,d_,e,f|  (OS)
//   223 = |a,b_,c,d_,e_,f_|  (OS)
//   224 = |a,b_,c,d_,e_,f|  (OS)
//   225 = |a,b_,c,d_,f,f_|  (OS)
//   226 = |a,b_,c,e,e_,f_|  (OS)
//   227 = |a,b_,c,e,e_,f|  (OS)
//   228 = |a,b_,c,e,f,f_|  (OS)
//   229 = |a,b_,c,e_,f,f_|  (OS)
//   230 = |a,b_,c_,d,d_,e_|  (OS)
//   231 = |a,b_,c_,d,d_,e|  (OS)
//   232 = |a,b_,c_,d,d_,f_|  (OS)
//   233 = |a,b_,c_,d,d_,f|  (OS)
//   234 = |a,b_,c_,d,e,e_|  (OS)
//   235 = |a,b_,c_,d,e,f_|  (OS)
//   236 = |a,b_,c_,d,e,f|  (OS)
//   237 = |a,b_,c_,d,e_,f_|  (OS)
//   238 = |a,b_,c_,d,e_,f|  (OS)
//   239 = |a,b_,c_,d,f,f_|  (OS)
//   240 = |a,b_,c_,d_,e,e_|  (OS)
//   241 = |a,b_,c_,d_,e,f_|  (OS)
//   242 = |a,b_,c_,d_,e,f|  (OS)
//   243 = |a,b_,c_,d_,e_,f|  (OS)
//   244 = |a,b_,c_,d_,f,f_|  (OS)
//   245 = |a,b_,c_,e,e_,f_|  (OS)
//   246 = |a,b_,c_,e,e_,f|  (OS)
//   247 = |a,b_,c_,e,f,f_|  (OS)
//   248 = |a,b_,c_,e_,f,f_|  (OS)
//   249 = |a,b_,d,d_,e_,f|  (OS)
//   250 = |a,b_,d,e,e_,f_|  (OS)
//   251 = |a,b_,d,e,e_,f|  (OS)
//   252 = |a,b_,d,e,f,f_|  (OS)
//   253 = |a,b_,d,e_,f,f_|  (OS)
//   254 = |a,b_,d_,e,e_,f_|  (OS)
//   255 = |a,b_,d_,e,e_,f|  (OS)
//   256 = |a,b_,d_,e,f,f_|  (OS)
//   257 = |a,b_,d_,e_,f,f_|  (OS)
//   258 = |a,c,c_,d,d_,e_|  (OS)
//   259 = |a,c,c_,d,d_,e|  (OS)
//   260 = |a,c,c_,d,d_,f_|  (OS)
//   261 = |a,c,c_,d,d_,f|  (OS)
//   262 = |a,c,c_,d,e,e_|  (OS)
//   263 = |a,c,c_,d,e,f_|  (OS)
//   264 = |a,c,c_,d,e_,f_|  (OS)
//   265 = |a,c,c_,d,e_,f|  (OS)
//   266 = |a,c,c_,d,f,f_|  (OS)
//   267 = |a,c,c_,d_,e,e_|  (OS)
//   268 = |a,c,c_,d_,e,f_|  (OS)
//   269 = |a,c,c_,d_,e,f|  (OS)
//   270 = |a,c,c_,d_,e_,f_|  (OS)
//   271 = |a,c,c_,d_,e_,f|  (OS)
//   272 = |a,c,c_,d_,f,f_|  (OS)
//   273 = |a,c,c_,e,f,f_|  (OS)
//   274 = |a,c,c_,e_,f,f_|  (OS)
//   275 = |a,c,d,d_,e,f_|  (OS)
//   276 = |a,c,d,d_,e_,f_|  (OS)
//   277 = |a,c,d,d_,e_,f|  (OS)
//   278 = |a,c,d,e_,f,f_|  (OS)
//   279 = |a,c,d_,e,f,f_|  (OS)
//   280 = |a,c,d_,e_,f,f_|  (OS)
//   281 = |a,c_,d,d_,e,f_|  (OS)
//   282 = |a,c_,d,d_,e,f|  (OS)
//   283 = |a,c_,d,d_,e_,f_|  (OS)
//   284 = |a,c_,d,d_,e_,f|  (OS)
//   285 = |a,c_,d,e,f,f_|  (OS)
//   286 = |a,c_,d,e_,f,f_|  (OS)
//   287 = |a,c_,d_,e,e_,f|  (OS)
//   288 = |a,c_,d_,e,f,f_|  (OS)
//   289 = |a,c_,d_,e_,f,f_|  (OS)
//   290 = |a,d,d_,e,f,f_|  (OS)
//   291 = |a,d,d_,e_,f,f_|  (OS)
//   292 = |a,d,e,e_,f,f_|  (OS)
//   293 = |a,d_,e,e_,f,f_|  (OS)
//   294 = |b,b_,c,d,d_,e_|  (OS)
//   295 = |b,b_,c,d,d_,e|  (OS)
//   296 = |b,b_,c,d,d_,f_|  (OS)
//   297 = |b,b_,c,d,d_,f|  (OS)
//   298 = |b,b_,c,d,e,e_|  (OS)
//   299 = |b,b_,c,d,e,f_|  (OS)
//   300 = |b,b_,c,d,e_,f_|  (OS)
//   301 = |b,b_,c,d,e_,f|  (OS)
//   302 = |b,b_,c,d_,e,e_|  (OS)
//   303 = |b,b_,c,d_,e,f_|  (OS)
//   304 = |b,b_,c,d_,e,f|  (OS)
//   305 = |b,b_,c,d_,e_,f_|  (OS)
//   306 = |b,b_,c,d_,e_,f|  (OS)
//   307 = |b,b_,c,e,e_,f_|  (OS)
//   308 = |b,b_,c,e,e_,f|  (OS)
//   309 = |b,b_,c,e,f,f_|  (OS)
//   310 = |b,b_,c,e_,f,f_|  (OS)
//   311 = |b,c,c_,d,d_,e_|  (OS)
//   312 = |b,c,c_,d,d_,e|  (OS)
//   313 = |b,c,c_,d,d_,f_|  (OS)
//   314 = |b,c,c_,d,d_,f|  (OS)
//   315 = |b,c,c_,d,e,e_|  (OS)
//   316 = |b,c,c_,d,e,f_|  (OS)
//   317 = |b,c,c_,d,e_,f_|  (OS)
//   318 = |b,c,c_,d,e_,f|  (OS)
//   319 = |b,c,c_,d,f,f_|  (OS)
//   320 = |b,c,c_,d_,e,e_|  (OS)
//   321 = |b,c,c_,d_,e,f_|  (OS)
//   322 = |b,c,c_,d_,e,f|  (OS)
//   323 = |b,c,c_,d_,e_,f_|  (OS)
//   324 = |b,c,c_,d_,e_,f|  (OS)
//   325 = |b,c,c_,d_,f,f_|  (OS)
//   326 = |b,c,c_,e,e_,f_|  (OS)
//   327 = |b,c,c_,e,e_,f|  (OS)
//   328 = |b,c,d,d_,e,f_|  (OS)
//   329 = |b,c,d,d_,e_,f_|  (OS)
//   330 = |b,c,d,d_,e_,f|  (OS)
//   331 = |b,c,d,e,e_,f_|  (OS)
//   332 = |b,c,d_,e,e_,f_|  (OS)
//   333 = |b,c,d_,e,e_,f|  (OS)
//   334 = |b,c_,d,d_,e,f_|  (OS)
//   335 = |b,c_,d,d_,e,f|  (OS)
//   336 = |b,c_,d,d_,e_,f_|  (OS)
//   337 = |b,c_,d,d_,e_,f|  (OS)
//   338 = |b,c_,d,e,e_,f_|  (OS)
//   339 = |b,c_,d,e,e_,f|  (OS)
//   340 = |b,c_,d_,e,e_,f_|  (OS)
//   341 = |b,c_,d_,e,e_,f|  (OS)
//   342 = |b,c_,d_,e,f,f_|  (OS)
//   343 = |b,d,d_,e,e_,f_|  (OS)
//   344 = |b,d,d_,e,e_,f|  (OS)
//   345 = |b,d,e,e_,f,f_|  (OS)
//   346 = |b,d_,e,e_,f,f_|  (OS)
//   347 = |c,d,d_,e,e_,f_|  (OS)
//   348 = |c,d,d_,e,e_,f|  (OS)
//   349 = |c,d,d_,e,f,f_|  (OS)
//   350 = |c,d,d_,e_,f,f_|  (OS)

Catalog make_studio_reks66_scheme0_spin0();

}  // namespace studio
}  // namespace reks
}  // namespace psi
