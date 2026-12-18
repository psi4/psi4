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

#include "cubature.h"
#include "gridblocker.h"

#include "psi4/libciomr/libciomr.h"
#include "psi4/libqt/qt.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/matrix.h"

#include <algorithm>
#include <vector>
#include <string>
#include <sstream>
#include <cstdio>
#include <limits>
#include <cctype>
#include <cassert>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef USING_BrianQC

#include <use_brian_wrapper.h>
#include <brian_macros.h>
#include <brian_common.h>

extern void checkBrian();
extern BrianCookie brianCookie;
extern bool brianEnable;
extern bool brianEnableDFT;

// auxiliary structures passing the grid to BrianQC
struct BrianRadialPoint {
    double r;
    double w;
};

struct BrianAngularPoint {
    double x, y, z;
    double w;
};

struct BrianBlock {
    std::vector<BrianRadialPoint> radialPoints;
    std::vector<BrianAngularPoint> angularPoints;
};

static std::array<std::vector<std::vector<BrianBlock>>, 4> brianStandardGrids;
std::vector<BrianBlock> *brianStoreGridDataInto = nullptr;

struct BrianGrid {
    std::vector<brianInt> atomBlockCounts;
    std::vector<brianInt> atomBlockOffsets;

    std::vector<brianInt> blockRadialCounts;
    std::vector<brianInt> blockRadialOffsets;
    std::vector<double> radialCoordinates;
    std::vector<double> radialWeights;

    std::vector<brianInt> blockAngularCounts;
    std::vector<brianInt> blockAngularOffsets;
    std::vector<double> angularCoordinates;
    std::vector<double> angularWeights;

    std::vector<double> atomRotationMatrices;
};

bool brianBuildingNLCGrid = false;

#endif

using namespace psi;

namespace psi {

// clang-format off
double GetBSRadius(unsigned Z) {
    // Bragg-Slater radii  J.C. Slater JCP 41, (1964), 3199 [bohr]
    static const std::vector<double> BSRadius ={ 1.00,
      0.661,                                                                                                                0.661, // He
      2.740, 1.984,                                                                       1.606, 1.323, 1.228, 1.134, 0.945, 0.900, //-Ne
      3.402, 2.835,                                                                       2.362, 2.079, 1.890, 1.890, 1.890, 1.890, //Ar
      4.157, 3.402, 3.024, 2.656, 2.551, 2.656, 2.656, 2.656, 2.551, 2.551, 2.551, 2.551, 2.457, 2.362, 2.173, 2.173, 2.173, 2.173, //Kr
      4.441, 3.780, 3.402, 2.929, 2.740, 2.740, 2.551, 2.457, 2.551, 2.646, 3.024, 2.929, 2.929, 2.740, 2.740, 2.646, 2.646, 2.646, // Xe
      4.913, 4.063,                                                                //Ba
             3.685, 3.496, 3.496, 3.496, 3.496, 3.496, 3.496, 3.402, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307,//*La-Lu
      2.929, 2.740, 2.551, 2.551, 2.457, 2.551, 2.551, 2.551, 2.835, 3.591, 3.024, 3.024, 3.591, 3.591, 3.591, // Rn
      4.063, 4.063,                                                                //Fr-Ra
             3.685, 3.401, 3.401, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307, 3.307,//Ac-Lr
    };
    if (Z < BSRadius.size())
       {
        return BSRadius.data()[Z];
        }
    else
        return 3.30; // just a guess
}

// legacy BS radii
// double GetBSRadius(unsigned Z) {
//     // Not sure where these numbers come from...
//     static const std::vector<double> BSRadii = {
//         1.000,
//         1.001,                                                                                                                 1.012,
//         0.825, 1.408,                                                                       1.485, 1.452, 1.397, 1.342, 1.287, 1.243,
//         1.144, 1.364,                                                                       1.639, 1.716, 1.705, 1.683, 1.639, 1.595,
//         1.485, 1.474, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.650, 1.727, 1.760, 1.771, 1.749, 1.727,
//         1.628, 1.606, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.672, 1.804, 1.881, 1.892, 1.892, 1.881,
//     };
//     if (Z < BSRadii.size())
//         return BSRadii[Z];
//     else
//         return 1.881;
// };

// LebedevGridMgr is a static class---all the members are static.
// These functions don't necessarily *belong* in a class, but
// we put them there for philosophical encapsulation reasons.
class LebedevGridMgr {
   public:
    static void Initialize();
    // If you know the number of points in the grid you want, call this.
    static const MassPoint *findGridByNPoints(int npoints);
    static int findOrderByNPoints(int npoints);

    // If you know the order of the grid you want, call these.
    static bool isUsableOrder(int order);
    static const MassPoint *findGridByOrder(int order);
    static const MassPoint *findGridByOrder_roundUp(int order);
    static int findNPointsByOrder(int order);
    static int findNPointsByOrder_roundUp(int order);

    static void PrintHelp();
    static const int MaxOrder = 131;

   private:
    LebedevGridMgr();
    static inline MassPoint MASSPOINT(double x, double y, double z, double w);
    static int addPoints1(MassPoint point[], double v);
    static int addPoints2(MassPoint point[], double v);
    static int addPoints3(MassPoint point[], double v);
    static int addPoints4(MassPoint point[], double v, double a);
    static int addPoints5(MassPoint point[], double v, double a);
    static int addPoints6(MassPoint point[], double v, double a, double b);

    static const MassPoint *mk1ptGrid();
    static const MassPoint *mk6ptGrid();
    static const MassPoint *mk14ptGrid();
    static const MassPoint *mk18ptGrid_nonstandard();
    static const MassPoint *mk26ptGrid();
    static const MassPoint *mk38ptGrid();
    static const MassPoint *mk50ptGrid();
    static const MassPoint *mk74ptGrid();
    static const MassPoint *mk86ptGrid();
    static const MassPoint *mk110ptGrid();
    static const MassPoint *mk146ptGrid();
    static const MassPoint *mk170ptGrid();
    static const MassPoint *mk194ptGrid();
    static const MassPoint *mk230ptGrid();
    static const MassPoint *mk266ptGrid();
    static const MassPoint *mk302ptGrid();
    static const MassPoint *mk350ptGrid();
    static const MassPoint *mk434ptGrid();
    static const MassPoint *mk590ptGrid();
    static const MassPoint *mk770ptGrid();
    static const MassPoint *mk974ptGrid();
    static const MassPoint *mk1202ptGrid();
    static const MassPoint *mk1454ptGrid();
    static const MassPoint *mk1730ptGrid();
    static const MassPoint *mk2030ptGrid();
    static const MassPoint *mk2354ptGrid();
    static const MassPoint *mk2702ptGrid();
    static const MassPoint *mk3074ptGrid();
    static const MassPoint *mk3470ptGrid();
    static const MassPoint *mk3890ptGrid();
    static const MassPoint *mk4334ptGrid();
    static const MassPoint *mk4802ptGrid();
    static const MassPoint *mk5294ptGrid();
    static const MassPoint *mk5810ptGrid();

    static const MassPoint *nonstandard18PointGrid_;
    struct GridData {
        int order;
        int npoints;
        MassPoint const *(*mkGridFn)();
        MassPoint const *grid;
    };
    static GridData grids_[];
};

const MassPoint *LebedevGridMgr::nonstandard18PointGrid_;
LebedevGridMgr::GridData LebedevGridMgr::grids_[] = {
    {0, 1, mk1ptGrid, nullptr},
    {3, 6, mk6ptGrid, nullptr},
    {5, 14, mk14ptGrid, nullptr},
    {7, 26, mk26ptGrid, nullptr},
    {9, 38, mk38ptGrid, nullptr},
    {11, 50, mk50ptGrid, nullptr},
    {13, 74, mk74ptGrid, nullptr},
    {15, 86, mk86ptGrid, nullptr},
    {17, 110, mk110ptGrid, nullptr},
    {19, 146, mk146ptGrid, nullptr},
    {21, 170, mk170ptGrid, nullptr},
    {23, 194, mk194ptGrid, nullptr},
    {25, 230, mk230ptGrid, nullptr},
    {27, 266, mk266ptGrid, nullptr},
    {29, 302, mk302ptGrid, nullptr},
    {31, 350, mk350ptGrid, nullptr},
    {35, 434, mk434ptGrid, nullptr},
    {41, 590, mk590ptGrid, nullptr},
    {47, 770, mk770ptGrid, nullptr},
    {53, 974, mk974ptGrid, nullptr},
    {59, 1202, mk1202ptGrid, nullptr},
    {65, 1454, mk1454ptGrid, nullptr},
    {71, 1730, mk1730ptGrid, nullptr},
    {77, 2030, mk2030ptGrid, nullptr},
    {83, 2354, mk2354ptGrid, nullptr},
    {89, 2702, mk2702ptGrid, nullptr},
    {95, 3074, mk3074ptGrid, nullptr},
    {101, 3470, mk3470ptGrid, nullptr},
    {107, 3890, mk3890ptGrid, nullptr},
    {113, 4334, mk4334ptGrid, nullptr},
    {119, 4802, mk4802ptGrid, nullptr},
    {125, 5294, mk5294ptGrid, nullptr},
    {131, 5810, mk5810ptGrid, nullptr},  // If you add a grid, increase LebedevGridMgr::MaxOrder.
    {0, 0, nullptr, nullptr}};

LebedevGridMgr::LebedevGridMgr() {}

void LebedevGridMgr::Initialize() {
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++) grids_[i].grid = grids_[i].mkGridFn();

    // We handle the 18-point grid separately so it doesn't
    // contaminate the list of true Lebedev grids.
    nonstandard18PointGrid_ = mk18ptGrid_nonstandard();
}

// The MagicInitializer calls LebedevGridMgr::Initialize() at program startup!
static class MagicInitializer {
   public:
    MagicInitializer() { LebedevGridMgr::Initialize(); }
} s_magic;

bool LebedevGridMgr::isUsableOrder(int order) { return findGridByOrder(order) != nullptr; }

const MassPoint *LebedevGridMgr::findGridByOrder(int order) {
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++)
        if (grids_[i].order == order) return grids_[i].grid;
    return nullptr;
}

int LebedevGridMgr::findNPointsByOrder(int order) {
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++)
        if (grids_[i].order == order) return grids_[i].npoints;
    return 0;
}

const MassPoint *LebedevGridMgr::findGridByOrder_roundUp(int order) {
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++)
        if (grids_[i].order >= order) return grids_[i].grid;
    return nullptr;  // Too high!
}

int LebedevGridMgr::findNPointsByOrder_roundUp(int order) {
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++)
        if (grids_[i].order >= order) return grids_[i].npoints;
    return 0;
}

int LebedevGridMgr::findOrderByNPoints(int npoints) {
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++)
        if (grids_[i].npoints == npoints) return grids_[i].order;
    return -1;
}

const MassPoint *LebedevGridMgr::findGridByNPoints(int npoints) {
    if (npoints == 18)  // Special case; this isn't actually a Lebedev grid, but some SG-1 atomic grids require it.
        return nonstandard18PointGrid_;
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++)
        if (grids_[i].npoints == npoints) return grids_[i].grid;
    return nullptr;
}

void LebedevGridMgr::PrintHelp() {
    outfile->Printf("  ==> Valid Lebedev Grids <==\n\n");
    outfile->Printf("\t%11s %11s\n", "Points", "Order");
    for (int i = 0; grids_[i].mkGridFn != nullptr; i++)
        outfile->Printf("\t%11d %11d\n", grids_[i].npoints, grids_[i].order);
    outfile->Printf("\n");
}

inline MassPoint LebedevGridMgr::MASSPOINT(double x, double y, double z, double w) {
    // The C++1x standard would let us bypass this silliness...
    MassPoint mp = {x, y, z, w};
    return mp;
}

int LebedevGridMgr::addPoints1(MassPoint point[], double v) {
    const double w = 4.0 * M_PI * v;
    // clang-format off
    point[0] = MASSPOINT( 1,  0,  0, w);
    point[1] = MASSPOINT(-1,  0,  0, w);
    point[2] = MASSPOINT( 0,  1,  0, w);
    point[3] = MASSPOINT( 0, -1,  0, w);
    point[4] = MASSPOINT( 0,  0,  1, w);
    point[5] = MASSPOINT( 0,  0, -1, w);
    // clang-format on
    return 6;
}

int LebedevGridMgr::addPoints2(MassPoint point[], double v) {
    const double w = 4.0 * M_PI * v;
    const double a = sqrt(0.5);
    // clang-format off
    point[0]  = MASSPOINT( 0,  a,  a, w);
    point[1]  = MASSPOINT( 0, -a,  a, w);
    point[2]  = MASSPOINT( 0,  a, -a, w);
    point[3]  = MASSPOINT( 0, -a, -a, w);
    point[4]  = MASSPOINT( a,  0,  a, w);
    point[5]  = MASSPOINT(-a,  0,  a, w);
    point[6]  = MASSPOINT( a,  0, -a, w);
    point[7]  = MASSPOINT(-a,  0, -a, w);
    point[8]  = MASSPOINT( a,  a,  0, w);
    point[9]  = MASSPOINT(-a,  a,  0, w);
    point[10] = MASSPOINT( a, -a,  0, w);
    point[11] = MASSPOINT(-a, -a,  0, w);
    // clang-format on
    return 12;
}

int LebedevGridMgr::addPoints3(MassPoint point[], double v) {
    const double w = 4.0 * M_PI * v;
    const double a = sqrt(1 / 3.);
    // clang-format off
    point[0] = MASSPOINT( a,  a,  a, w);
    point[1] = MASSPOINT(-a,  a,  a, w);
    point[2] = MASSPOINT( a, -a,  a, w);
    point[3] = MASSPOINT( a,  a, -a, w);
    point[4] = MASSPOINT(-a, -a,  a, w);
    point[5] = MASSPOINT( a, -a, -a, w);
    point[6] = MASSPOINT(-a,  a, -a, w);
    point[7] = MASSPOINT(-a, -a, -a, w);
    // clang-format on
    return 8;
}

int LebedevGridMgr::addPoints4(MassPoint point[], double v, double a) {
    const double w = 4.0 * M_PI * v;
    const double b = sqrt(1 - 2 * a * a);
    // clang-format off
    point[0]  = MASSPOINT( a,  a,  b, w);
    point[1]  = MASSPOINT(-a,  a,  b, w);
    point[2]  = MASSPOINT( a, -a,  b, w);
    point[3]  = MASSPOINT( a,  a, -b, w);
    point[4]  = MASSPOINT(-a, -a,  b, w);
    point[5]  = MASSPOINT(-a,  a, -b, w);
    point[6]  = MASSPOINT( a, -a, -b, w);
    point[7]  = MASSPOINT(-a, -a, -b, w);
    point[8]  = MASSPOINT(-a,  b,  a, w);
    point[9]  = MASSPOINT( a, -b,  a, w);
    point[10] = MASSPOINT( a,  b, -a, w);
    point[11] = MASSPOINT(-a, -b,  a, w);
    point[12] = MASSPOINT(-a,  b, -a, w);
    point[13] = MASSPOINT( a, -b, -a, w);
    point[14] = MASSPOINT(-a, -b, -a, w);
    point[15] = MASSPOINT( a,  b,  a, w);
    point[16] = MASSPOINT( b,  a,  a, w);
    point[17] = MASSPOINT(-b,  a,  a, w);
    point[18] = MASSPOINT( b, -a,  a, w);
    point[19] = MASSPOINT( b,  a, -a, w);
    point[20] = MASSPOINT(-b, -a,  a, w);
    point[21] = MASSPOINT(-b,  a, -a, w);
    point[22] = MASSPOINT( b, -a, -a, w);
    point[23] = MASSPOINT(-b, -a, -a, w);
    // clang-format on
    return 24;
}

int LebedevGridMgr::addPoints5(MassPoint point[], double v, double a) {
    const double w = 4.0 * M_PI * v;
    const double b = sqrt(1 - a * a);
    // clang-format off
    point[0]  = MASSPOINT( a,  b,  0, w);
    point[1]  = MASSPOINT(-a,  b,  0, w);
    point[2]  = MASSPOINT( a, -b,  0, w);
    point[3]  = MASSPOINT(-a, -b,  0, w);
    point[4]  = MASSPOINT( b,  a,  0, w);
    point[5]  = MASSPOINT(-b,  a,  0, w);
    point[6]  = MASSPOINT( b, -a,  0, w);
    point[7]  = MASSPOINT(-b, -a,  0, w);
    point[8]  = MASSPOINT( a,  0,  b, w);
    point[9]  = MASSPOINT(-a,  0,  b, w);
    point[10] = MASSPOINT( a,  0, -b, w);
    point[11] = MASSPOINT(-a,  0, -b, w);
    point[12] = MASSPOINT( b,  0,  a, w);
    point[13] = MASSPOINT(-b,  0,  a, w);
    point[14] = MASSPOINT( b,  0, -a, w);
    point[15] = MASSPOINT(-b,  0, -a, w);
    point[16] = MASSPOINT( 0,  a,  b, w);
    point[17] = MASSPOINT( 0, -a,  b, w);
    point[18] = MASSPOINT( 0,  a, -b, w);
    point[19] = MASSPOINT( 0, -a, -b, w);
    point[20] = MASSPOINT( 0,  b,  a, w);
    point[21] = MASSPOINT( 0, -b,  a, w);
    point[22] = MASSPOINT( 0,  b, -a, w);
    point[23] = MASSPOINT( 0, -b, -a, w);
    // clang-format on
    return 24;
}

int LebedevGridMgr::addPoints6(MassPoint point[], double v, double a, double b) {
    const double w = 4.0 * M_PI * v;
    const double c = sqrt(1 - a * a - b * b);
    // clang-format off
    point[0]  = MASSPOINT( a,  b,  c, w);
    point[1]  = MASSPOINT(-a,  b,  c, w);
    point[2]  = MASSPOINT( a, -b,  c, w);
    point[3]  = MASSPOINT( a,  b, -c, w);
    point[4]  = MASSPOINT(-a, -b,  c, w);
    point[5]  = MASSPOINT( a, -b, -c, w);
    point[6]  = MASSPOINT(-a,  b, -c, w);
    point[7]  = MASSPOINT(-a, -b, -c, w);
    point[8]  = MASSPOINT( b,  a,  c, w);
    point[9]  = MASSPOINT(-b,  a,  c, w);
    point[10] = MASSPOINT( b, -a,  c, w);
    point[11] = MASSPOINT( b,  a, -c, w);
    point[12] = MASSPOINT(-b, -a,  c, w);
    point[13] = MASSPOINT( b, -a, -c, w);
    point[14] = MASSPOINT(-b,  a, -c, w);
    point[15] = MASSPOINT(-b, -a, -c, w);
    point[16] = MASSPOINT( c,  a,  b, w);
    point[17] = MASSPOINT(-c,  a,  b, w);
    point[18] = MASSPOINT( c, -a,  b, w);
    point[19] = MASSPOINT( c,  a, -b, w);
    point[20] = MASSPOINT(-c, -a,  b, w);
    point[21] = MASSPOINT( c, -a, -b, w);
    point[22] = MASSPOINT(-c,  a, -b, w);
    point[23] = MASSPOINT(-c, -a, -b, w);
    point[24] = MASSPOINT( c,  b,  a, w);
    point[25] = MASSPOINT(-c,  b,  a, w);
    point[26] = MASSPOINT( c, -b,  a, w);
    point[27] = MASSPOINT( c,  b, -a, w);
    point[28] = MASSPOINT(-c, -b,  a, w);
    point[29] = MASSPOINT( c, -b, -a, w);
    point[30] = MASSPOINT(-c,  b, -a, w);
    point[31] = MASSPOINT(-c, -b, -a, w);
    point[32] = MASSPOINT( a,  c,  b, w);
    point[33] = MASSPOINT(-a,  c,  b, w);
    point[34] = MASSPOINT( a, -c,  b, w);
    point[35] = MASSPOINT( a,  c, -b, w);
    point[36] = MASSPOINT(-a, -c,  b, w);
    point[37] = MASSPOINT( a, -c, -b, w);
    point[38] = MASSPOINT(-a,  c, -b, w);
    point[39] = MASSPOINT(-a, -c, -b, w);
    point[40] = MASSPOINT( b,  c,  a, w);
    point[41] = MASSPOINT(-b,  c,  a, w);
    point[42] = MASSPOINT( b, -c,  a, w);
    point[43] = MASSPOINT( b,  c, -a, w);
    point[44] = MASSPOINT(-b, -c,  a, w);
    point[45] = MASSPOINT( b, -c, -a, w);
    point[46] = MASSPOINT(-b,  c, -a, w);
    point[47] = MASSPOINT(-b, -c, -a, w);
    // clang-format on
    return 48;
}

MassPoint const *LebedevGridMgr::mk1ptGrid() {
    static MassPoint grid[1];
    grid[0] = MASSPOINT(0, 0, 1, 4 * M_PI);
    return grid;
}

MassPoint const *LebedevGridMgr::mk6ptGrid() {
    static MassPoint grid[6];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 1 / 6.);
    return grid;
}

MassPoint const *LebedevGridMgr::mk14ptGrid() {
    static MassPoint grid[14];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 1 / 15.);
    it += addPoints3(it, 3 / 40.);
    return grid;
}

MassPoint const *LebedevGridMgr::mk18ptGrid_nonstandard() {
    // This non-Lebedev grid is used in SG-0.
    // SG-0 is defined in Chien and Gill, J. Comput. Chem. 27 (2006) 730-739.
    // The 18-point grid can be found on page 894 of Abramowitz and Stegun.
    static MassPoint grid[18];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 1 / 30.);
    it += addPoints2(it, 1 / 15.);
    return grid;
}

MassPoint const *LebedevGridMgr::mk26ptGrid() {
    static MassPoint grid[26];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 1 / 21.);
    it += addPoints2(it, 4 / 105.);
    it += addPoints3(it, 9 / 280.);
    return grid;
}

MassPoint const *LebedevGridMgr::mk38ptGrid() {
    static MassPoint grid[38];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 1 / 105.);
    it += addPoints3(it, 9 / 280.);
    it += addPoints5(it, 1 / 35., 0.4597008433809831E+0);  // 0.4597... = sqrt((1-sqrt(1/3.))/2) = 1/sqrt(3+sqrt(3))
    return grid;
}

MassPoint const *LebedevGridMgr::mk50ptGrid() {
    static MassPoint grid[50];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.1269841269841270E-1);
    it += addPoints2(it, 0.2257495590828924E-1);
    it += addPoints3(it, 0.2109375000000000E-1);
    it += addPoints4(it, 0.2017333553791887E-1, 0.3015113445777636E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk74ptGrid() {
    static MassPoint grid[74];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.5130671797338464E-3);
    it += addPoints2(it, 0.1660406956574204E-1);
    it += addPoints3(it, -0.2958603896103896E-1);
    it += addPoints4(it, 0.2657620708215946E-1, 0.4803844614152614E+0);
    it += addPoints5(it, 0.1652217099371571E-1, 0.3207726489807764E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk86ptGrid() {
    static MassPoint grid[86];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.1154401154401154E-1);
    it += addPoints3(it, 0.1194390908585628E-1);
    it += addPoints4(it, 0.1111055571060340E-1, 0.3696028464541502E+0);
    it += addPoints4(it, 0.1187650129453714E-1, 0.6943540066026664E+0);
    it += addPoints5(it, 0.1181230374690448E-1, 0.3742430390903412E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk110ptGrid() {
    static MassPoint grid[110];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.3828270494937162E-2);
    it += addPoints3(it, 0.9793737512487512E-2);
    it += addPoints4(it, 0.8211737283191111E-2, 0.1851156353447362E+0);
    it += addPoints4(it, 0.9942814891178103E-2, 0.6904210483822922E+0);
    it += addPoints4(it, 0.9595471336070963E-2, 0.3956894730559419E+0);
    it += addPoints5(it, 0.9694996361663028E-2, 0.4783690288121502E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk146ptGrid() {
    static MassPoint grid[146];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.5996313688621381E-3);
    it += addPoints2(it, 0.7372999718620756E-2);
    it += addPoints3(it, 0.7210515360144488E-2);
    it += addPoints4(it, 0.7116355493117555E-2, 0.6764410400114264E+0);
    it += addPoints4(it, 0.6753829486314477E-2, 0.4174961227965453E+0);
    it += addPoints4(it, 0.7574394159054034E-2, 0.1574676672039082E+0);
    it += addPoints6(it, 0.6991087353303262E-2, 0.1403553811713183E+0, 0.4493328323269557E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk170ptGrid() {
    static MassPoint grid[170];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.5544842902037365E-2);
    it += addPoints2(it, 0.6071332770670752E-2);
    it += addPoints3(it, 0.6383674773515093E-2);
    it += addPoints4(it, 0.5183387587747790E-2, 0.2551252621114134E+0);
    it += addPoints4(it, 0.6317929009813725E-2, 0.6743601460362766E+0);
    it += addPoints4(it, 0.6201670006589077E-2, 0.4318910696719410E+0);
    it += addPoints5(it, 0.5477143385137348E-2, 0.2613931360335988E+0);
    it += addPoints6(it, 0.5968383987681156E-2, 0.4990453161796037E+0, 0.1446630744325115E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk194ptGrid() {
    static MassPoint grid[194];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.1782340447244611E-2);
    it += addPoints2(it, 0.5716905949977102E-2);
    it += addPoints3(it, 0.5573383178848738E-2);
    it += addPoints4(it, 0.5608704082587997E-2, 0.6712973442695226E+0);
    it += addPoints4(it, 0.5158237711805383E-2, 0.2892465627575439E+0);
    it += addPoints4(it, 0.5518771467273614E-2, 0.4446933178717437E+0);
    it += addPoints4(it, 0.4106777028169394E-2, 0.1299335447650067E+0);
    it += addPoints5(it, 0.5051846064614808E-2, 0.3457702197611283E+0);
    it += addPoints6(it, 0.5530248916233094E-2, 0.1590417105383530E+0, 0.8360360154824589E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk230ptGrid() {
    static MassPoint grid[230];
    MassPoint *it = &grid[0];
    it += addPoints1(it, -0.5522639919727325E-1);
    it += addPoints3(it, 0.4450274607445226E-2);
    it += addPoints4(it, 0.4496841067921404E-2, 0.4492044687397611E+0);
    it += addPoints4(it, 0.5049153450478750E-2, 0.2520419490210201E+0);
    it += addPoints4(it, 0.3976408018051883E-2, 0.6981906658447242E+0);
    it += addPoints4(it, 0.4401400650381014E-2, 0.6587405243460960E+0);
    it += addPoints4(it, 0.1724544350544401E-1, 0.4038544050097660E-1);
    it += addPoints5(it, 0.4231083095357343E-2, 0.5823842309715585E+0);
    it += addPoints5(it, 0.5198069864064399E-2, 0.3545877390518688E+0);
    it += addPoints6(it, 0.4695720972568883E-2, 0.2272181808998187E+0, 0.4864661535886647E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk266ptGrid() {
    static MassPoint grid[266];
    MassPoint *it = &grid[0];
    it += addPoints1(it, -0.1313769127326952E-2);
    it += addPoints2(it, -0.2522728704859336E-2);
    it += addPoints3(it, 0.4186853881700583E-2);
    it += addPoints4(it, 0.5315167977810885E-2, 0.7039373391585475E+0);
    it += addPoints4(it, 0.4047142377086219E-2, 0.1012526248572414E+0);
    it += addPoints4(it, 0.4112482394406990E-2, 0.4647448726420539E+0);
    it += addPoints4(it, 0.3595584899758782E-2, 0.3277420654971629E+0);
    it += addPoints4(it, 0.4256131351428158E-2, 0.6620338663699974E+0);
    it += addPoints5(it, 0.4229582700647240E-2, 0.8506508083520399E+0);
    it += addPoints6(it, 0.4080914225780505E-2, 0.3233484542692899E+0, 0.1153112011009701E+0);
    it += addPoints6(it, 0.4071467593830964E-2, 0.2314790158712601E+0, 0.5244939240922365E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk302ptGrid() {
    static MassPoint grid[302];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.8545911725128148E-3);
    it += addPoints3(it, 0.3599119285025571E-2);
    it += addPoints4(it, 0.3449788424305883E-2, 0.3515640345570105E+0);
    it += addPoints4(it, 0.3604822601419882E-2, 0.6566329410219612E+0);
    it += addPoints4(it, 0.3576729661743367E-2, 0.4729054132581005E+0);
    it += addPoints4(it, 0.2352101413689164E-2, 0.9618308522614784E-1);
    it += addPoints4(it, 0.3108953122413675E-2, 0.2219645236294178E+0);
    it += addPoints4(it, 0.3650045807677255E-2, 0.7011766416089545E+0);
    it += addPoints5(it, 0.2982344963171804E-2, 0.2644152887060663E+0);
    it += addPoints5(it, 0.3600820932216460E-2, 0.5718955891878961E+0);
    it += addPoints6(it, 0.3571540554273387E-2, 0.2510034751770465E+0, 0.8000727494073952E+0);
    it += addPoints6(it, 0.3392312205006170E-2, 0.1233548532583327E+0, 0.4127724083168531E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk350ptGrid() {
    static MassPoint grid[350];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.3006796749453936E-2);
    it += addPoints3(it, 0.3050627745650771E-2);
    it += addPoints4(it, 0.1621104600288991E-2, 0.7068965463912316E+0);
    it += addPoints4(it, 0.3005701484901752E-2, 0.4794682625712025E+0);
    it += addPoints4(it, 0.2990992529653774E-2, 0.1927533154878019E+0);
    it += addPoints4(it, 0.2982170644107595E-2, 0.6930357961327123E+0);
    it += addPoints4(it, 0.2721564237310992E-2, 0.3608302115520091E+0);
    it += addPoints4(it, 0.3033513795811141E-2, 0.6498486161496169E+0);
    it += addPoints5(it, 0.3007949555218533E-2, 0.1932945013230339E+0);
    it += addPoints5(it, 0.2881964603055307E-2, 0.3800494919899303E+0);
    it += addPoints6(it, 0.2958357626535696E-2, 0.2899558825499574E+0, 0.7934537856582316E+0);
    it += addPoints6(it, 0.3036020026407088E-2, 0.9684121455103957E-1, 0.8280801506686862E+0);
    it += addPoints6(it, 0.2832187403926303E-2, 0.1833434647041659E+0, 0.9074658265305127E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk434ptGrid() {
    static MassPoint grid[434];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.5265897968224436E-3);
    it += addPoints2(it, 0.2548219972002607E-2);
    it += addPoints3(it, 0.2512317418927307E-2);
    it += addPoints4(it, 0.2530403801186355E-2, 0.6909346307509111E+0);
    it += addPoints4(it, 0.2014279020918528E-2, 0.1774836054609158E+0);
    it += addPoints4(it, 0.2501725168402936E-2, 0.4914342637784746E+0);
    it += addPoints4(it, 0.2513267174597564E-2, 0.6456664707424256E+0);
    it += addPoints4(it, 0.2302694782227416E-2, 0.2861289010307638E+0);
    it += addPoints4(it, 0.1462495621594614E-2, 0.7568084367178018E-1);
    it += addPoints4(it, 0.2445373437312980E-2, 0.3927259763368002E+0);
    it += addPoints5(it, 0.2417442375638981E-2, 0.8818132877794288E+0);
    it += addPoints5(it, 0.1910951282179532E-2, 0.9776428111182649E+0);
    it += addPoints6(it, 0.2416930044324775E-2, 0.2054823696403044E+0, 0.8689460322872412E+0);
    it += addPoints6(it, 0.2512236854563495E-2, 0.5905157048925271E+0, 0.7999278543857286E+0);
    it += addPoints6(it, 0.2496644054553086E-2, 0.5550152361076807E+0, 0.7717462626915901E+0);
    it += addPoints6(it, 0.2236607760437849E-2, 0.9371809858553722E+0, 0.3344363145343455E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk590ptGrid() {
    static MassPoint grid[590];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.3095121295306187E-3);
    it += addPoints3(it, 0.1852379698597489E-2);
    it += addPoints4(it, 0.1871790639277744E-2, 0.7040954938227469E+0);
    it += addPoints4(it, 0.1858812585438317E-2, 0.6807744066455243E+0);
    it += addPoints4(it, 0.1852028828296213E-2, 0.6372546939258752E+0);
    it += addPoints4(it, 0.1846715956151242E-2, 0.5044419707800358E+0);
    it += addPoints4(it, 0.1818471778162769E-2, 0.4215761784010967E+0);
    it += addPoints4(it, 0.1749564657281154E-2, 0.3317920736472123E+0);
    it += addPoints4(it, 0.1617210647254411E-2, 0.2384736701421887E+0);
    it += addPoints4(it, 0.1384737234851692E-2, 0.1459036449157763E+0);
    it += addPoints4(it, 0.9764331165051050E-3, 0.6095034115507196E-1);
    it += addPoints5(it, 0.1857161196774078E-2, 0.6116843442009876E+0);
    it += addPoints5(it, 0.1705153996395864E-2, 0.3964755348199858E+0);
    it += addPoints5(it, 0.1300321685886048E-2, 0.1724782009907724E+0);
    it += addPoints6(it, 0.1842866472905286E-2, 0.5610263808622060E+0, 0.3518280927733519E+0);
    it += addPoints6(it, 0.1802658934377451E-2, 0.4742392842551980E+0, 0.2634716655937950E+0);
    it += addPoints6(it, 0.1849830560443660E-2, 0.5984126497885380E+0, 0.1816640840360209E+0);
    it += addPoints6(it, 0.1713904507106709E-2, 0.3791035407695563E+0, 0.1720795225656878E+0);
    it += addPoints6(it, 0.1555213603396808E-2, 0.2778673190586244E+0, 0.8213021581932511E-1);
    it += addPoints6(it, 0.1802239128008525E-2, 0.5033564271075117E+0, 0.8999205842074875E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk770ptGrid() {
    static MassPoint grid[770];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.2192942088181184E-3);
    it += addPoints2(it, 0.1436433617319080E-2);
    it += addPoints3(it, 0.1421940344335877E-2);
    it += addPoints4(it, 0.6798123511050502E-3, 0.5087204410502360E-1);
    it += addPoints4(it, 0.9913184235294912E-3, 0.1228198790178831E+0);
    it += addPoints4(it, 0.1180207833238949E-2, 0.2026890814408786E+0);
    it += addPoints4(it, 0.1296599602080921E-2, 0.2847745156464294E+0);
    it += addPoints4(it, 0.1365871427428316E-2, 0.3656719078978026E+0);
    it += addPoints4(it, 0.1402988604775325E-2, 0.4428264886713469E+0);
    it += addPoints4(it, 0.1418645563595609E-2, 0.5140619627249735E+0);
    it += addPoints4(it, 0.1421376741851662E-2, 0.6306401219166803E+0);
    it += addPoints4(it, 0.1423996475490962E-2, 0.6716883332022612E+0);
    it += addPoints4(it, 0.1431554042178567E-2, 0.6979792685336881E+0);
    it += addPoints5(it, 0.9254401499865368E-3, 0.1446865674195309E+0);
    it += addPoints5(it, 0.1250239995053509E-2, 0.3390263475411216E+0);
    it += addPoints5(it, 0.1394365843329230E-2, 0.5335804651263506E+0);
    it += addPoints6(it, 0.1127089094671749E-2, 0.6944024393349413E-1, 0.2355187894242326E+0);
    it += addPoints6(it, 0.1345753760910670E-2, 0.2269004109529460E+0, 0.4102182474045730E+0);
    it += addPoints6(it, 0.1424957283316783E-2, 0.8025574607775339E-1, 0.6214302417481605E+0);
    it += addPoints6(it, 0.1261523341237750E-2, 0.1467999527896572E+0, 0.3245284345717394E+0);
    it += addPoints6(it, 0.1392547106052696E-2, 0.1571507769824727E+0, 0.5224482189696630E+0);
    it += addPoints6(it, 0.1418761677877656E-2, 0.2365702993157246E+0, 0.6017546634089558E+0);
    it += addPoints6(it, 0.1338366684479554E-2, 0.7714815866765732E-1, 0.4346575516141163E+0);
    it += addPoints6(it, 0.1393700862676131E-2, 0.3062936666210730E+0, 0.4908826589037616E+0);
    it += addPoints6(it, 0.1415914757466932E-2, 0.3822477379524787E+0, 0.5648768149099500E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk974ptGrid() {
    static MassPoint grid[974];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.1438294190527431E-3);
    it += addPoints3(it, 0.1125772288287004E-2);
    it += addPoints4(it, 0.4948029341949241E-3, 0.4292963545341347E-1);
    it += addPoints4(it, 0.7357990109125470E-3, 0.1051426854086404E+0);
    it += addPoints4(it, 0.8889132771304384E-3, 0.1750024867623087E+0);
    it += addPoints4(it, 0.9888347838921435E-3, 0.2477653379650257E+0);
    it += addPoints4(it, 0.1053299681709471E-2, 0.3206567123955957E+0);
    it += addPoints4(it, 0.1092778807014578E-2, 0.3916520749849983E+0);
    it += addPoints4(it, 0.1114389394063227E-2, 0.4590825874187624E+0);
    it += addPoints4(it, 0.1123724788051555E-2, 0.5214563888415861E+0);
    it += addPoints4(it, 0.1125239325243814E-2, 0.6253170244654199E+0);
    it += addPoints4(it, 0.1126153271815905E-2, 0.6637926744523170E+0);
    it += addPoints4(it, 0.1130286931123841E-2, 0.6910410398498301E+0);
    it += addPoints4(it, 0.1134986534363955E-2, 0.7052907007457760E+0);
    it += addPoints5(it, 0.6823367927109931E-3, 0.1236686762657990E+0);
    it += addPoints5(it, 0.9454158160447096E-3, 0.2940777114468387E+0);
    it += addPoints5(it, 0.1074429975385679E-2, 0.4697753849207649E+0);
    it += addPoints5(it, 0.1129300086569132E-2, 0.6334563241139567E+0);
    it += addPoints6(it, 0.8436884500901954E-3, 0.5974048614181342E-1, 0.2029128752777523E+0);
    it += addPoints6(it, 0.1075255720448885E-2, 0.1375760408473636E+0, 0.4602621942484054E+0);
    it += addPoints6(it, 0.1108577236864462E-2, 0.3391016526336286E+0, 0.5030673999662036E+0);
    it += addPoints6(it, 0.9566475323783357E-3, 0.1271675191439820E+0, 0.2817606422442134E+0);
    it += addPoints6(it, 0.1080663250717391E-2, 0.2693120740413512E+0, 0.4331561291720157E+0);
    it += addPoints6(it, 0.1126797131196295E-2, 0.1419786452601918E+0, 0.6256167358580814E+0);
    it += addPoints6(it, 0.1022568715358061E-2, 0.6709284600738255E-1, 0.3798395216859157E+0);
    it += addPoints6(it, 0.1108960267713108E-2, 0.7057738183256172E-1, 0.5517505421423520E+0);
    it += addPoints6(it, 0.1122790653435766E-2, 0.2783888477882155E+0, 0.6029619156159187E+0);
    it += addPoints6(it, 0.1032401847117460E-2, 0.1979578938917407E+0, 0.3589606329589096E+0);
    it += addPoints6(it, 0.1107249382283854E-2, 0.2087307061103274E+0, 0.5348666438135476E+0);
    it += addPoints6(it, 0.1121780048519972E-2, 0.4055122137872836E+0, 0.5674997546074373E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk1202ptGrid() {
    static MassPoint grid[1202];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.1105189233267572E-3);
    it += addPoints2(it, 0.9205232738090741E-3);
    it += addPoints3(it, 0.9133159786443561E-3);
    it += addPoints4(it, 0.3690421898017899E-3, 0.3712636449657089E-1);
    it += addPoints4(it, 0.5603990928680660E-3, 0.9140060412262223E-1);
    it += addPoints4(it, 0.6865297629282609E-3, 0.1531077852469906E+0);
    it += addPoints4(it, 0.7720338551145630E-3, 0.2180928891660612E+0);
    it += addPoints4(it, 0.8301545958894795E-3, 0.2839874532200175E+0);
    it += addPoints4(it, 0.8686692550179628E-3, 0.3491177600963764E+0);
    it += addPoints4(it, 0.8927076285846890E-3, 0.4121431461444309E+0);
    it += addPoints4(it, 0.9060820238568219E-3, 0.4718993627149127E+0);
    it += addPoints4(it, 0.9119777254940867E-3, 0.5273145452842337E+0);
    it += addPoints4(it, 0.9128720138604181E-3, 0.6209475332444019E+0);
    it += addPoints4(it, 0.9130714935691735E-3, 0.6569722711857291E+0);
    it += addPoints4(it, 0.9152873784554116E-3, 0.6841788309070143E+0);
    it += addPoints4(it, 0.9187436274321654E-3, 0.7012604330123631E+0);
    it += addPoints5(it, 0.5176977312965694E-3, 0.1072382215478166E+0);
    it += addPoints5(it, 0.7331143682101417E-3, 0.2582068959496968E+0);
    it += addPoints5(it, 0.8463232836379928E-3, 0.4172752955306717E+0);
    it += addPoints5(it, 0.9031122694253992E-3, 0.5700366911792503E+0);
    it += addPoints6(it, 0.6485778453163257E-3, 0.9827986018263947E+0, 0.1771774022615325E+0);
    it += addPoints6(it, 0.7435030910982369E-3, 0.9624249230326228E+0, 0.2475716463426288E+0);
    it += addPoints6(it, 0.7998527891839054E-3, 0.9402007994128811E+0, 0.3354616289066489E+0);
    it += addPoints6(it, 0.8101731497468018E-3, 0.9320822040143202E+0, 0.3173615246611977E+0);
    it += addPoints6(it, 0.8483389574594331E-3, 0.9043674199393299E+0, 0.4090268427085357E+0);
    it += addPoints6(it, 0.8556299257311812E-3, 0.8912407560074747E+0, 0.3854291150669224E+0);
    it += addPoints6(it, 0.8803208679738260E-3, 0.8676435628462708E+0, 0.4932221184851285E+0);
    it += addPoints6(it, 0.8811048182425720E-3, 0.8581979986041619E+0, 0.4785320675922435E+0);
    it += addPoints6(it, 0.8850282341265444E-3, 0.8396753624049856E+0, 0.4507422593157064E+0);
    it += addPoints6(it, 0.9021342299040653E-3, 0.8165288564022188E+0, 0.5632123020762100E+0);
    it += addPoints6(it, 0.9010091677105086E-3, 0.8015469370783529E+0, 0.5434303569693900E+0);
    it += addPoints6(it, 0.9022692938426915E-3, 0.7773563069070351E+0, 0.5123518486419871E+0);
    it += addPoints6(it, 0.9158016174693465E-3, 0.7661621213900394E+0, 0.6394279634749102E+0);
    it += addPoints6(it, 0.9131578003189435E-3, 0.7553584143533510E+0, 0.6269805509024392E+0);
    it += addPoints6(it, 0.9107813579482705E-3, 0.7344305757559503E+0, 0.6031161693096310E+0);
    it += addPoints6(it, 0.9105760258970126E-3, 0.7043837184021765E+0, 0.5693702498468441E+0);
    return grid;
}

MassPoint const *LebedevGridMgr::mk1454ptGrid() {
    static MassPoint grid[1454];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.7777160743261247E-4);
    it += addPoints3(it, 0.7557646413004701E-3);
    it += addPoints4(it, 0.2841633806090617E-3, 0.3229290663413854E-1);
    it += addPoints4(it, 0.4374419127053555E-3, 0.8036733271462222E-1);
    it += addPoints4(it, 0.5417174740872172E-3, 0.1354289960531653E+0);
    it += addPoints4(it, 0.6148000891358593E-3, 0.1938963861114426E+0);
    it += addPoints4(it, 0.6664394485800705E-3, 0.2537343715011275E+0);
    it += addPoints4(it, 0.7025039356923220E-3, 0.3135251434752570E+0);
    it += addPoints4(it, 0.7268511789249627E-3, 0.3721558339375338E+0);
    it += addPoints4(it, 0.7422637534208629E-3, 0.4286809575195696E+0);
    it += addPoints4(it, 0.7509545035841214E-3, 0.4822510128282994E+0);
    it += addPoints4(it, 0.7548535057718401E-3, 0.5320679333566263E+0);
    it += addPoints4(it, 0.7554088969774001E-3, 0.6172998195394274E+0);
    it += addPoints4(it, 0.7553147174442808E-3, 0.6510679849127481E+0);
    it += addPoints4(it, 0.7564767653292297E-3, 0.6777315251687360E+0);
    it += addPoints4(it, 0.7587991808518730E-3, 0.6963109410648741E+0);
    it += addPoints4(it, 0.7608261832033027E-3, 0.7058935009831749E+0);
    it += addPoints5(it, 0.4021680447874916E-3, 0.9955546194091857E+0);
    it += addPoints5(it, 0.5804871793945964E-3, 0.9734115901794209E+0);
    it += addPoints5(it, 0.6792151955945159E-3, 0.9275693732388626E+0);
    it += addPoints5(it, 0.7336741211286294E-3, 0.8568022422795103E+0);
    it += addPoints5(it, 0.7581866300989608E-3, 0.7623495553719372E+0);
    it += addPoints6(it, 0.7538257859800743E-3, 0.5707522908892223E+0, 0.4387028039889501E+0);
    it += addPoints6(it, 0.7483517247053123E-3, 0.5196463388403083E+0, 0.3858908414762617E+0);
    it += addPoints6(it, 0.7371763661112059E-3, 0.4646337531215351E+0, 0.3301937372343854E+0);
    it += addPoints6(it, 0.7183448895756934E-3, 0.4063901697557691E+0, 0.2725423573563777E+0);
    it += addPoints6(it, 0.6895815529822191E-3, 0.3456329466643087E+0, 0.2139510237495250E+0);
    it += addPoints6(it, 0.6480105801792886E-3, 0.2831395121050332E+0, 0.1555922309786647E+0);
    it += addPoints6(it, 0.5897558896594636E-3, 0.2197682022925330E+0, 0.9892878979686097E-1);
    it += addPoints6(it, 0.5095708849247346E-3, 0.1564696098650355E+0, 0.4598642910675510E-1);
    it += addPoints6(it, 0.7536906428909755E-3, 0.6027356673721295E+0, 0.3376625140173426E+0);
    it += addPoints6(it, 0.7472505965575118E-3, 0.5496032320255096E+0, 0.2822301309727988E+0);
    it += addPoints6(it, 0.7343017132279698E-3, 0.4921707755234567E+0, 0.2248632342592540E+0);
    it += addPoints6(it, 0.7130871582177445E-3, 0.4309422998598483E+0, 0.1666224723456479E+0);
    it += addPoints6(it, 0.6817022032112776E-3, 0.3664108182313672E+0, 0.1086964901822169E+0);
    it += addPoints6(it, 0.6380941145604121E-3, 0.2990189057758436E+0, 0.5251989784120085E-1);
    it += addPoints6(it, 0.7550381377920310E-3, 0.6268724013144998E+0, 0.2297523657550023E+0);
    it += addPoints6(it, 0.7478646640144802E-3, 0.5707324144834607E+0, 0.1723080607093800E+0);
    it += addPoints6(it, 0.7335918720601220E-3, 0.5096360901960365E+0, 0.1140238465390513E+0);
    it += addPoints6(it, 0.7110120527658118E-3, 0.4438729938312456E+0, 0.5611522095882537E-1);
    it += addPoints6(it, 0.7571363978689501E-3, 0.6419978471082389E+0, 0.1164174423140873E+0);
    it += addPoints6(it, 0.7489908329079234E-3, 0.5817218061802611E+0, 0.5797589531445219E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk1730ptGrid() {
    static MassPoint grid[1730];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.6309049437420976E-4);
    it += addPoints2(it, 0.6398287705571748E-3);
    it += addPoints3(it, 0.6357185073530720E-3);
    it += addPoints4(it, 0.2221207162188168E-3, 0.2860923126194662E-1);
    it += addPoints4(it, 0.3475784022286848E-3, 0.7142556767711522E-1);
    it += addPoints4(it, 0.4350742443589804E-3, 0.1209199540995559E+0);
    it += addPoints4(it, 0.4978569136522127E-3, 0.1738673106594379E+0);
    it += addPoints4(it, 0.5435036221998053E-3, 0.2284645438467734E+0);
    it += addPoints4(it, 0.5765913388219542E-3, 0.2834807671701512E+0);
    it += addPoints4(it, 0.6001200359226003E-3, 0.3379680145467339E+0);
    it += addPoints4(it, 0.6162178172717512E-3, 0.3911355454819537E+0);
    it += addPoints4(it, 0.6265218152438485E-3, 0.4422860353001403E+0);
    it += addPoints4(it, 0.6323987160974212E-3, 0.4907781568726057E+0);
    it += addPoints4(it, 0.6350767851540569E-3, 0.5360006153211468E+0);
    it += addPoints4(it, 0.6354362775297107E-3, 0.6142105973596603E+0);
    it += addPoints4(it, 0.6352302462706235E-3, 0.6459300387977504E+0);
    it += addPoints4(it, 0.6358117881417972E-3, 0.6718056125089225E+0);
    it += addPoints4(it, 0.6373101590310117E-3, 0.6910888533186254E+0);
    it += addPoints4(it, 0.6390428961368665E-3, 0.7030467416823252E+0);
    it += addPoints5(it, 0.3186913449946576E-3, 0.8354951166354646E-1);
    it += addPoints5(it, 0.4678028558591711E-3, 0.2050143009099486E+0);
    it += addPoints5(it, 0.5538829697598626E-3, 0.3370208290706637E+0);
    it += addPoints5(it, 0.6044475907190476E-3, 0.4689051484233963E+0);
    it += addPoints5(it, 0.6313575103509012E-3, 0.5939400424557334E+0);
    it += addPoints6(it, 0.4078626431855630E-3, 0.1394983311832261E+0, 0.4097581162050343E-1);
    it += addPoints6(it, 0.4759933057812725E-3, 0.1967999180485014E+0, 0.8851987391293348E-1);
    it += addPoints6(it, 0.5268151186413440E-3, 0.2546183732548967E+0, 0.1397680182969819E+0);
    it += addPoints6(it, 0.5643048560507316E-3, 0.3121281074713875E+0, 0.1929452542226526E+0);
    it += addPoints6(it, 0.5914501076613073E-3, 0.3685981078502492E+0, 0.2467898337061562E+0);
    it += addPoints6(it, 0.6104561257874195E-3, 0.4233760321547856E+0, 0.3003104124785409E+0);
    it += addPoints6(it, 0.6230252860707806E-3, 0.4758671236059246E+0, 0.3526684328175033E+0);
    it += addPoints6(it, 0.6305618761760796E-3, 0.5255178579796463E+0, 0.4031134861145713E+0);
    it += addPoints6(it, 0.6343092767597889E-3, 0.5718025633734589E+0, 0.4509426448342351E+0);
    it += addPoints6(it, 0.5176268945737826E-3, 0.2686927772723415E+0, 0.4711322502423248E-1);
    it += addPoints6(it, 0.5564840313313692E-3, 0.3306006819904809E+0, 0.9784487303942695E-1);
    it += addPoints6(it, 0.5856426671038980E-3, 0.3904906850594983E+0, 0.1505395810025273E+0);
    it += addPoints6(it, 0.6066386925777091E-3, 0.4479957951904390E+0, 0.2039728156296050E+0);
    it += addPoints6(it, 0.6208824962234458E-3, 0.5027076848919780E+0, 0.2571529941121107E+0);
    it += addPoints6(it, 0.6296314297822907E-3, 0.5542087392260217E+0, 0.3092191375815670E+0);
    it += addPoints6(it, 0.6340423756791859E-3, 0.6020850887375187E+0, 0.3593807506130276E+0);
    it += addPoints6(it, 0.5829627677107342E-3, 0.4019851409179594E+0, 0.5063389934378671E-1);
    it += addPoints6(it, 0.6048693376081110E-3, 0.4635614567449800E+0, 0.1032422269160612E+0);
    it += addPoints6(it, 0.6202362317732461E-3, 0.5215860931591575E+0, 0.1566322094006254E+0);
    it += addPoints6(it, 0.6299005328403779E-3, 0.5758202499099271E+0, 0.2098082827491099E+0);
    it += addPoints6(it, 0.6347722390609353E-3, 0.6259893683876795E+0, 0.2618824114553391E+0);
    it += addPoints6(it, 0.6203778981238834E-3, 0.5313795124811891E+0, 0.5263245019338556E-1);
    it += addPoints6(it, 0.6308414671239979E-3, 0.5893317955931995E+0, 0.1061059730982005E+0);
    it += addPoints6(it, 0.6362706466959498E-3, 0.6426246321215801E+0, 0.1594171564034221E+0);
    it += addPoints6(it, 0.6375414170333233E-3, 0.6511904367376113E+0, 0.5354789536565540E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk2030ptGrid() {
    static MassPoint grid[2030];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.4656031899197431E-4);
    it += addPoints3(it, 0.5421549195295507E-3);
    it += addPoints4(it, 0.1778522133346553E-3, 0.2540835336814348E-1);
    it += addPoints4(it, 0.2811325405682796E-3, 0.6399322800504915E-1);
    it += addPoints4(it, 0.3548896312631459E-3, 0.1088269469804125E+0);
    it += addPoints4(it, 0.4090310897173364E-3, 0.1570670798818287E+0);
    it += addPoints4(it, 0.4493286134169965E-3, 0.2071163932282514E+0);
    it += addPoints4(it, 0.4793728447962723E-3, 0.2578914044450844E+0);
    it += addPoints4(it, 0.5015415319164265E-3, 0.3085687558169623E+0);
    it += addPoints4(it, 0.5175127372677937E-3, 0.3584719706267024E+0);
    it += addPoints4(it, 0.5285522262081019E-3, 0.4070135594428709E+0);
    it += addPoints4(it, 0.5356832703713962E-3, 0.4536618626222638E+0);
    it += addPoints4(it, 0.5397914736175170E-3, 0.4979195686463577E+0);
    it += addPoints4(it, 0.5416899441599930E-3, 0.5393075111126999E+0);
    it += addPoints4(it, 0.5419308476889938E-3, 0.6115617676843916E+0);
    it += addPoints4(it, 0.5416936902030596E-3, 0.6414308435160159E+0);
    it += addPoints4(it, 0.5419544338703164E-3, 0.6664099412721607E+0);
    it += addPoints4(it, 0.5428983656630975E-3, 0.6859161771214913E+0);
    it += addPoints4(it, 0.5442286500098193E-3, 0.6993625593503890E+0);
    it += addPoints4(it, 0.5452250345057301E-3, 0.7062393387719380E+0);
    it += addPoints5(it, 0.2568002497728530E-3, 0.7479028168349763E-1);
    it += addPoints5(it, 0.3827211700292145E-3, 0.1848951153969366E+0);
    it += addPoints5(it, 0.4579491561917824E-3, 0.3059529066581305E+0);
    it += addPoints5(it, 0.5042003969083574E-3, 0.4285556101021362E+0);
    it += addPoints5(it, 0.5312708889976025E-3, 0.5468758653496526E+0);
    it += addPoints5(it, 0.5438401790747117E-3, 0.6565821978343439E+0);
    it += addPoints6(it, 0.3316041873197344E-3, 0.1253901572367117E+0, 0.3681917226439641E-1);
    it += addPoints6(it, 0.3899113567153771E-3, 0.1775721510383941E+0, 0.7982487607213301E-1);
    it += addPoints6(it, 0.4343343327201309E-3, 0.2305693358216114E+0, 0.1264640966592335E+0);
    it += addPoints6(it, 0.4679415262318919E-3, 0.2836502845992063E+0, 0.1751585683418957E+0);
    it += addPoints6(it, 0.4930847981631031E-3, 0.3361794746232590E+0, 0.2247995907632670E+0);
    it += addPoints6(it, 0.5115031867540091E-3, 0.3875979172264824E+0, 0.2745299257422246E+0);
    it += addPoints6(it, 0.5245217148457367E-3, 0.4374019316999074E+0, 0.3236373482441118E+0);
    it += addPoints6(it, 0.5332041499895321E-3, 0.4851275843340022E+0, 0.3714967859436741E+0);
    it += addPoints6(it, 0.5384583126021542E-3, 0.5303391803806868E+0, 0.4175353646321745E+0);
    it += addPoints6(it, 0.5411067210798852E-3, 0.5726197380596287E+0, 0.4612084406355461E+0);
    it += addPoints6(it, 0.4259797391468714E-3, 0.2431520732564863E+0, 0.4258040133043952E-1);
    it += addPoints6(it, 0.4604931368460021E-3, 0.3002096800895869E+0, 0.8869424306722721E-1);
    it += addPoints6(it, 0.4871814878255202E-3, 0.3558554457457432E+0, 0.1368811706510655E+0);
    it += addPoints6(it, 0.5072242910074885E-3, 0.4097782537048887E+0, 0.1860739985015033E+0);
    it += addPoints6(it, 0.5217069845235350E-3, 0.4616337666067458E+0, 0.2354235077395853E+0);
    it += addPoints6(it, 0.5315785966280310E-3, 0.5110707008417874E+0, 0.2842074921347011E+0);
    it += addPoints6(it, 0.5376833708758905E-3, 0.5577415286163795E+0, 0.3317784414984102E+0);
    it += addPoints6(it, 0.5408032092069521E-3, 0.6013060431366950E+0, 0.3775299002040700E+0);
    it += addPoints6(it, 0.4842744917904866E-3, 0.3661596767261781E+0, 0.4599367887164592E-1);
    it += addPoints6(it, 0.5048926076188130E-3, 0.4237633153506581E+0, 0.9404893773654421E-1);
    it += addPoints6(it, 0.5202607980478373E-3, 0.4786328454658452E+0, 0.1431377109091971E+0);
    it += addPoints6(it, 0.5309932388325743E-3, 0.5305702076789774E+0, 0.1924186388843570E+0);
    it += addPoints6(it, 0.5377419770895208E-3, 0.5793436224231788E+0, 0.2411590944775190E+0);
    it += addPoints6(it, 0.5411696331677717E-3, 0.6247069017094747E+0, 0.2886871491583605E+0);
    it += addPoints6(it, 0.5197996293282420E-3, 0.4874315552535204E+0, 0.4804978774953206E-1);
    it += addPoints6(it, 0.5311120836622945E-3, 0.5427337322059053E+0, 0.9716857199366665E-1);
    it += addPoints6(it, 0.5384309319956951E-3, 0.5943493747246700E+0, 0.1465205839795055E+0);
    it += addPoints6(it, 0.5421859504051886E-3, 0.6421314033564943E+0, 0.1953579449803574E+0);
    it += addPoints6(it, 0.5390948355046314E-3, 0.6020628374713980E+0, 0.4916375015738108E-1);
    it += addPoints6(it, 0.5433312705027845E-3, 0.6529222529856881E+0, 0.9861621540127005E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk2354ptGrid() {
    static MassPoint grid[2354];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.3922616270665292E-4);
    it += addPoints2(it, 0.4703831750854424E-3);
    it += addPoints3(it, 0.4678202801282136E-3);
    it += addPoints4(it, 0.1437832228979900E-3, 0.2290024646530589E-1);
    it += addPoints4(it, 0.2303572493577644E-3, 0.5779086652271284E-1);
    it += addPoints4(it, 0.2933110752447454E-3, 0.9863103576375984E-1);
    it += addPoints4(it, 0.3402905998359838E-3, 0.1428155792982185E+0);
    it += addPoints4(it, 0.3759138466870372E-3, 0.1888978116601463E+0);
    it += addPoints4(it, 0.4030638447899798E-3, 0.2359091682970210E+0);
    it += addPoints4(it, 0.4236591432242211E-3, 0.2831228833706171E+0);
    it += addPoints4(it, 0.4390522656946746E-3, 0.3299495857966693E+0);
    it += addPoints4(it, 0.4502523466626247E-3, 0.3758840802660796E+0);
    it += addPoints4(it, 0.4580577727783541E-3, 0.4204751831009480E+0);
    it += addPoints4(it, 0.4631391616615899E-3, 0.4633068518751051E+0);
    it += addPoints4(it, 0.4660928953698676E-3, 0.5039849474507313E+0);
    it += addPoints4(it, 0.4674751807936953E-3, 0.5421265793440747E+0);
    it += addPoints4(it, 0.4676414903932920E-3, 0.6092660230557310E+0);
    it += addPoints4(it, 0.4674086492347870E-3, 0.6374654204984869E+0);
    it += addPoints4(it, 0.4674928539483207E-3, 0.6615136472609892E+0);
    it += addPoints4(it, 0.4680748979686447E-3, 0.6809487285958127E+0);
    it += addPoints4(it, 0.4690449806389040E-3, 0.6952980021665196E+0);
    it += addPoints4(it, 0.4699877075860818E-3, 0.7041245497695400E+0);
    it += addPoints5(it, 0.2099942281069176E-3, 0.6744033088306065E-1);
    it += addPoints5(it, 0.3172269150712804E-3, 0.1678684485334166E+0);
    it += addPoints5(it, 0.3832051358546523E-3, 0.2793559049539613E+0);
    it += addPoints5(it, 0.4252193818146985E-3, 0.3935264218057639E+0);
    it += addPoints5(it, 0.4513807963755000E-3, 0.5052629268232558E+0);
    it += addPoints5(it, 0.4657797469114178E-3, 0.6107905315437531E+0);
    it += addPoints6(it, 0.2733362800522836E-3, 0.1135081039843524E+0, 0.3331954884662588E-1);
    it += addPoints6(it, 0.3235485368463559E-3, 0.1612866626099378E+0, 0.7247167465436538E-1);
    it += addPoints6(it, 0.3624908726013453E-3, 0.2100786550168205E+0, 0.1151539110849745E+0);
    it += addPoints6(it, 0.3925540070712828E-3, 0.2592282009459942E+0, 0.1599491097143677E+0);
    it += addPoints6(it, 0.4156129781116235E-3, 0.3081740561320203E+0, 0.2058699956028027E+0);
    it += addPoints6(it, 0.4330644984623263E-3, 0.3564289781578164E+0, 0.2521624953502911E+0);
    it += addPoints6(it, 0.4459677725921312E-3, 0.4035587288240703E+0, 0.2982090785797674E+0);
    it += addPoints6(it, 0.4551593004456795E-3, 0.4491671196373903E+0, 0.3434762087235733E+0);
    it += addPoints6(it, 0.4613341462749918E-3, 0.4928854782917489E+0, 0.3874831357203437E+0);
    it += addPoints6(it, 0.4651019618269806E-3, 0.5343646791958988E+0, 0.4297814821746926E+0);
    it += addPoints6(it, 0.4670249536100625E-3, 0.5732683216530990E+0, 0.4699402260943537E+0);
    it += addPoints6(it, 0.3549555576441708E-3, 0.2214131583218986E+0, 0.3873602040643895E-1);
    it += addPoints6(it, 0.3856108245249010E-3, 0.2741796504750071E+0, 0.8089496256902013E-1);
    it += addPoints6(it, 0.4098622845756882E-3, 0.3259797439149485E+0, 0.1251732177620872E+0);
    it += addPoints6(it, 0.4286328604268950E-3, 0.3765441148826891E+0, 0.1706260286403185E+0);
    it += addPoints6(it, 0.4427802198993945E-3, 0.4255773574530558E+0, 0.2165115147300408E+0);
    it += addPoints6(it, 0.4530473511488561E-3, 0.4727795117058430E+0, 0.2622089812225259E+0);
    it += addPoints6(it, 0.4600805475703138E-3, 0.5178546895819012E+0, 0.3071721431296201E+0);
    it += addPoints6(it, 0.4644599059958017E-3, 0.5605141192097460E+0, 0.3508998998801138E+0);
    it += addPoints6(it, 0.4667274455712508E-3, 0.6004763319352512E+0, 0.3929160876166931E+0);
    it += addPoints6(it, 0.4069360518020356E-3, 0.3352842634946949E+0, 0.4202563457288019E-1);
    it += addPoints6(it, 0.4260442819919195E-3, 0.3891971629814670E+0, 0.8614309758870850E-1);
    it += addPoints6(it, 0.4408678508029063E-3, 0.4409875565542281E+0, 0.1314500879380001E+0);
    it += addPoints6(it, 0.4518748115548597E-3, 0.4904893058592484E+0, 0.1772189657383859E+0);
    it += addPoints6(it, 0.4595564875375116E-3, 0.5375056138769549E+0, 0.2228277110050294E+0);
    it += addPoints6(it, 0.4643988774315846E-3, 0.5818255708669969E+0, 0.2677179935014386E+0);
    it += addPoints6(it, 0.4668827491646946E-3, 0.6232334858144959E+0, 0.3113675035544165E+0);
    it += addPoints6(it, 0.4400541823741973E-3, 0.4489485354492058E+0, 0.4409162378368174E-1);
    it += addPoints6(it, 0.4514512890193797E-3, 0.5015136875933150E+0, 0.8939009917748489E-1);
    it += addPoints6(it, 0.4596198627347549E-3, 0.5511300550512623E+0, 0.1351806029383365E+0);
    it += addPoints6(it, 0.4648659016801781E-3, 0.5976720409858000E+0, 0.1808370355053196E+0);
    it += addPoints6(it, 0.4675502017157673E-3, 0.6409956378989354E+0, 0.2257852192301602E+0);
    it += addPoints6(it, 0.4598494476455523E-3, 0.5581222330827514E+0, 0.4532173421637160E-1);
    it += addPoints6(it, 0.4654916955152048E-3, 0.6074705984161695E+0, 0.9117488031840314E-1);
    it += addPoints6(it, 0.4684709779505137E-3, 0.6532272537379033E+0, 0.1369294213140155E+0);
    it += addPoints6(it, 0.4691445539106986E-3, 0.6594761494500487E+0, 0.4589901487275583E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk2702ptGrid() {
    static MassPoint grid[2702];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.2998675149888161E-4);
    it += addPoints3(it, 0.4077860529495355E-3);
    it += addPoints4(it, 0.1185349192520667E-3, 0.2065562538818703E-1);
    it += addPoints4(it, 0.1913408643425751E-3, 0.5250918173022379E-1);
    it += addPoints4(it, 0.2452886577209897E-3, 0.8993480082038376E-1);
    it += addPoints4(it, 0.2862408183288702E-3, 0.1306023924436019E+0);
    it += addPoints4(it, 0.3178032258257357E-3, 0.1732060388531418E+0);
    it += addPoints4(it, 0.3422945667633690E-3, 0.2168727084820249E+0);
    it += addPoints4(it, 0.3612790520235922E-3, 0.2609528309173586E+0);
    it += addPoints4(it, 0.3758638229818521E-3, 0.3049252927938952E+0);
    it += addPoints4(it, 0.3868711798859953E-3, 0.3483484138084404E+0);
    it += addPoints4(it, 0.3949429933189938E-3, 0.3908321549106406E+0);
    it += addPoints4(it, 0.4006068107541156E-3, 0.4320210071894814E+0);
    it += addPoints4(it, 0.4043192149672723E-3, 0.4715824795890053E+0);
    it += addPoints4(it, 0.4064947495808078E-3, 0.5091984794078453E+0);
    it += addPoints4(it, 0.4075245619813152E-3, 0.5445580145650803E+0);
    it += addPoints4(it, 0.4076423540893566E-3, 0.6072575796841768E+0);
    it += addPoints4(it, 0.4074280862251555E-3, 0.6339484505755803E+0);
    it += addPoints4(it, 0.4074163756012244E-3, 0.6570718257486958E+0);
    it += addPoints4(it, 0.4077647795071246E-3, 0.6762557330090709E+0);
    it += addPoints4(it, 0.4084517552782530E-3, 0.6911161696923790E+0);
    it += addPoints4(it, 0.4092468459224052E-3, 0.7012841911659961E+0);
    it += addPoints4(it, 0.4097872687240906E-3, 0.7064559272410020E+0);
    it += addPoints5(it, 0.1738986811745028E-3, 0.6123554989894765E-1);
    it += addPoints5(it, 0.2659616045280191E-3, 0.1533070348312393E+0);
    it += addPoints5(it, 0.3240596008171533E-3, 0.2563902605244206E+0);
    it += addPoints5(it, 0.3621195964432943E-3, 0.3629346991663361E+0);
    it += addPoints5(it, 0.3868838330760539E-3, 0.4683949968987538E+0);
    it += addPoints5(it, 0.4018911532693111E-3, 0.5694479240657952E+0);
    it += addPoints5(it, 0.4089929432983252E-3, 0.6634465430993955E+0);
    it += addPoints6(it, 0.2279907527706409E-3, 0.1033958573552305E+0, 0.3034544009063584E-1);
    it += addPoints6(it, 0.2715205490578897E-3, 0.1473521412414395E+0, 0.6618803044247135E-1);
    it += addPoints6(it, 0.3057917896703976E-3, 0.1924552158705967E+0, 0.1054431128987715E+0);
    it += addPoints6(it, 0.3326913052452555E-3, 0.2381094362890328E+0, 0.1468263551238858E+0);
    it += addPoints6(it, 0.3537334711890037E-3, 0.2838121707936760E+0, 0.1894486108187886E+0);
    it += addPoints6(it, 0.3700567500783129E-3, 0.3291323133373415E+0, 0.2326374238761579E+0);
    it += addPoints6(it, 0.3825245372589122E-3, 0.3736896978741460E+0, 0.2758485808485768E+0);
    it += addPoints6(it, 0.3918125171518296E-3, 0.4171406040760013E+0, 0.3186179331996921E+0);
    it += addPoints6(it, 0.3984720419937579E-3, 0.4591677985256915E+0, 0.3605329796303794E+0);
    it += addPoints6(it, 0.4029746003338211E-3, 0.4994733831718418E+0, 0.4012147253586509E+0);
    it += addPoints6(it, 0.4057428632156627E-3, 0.5377731830445096E+0, 0.4403050025570692E+0);
    it += addPoints6(it, 0.4071719274114857E-3, 0.5737917830001331E+0, 0.4774565904277483E+0);
    it += addPoints6(it, 0.2990236950664119E-3, 0.2027323586271389E+0, 0.3544122504976147E-1);
    it += addPoints6(it, 0.3262951734212878E-3, 0.2516942375187273E+0, 0.7418304388646328E-1);
    it += addPoints6(it, 0.3482634608242413E-3, 0.3000227995257181E+0, 0.1150502745727186E+0);
    it += addPoints6(it, 0.3656596681700892E-3, 0.3474806691046342E+0, 0.1571963371209364E+0);
    it += addPoints6(it, 0.3791740467794218E-3, 0.3938103180359209E+0, 0.1999631877247100E+0);
    it += addPoints6(it, 0.3894034450156905E-3, 0.4387519590455703E+0, 0.2428073457846535E+0);
    it += addPoints6(it, 0.3968600245508371E-3, 0.4820503960077787E+0, 0.2852575132906155E+0);
    it += addPoints6(it, 0.4019931351420050E-3, 0.5234573778475101E+0, 0.3268884208674639E+0);
    it += addPoints6(it, 0.4052108801278599E-3, 0.5627318647235282E+0, 0.3673033321675939E+0);
    it += addPoints6(it, 0.4068978613940934E-3, 0.5996390607156954E+0, 0.4061211551830290E+0);
    it += addPoints6(it, 0.3454275351319704E-3, 0.3084780753791947E+0, 0.3860125523100059E-1);
    it += addPoints6(it, 0.3629963537007920E-3, 0.3589988275920223E+0, 0.7928938987104867E-1);
    it += addPoints6(it, 0.3770187233889873E-3, 0.4078628415881973E+0, 0.1212614643030087E+0);
    it += addPoints6(it, 0.3878608613694378E-3, 0.4549287258889735E+0, 0.1638770827382693E+0);
    it += addPoints6(it, 0.3959065270221274E-3, 0.5000278512957279E+0, 0.2065965798260176E+0);
    it += addPoints6(it, 0.4015286975463570E-3, 0.5429785044928199E+0, 0.2489436378852235E+0);
    it += addPoints6(it, 0.4050866785614717E-3, 0.5835939850491711E+0, 0.2904811368946891E+0);
    it += addPoints6(it, 0.4069320185051913E-3, 0.6216870353444856E+0, 0.3307941957666609E+0);
    it += addPoints6(it, 0.3760120964062763E-3, 0.4151104662709091E+0, 0.4064829146052554E-1);
    it += addPoints6(it, 0.3870969564418064E-3, 0.4649804275009218E+0, 0.8258424547294755E-1);
    it += addPoints6(it, 0.3955287790534055E-3, 0.5124695757009662E+0, 0.1251841962027289E+0);
    it += addPoints6(it, 0.4015361911302668E-3, 0.5574711100606224E+0, 0.1679107505976331E+0);
    it += addPoints6(it, 0.4053836986719548E-3, 0.5998597333287227E+0, 0.2102805057358715E+0);
    it += addPoints6(it, 0.4073578673299117E-3, 0.6395007148516600E+0, 0.2518418087774107E+0);
    it += addPoints6(it, 0.3954628379231406E-3, 0.5188456224746252E+0, 0.4194321676077518E-1);
    it += addPoints6(it, 0.4017645508847530E-3, 0.5664190707942778E+0, 0.8457661551921499E-1);
    it += addPoints6(it, 0.4059030348651293E-3, 0.6110464353283153E+0, 0.1273652932519396E+0);
    it += addPoints6(it, 0.4080565809484880E-3, 0.6526430302051563E+0, 0.1698173239076354E+0);
    it += addPoints6(it, 0.4063018753664651E-3, 0.6167551880377548E+0, 0.4266398851548864E-1);
    it += addPoints6(it, 0.4087191292799671E-3, 0.6607195418355383E+0, 0.8551925814238349E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk3074ptGrid() {
    static MassPoint grid[3074];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.2599095953754734E-4);
    it += addPoints2(it, 0.3603134089687541E-3);
    it += addPoints3(it, 0.3586067974412447E-3);
    it += addPoints4(it, 0.9831528474385880E-4, 0.1886108518723392E-1);
    it += addPoints4(it, 0.1605023107954450E-3, 0.4800217244625303E-1);
    it += addPoints4(it, 0.2072200131464099E-3, 0.8244922058397242E-1);
    it += addPoints4(it, 0.2431297618814187E-3, 0.1200408362484023E+0);
    it += addPoints4(it, 0.2711819064496707E-3, 0.1595773530809965E+0);
    it += addPoints4(it, 0.2932762038321116E-3, 0.2002635973434064E+0);
    it += addPoints4(it, 0.3107032514197368E-3, 0.2415127590139982E+0);
    it += addPoints4(it, 0.3243808058921213E-3, 0.2828584158458477E+0);
    it += addPoints4(it, 0.3349899091374030E-3, 0.3239091015338138E+0);
    it += addPoints4(it, 0.3430580688505218E-3, 0.3643225097962194E+0);
    it += addPoints4(it, 0.3490124109290343E-3, 0.4037897083691802E+0);
    it += addPoints4(it, 0.3532148948561955E-3, 0.4420247515194127E+0);
    it += addPoints4(it, 0.3559862669062833E-3, 0.4787572538464938E+0);
    it += addPoints4(it, 0.3576224317551411E-3, 0.5137265251275234E+0);
    it += addPoints4(it, 0.3584050533086076E-3, 0.5466764056654611E+0);
    it += addPoints4(it, 0.3584903581373224E-3, 0.6054859420813535E+0);
    it += addPoints4(it, 0.3582991879040586E-3, 0.6308106701764562E+0);
    it += addPoints4(it, 0.3582371187963125E-3, 0.6530369230179584E+0);
    it += addPoints4(it, 0.3584353631122350E-3, 0.6718609524611158E+0);
    it += addPoints4(it, 0.3589120166517785E-3, 0.6869676499894013E+0);
    it += addPoints4(it, 0.3595445704531601E-3, 0.6980467077240748E+0);
    it += addPoints4(it, 0.3600943557111074E-3, 0.7048241721250522E+0);
    it += addPoints5(it, 0.1456447096742039E-3, 0.5591105222058232E-1);
    it += addPoints5(it, 0.2252370188283782E-3, 0.1407384078513916E+0);
    it += addPoints5(it, 0.2766135443474897E-3, 0.2364035438976309E+0);
    it += addPoints5(it, 0.3110729491500851E-3, 0.3360602737818170E+0);
    it += addPoints5(it, 0.3342506712303391E-3, 0.4356292630054665E+0);
    it += addPoints5(it, 0.3491981834026860E-3, 0.5321569415256174E+0);
    it += addPoints5(it, 0.3576003604348932E-3, 0.6232956305040554E+0);
    it += addPoints6(it, 0.1921921305788564E-3, 0.9469870086838469E-1, 0.2778748387309470E-1);
    it += addPoints6(it, 0.2301458216495632E-3, 0.1353170300568141E+0, 0.6076569878628364E-1);
    it += addPoints6(it, 0.2604248549522893E-3, 0.1771679481726077E+0, 0.9703072762711040E-1);
    it += addPoints6(it, 0.2845275425870697E-3, 0.2197066664231751E+0, 0.1354112458524762E+0);
    it += addPoints6(it, 0.3036870897974840E-3, 0.2624783557374927E+0, 0.1750996479744100E+0);
    it += addPoints6(it, 0.3188414832298066E-3, 0.3050969521214442E+0, 0.2154896907449802E+0);
    it += addPoints6(it, 0.3307046414722089E-3, 0.3472252637196021E+0, 0.2560954625740152E+0);
    it += addPoints6(it, 0.3398330969031360E-3, 0.3885610219026360E+0, 0.2965070050624096E+0);
    it += addPoints6(it, 0.3466757899705373E-3, 0.4288273776062765E+0, 0.3363641488734497E+0);
    it += addPoints6(it, 0.3516095923230054E-3, 0.4677662471302948E+0, 0.3753400029836788E+0);
    it += addPoints6(it, 0.3549645184048486E-3, 0.5051333589553359E+0, 0.4131297522144286E+0);
    it += addPoints6(it, 0.3570415969441392E-3, 0.5406942145810492E+0, 0.4494423776081795E+0);
    it += addPoints6(it, 0.3581251798496118E-3, 0.5742204122576457E+0, 0.4839938958841502E+0);
    it += addPoints6(it, 0.2543491329913348E-3, 0.1865407027225188E+0, 0.3259144851070796E-1);
    it += addPoints6(it, 0.2786711051330776E-3, 0.2321186453689432E+0, 0.6835679505297343E-1);
    it += addPoints6(it, 0.2985552361083679E-3, 0.2773159142523882E+0, 0.1062284864451989E+0);
    it += addPoints6(it, 0.3145867929154039E-3, 0.3219200192237254E+0, 0.1454404409323047E+0);
    it += addPoints6(it, 0.3273290662067609E-3, 0.3657032593944029E+0, 0.1854018282582510E+0);
    it += addPoints6(it, 0.3372705511943501E-3, 0.4084376778363622E+0, 0.2256297412014750E+0);
    it += addPoints6(it, 0.3448274437851510E-3, 0.4499004945751427E+0, 0.2657104425000896E+0);
    it += addPoints6(it, 0.3503592783048583E-3, 0.4898758141326335E+0, 0.3052755487631557E+0);
    it += addPoints6(it, 0.3541854792663162E-3, 0.5281547442266309E+0, 0.3439863920645423E+0);
    it += addPoints6(it, 0.3565995517909428E-3, 0.5645346989813992E+0, 0.3815229456121914E+0);
    it += addPoints6(it, 0.3578802078302898E-3, 0.5988181252159848E+0, 0.4175752420966734E+0);
    it += addPoints6(it, 0.2958644592860982E-3, 0.2850425424471603E+0, 0.3562149509862536E-1);
    it += addPoints6(it, 0.3119548129116835E-3, 0.3324619433027876E+0, 0.7330318886871096E-1);
    it += addPoints6(it, 0.3250745225005984E-3, 0.3785848333076282E+0, 0.1123226296008472E+0);
    it += addPoints6(it, 0.3355153415935208E-3, 0.4232891028562115E+0, 0.1521084193337708E+0);
    it += addPoints6(it, 0.3435847568549328E-3, 0.4664287050829722E+0, 0.1921844459223610E+0);
    it += addPoints6(it, 0.3495786831622488E-3, 0.5078458493735726E+0, 0.2321360989678303E+0);
    it += addPoints6(it, 0.3537767805534621E-3, 0.5473779816204180E+0, 0.2715886486360520E+0);
    it += addPoints6(it, 0.3564459815421428E-3, 0.5848617133811376E+0, 0.3101924707571355E+0);
    it += addPoints6(it, 0.3578464061225468E-3, 0.6201348281584888E+0, 0.3476121052890973E+0);
    it += addPoints6(it, 0.3239748762836212E-3, 0.3852191185387871E+0, 0.3763224880035108E-1);
    it += addPoints6(it, 0.3345491784174287E-3, 0.4325025061073423E+0, 0.7659581935637135E-1);
    it += addPoints6(it, 0.3429126177301782E-3, 0.4778486229734490E+0, 0.1163381306083900E+0);
    it += addPoints6(it, 0.3492420343097421E-3, 0.5211663693009000E+0, 0.1563890598752899E+0);
    it += addPoints6(it, 0.3537399050235257E-3, 0.5623469504853703E+0, 0.1963320810149200E+0);
    it += addPoints6(it, 0.3566209152659172E-3, 0.6012718188659246E+0, 0.2357847407258738E+0);
    it += addPoints6(it, 0.3581084321919782E-3, 0.6378179206390117E+0, 0.2743846121244060E+0);
    it += addPoints6(it, 0.3426522117591512E-3, 0.4836936460214534E+0, 0.3895902610739024E-1);
    it += addPoints6(it, 0.3491848770121379E-3, 0.5293792562683797E+0, 0.7871246819312640E-1);
    it += addPoints6(it, 0.3539318235231476E-3, 0.5726281253100033E+0, 0.1187963808202981E+0);
    it += addPoints6(it, 0.3570231438458694E-3, 0.6133658776169068E+0, 0.1587914708061787E+0);
    it += addPoints6(it, 0.3586207335051714E-3, 0.6515085491865307E+0, 0.1983058575227646E+0);
    it += addPoints6(it, 0.3541196205164025E-3, 0.5778692716064976E+0, 0.3977209689791542E-1);
    it += addPoints6(it, 0.3574296911573953E-3, 0.6207904288086192E+0, 0.7990157592981152E-1);
    it += addPoints6(it, 0.3591993279818963E-3, 0.6608688171046802E+0, 0.1199671308754309E+0);
    it += addPoints6(it, 0.3595855034661997E-3, 0.6656263089489130E+0, 0.4015955957805969E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk3470ptGrid() {
    static MassPoint grid[3470];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.2040382730826330E-4);
    it += addPoints3(it, 0.3178149703889544E-3);
    it += addPoints4(it, 0.8288115128076110E-4, 0.1721420832906233E-1);
    it += addPoints4(it, 0.1360883192522954E-3, 0.4408875374981770E-1);
    it += addPoints4(it, 0.1766854454542662E-3, 0.7594680813878681E-1);
    it += addPoints4(it, 0.2083153161230153E-3, 0.1108335359204799E+0);
    it += addPoints4(it, 0.2333279544657158E-3, 0.1476517054388567E+0);
    it += addPoints4(it, 0.2532809539930247E-3, 0.1856731870860615E+0);
    it += addPoints4(it, 0.2692472184211158E-3, 0.2243634099428821E+0);
    it += addPoints4(it, 0.2819949946811885E-3, 0.2633006881662727E+0);
    it += addPoints4(it, 0.2920953593973030E-3, 0.3021340904916283E+0);
    it += addPoints4(it, 0.2999889782948352E-3, 0.3405594048030089E+0);
    it += addPoints4(it, 0.3060292120496902E-3, 0.3783044434007372E+0);
    it += addPoints4(it, 0.3105109167522192E-3, 0.4151194767407910E+0);
    it += addPoints4(it, 0.3136902387550312E-3, 0.4507705766443257E+0);
    it += addPoints4(it, 0.3157984652454632E-3, 0.4850346056573187E+0);
    it += addPoints4(it, 0.3170516518425422E-3, 0.5176950817792470E+0);
    it += addPoints4(it, 0.3176568425633755E-3, 0.5485384240820989E+0);
    it += addPoints4(it, 0.3177198411207062E-3, 0.6039117238943308E+0);
    it += addPoints4(it, 0.3175519492394733E-3, 0.6279956655573113E+0);
    it += addPoints4(it, 0.3174654952634756E-3, 0.6493636169568952E+0);
    it += addPoints4(it, 0.3175676415467654E-3, 0.6677644117704504E+0);
    it += addPoints4(it, 0.3178923417835410E-3, 0.6829368572115624E+0);
    it += addPoints4(it, 0.3183788287531909E-3, 0.6946195818184121E+0);
    it += addPoints4(it, 0.3188755151918807E-3, 0.7025711542057026E+0);
    it += addPoints4(it, 0.3191916889313849E-3, 0.7066004767140119E+0);
    it += addPoints5(it, 0.1231779611744508E-3, 0.5132537689946062E-1);
    it += addPoints5(it, 0.1924661373839880E-3, 0.1297994661331225E+0);
    it += addPoints5(it, 0.2380881867403424E-3, 0.2188852049401307E+0);
    it += addPoints5(it, 0.2693100663037885E-3, 0.3123174824903457E+0);
    it += addPoints5(it, 0.2908673382834366E-3, 0.4064037620738195E+0);
    it += addPoints5(it, 0.3053914619381535E-3, 0.4984958396944782E+0);
    it += addPoints5(it, 0.3143916684147777E-3, 0.5864975046021365E+0);
    it += addPoints5(it, 0.3187042244055363E-3, 0.6686711634580175E+0);
    it += addPoints6(it, 0.1635219535869790E-3, 0.8715738780835950E-1, 0.2557175233367578E-1);
    it += addPoints6(it, 0.1968109917696070E-3, 0.1248383123134007E+0, 0.5604823383376681E-1);
    it += addPoints6(it, 0.2236754342249974E-3, 0.1638062693383378E+0, 0.8968568601900765E-1);
    it += addPoints6(it, 0.2453186687017181E-3, 0.2035586203373176E+0, 0.1254086651976279E+0);
    it += addPoints6(it, 0.2627551791580541E-3, 0.2436798975293774E+0, 0.1624780150162012E+0);
    it += addPoints6(it, 0.2767654860152220E-3, 0.2838207507773806E+0, 0.2003422342683208E+0);
    it += addPoints6(it, 0.2879467027765895E-3, 0.3236787502217692E+0, 0.2385628026255263E+0);
    it += addPoints6(it, 0.2967639918918702E-3, 0.3629849554840691E+0, 0.2767731148783578E+0);
    it += addPoints6(it, 0.3035900684660351E-3, 0.4014948081992087E+0, 0.3146542308245309E+0);
    it += addPoints6(it, 0.3087338237298308E-3, 0.4389818379260225E+0, 0.3519196415895088E+0);
    it += addPoints6(it, 0.3124608838860167E-3, 0.4752331143674377E+0, 0.3883050984023654E+0);
    it += addPoints6(it, 0.3150084294226743E-3, 0.5100457318374018E+0, 0.4235613423908649E+0);
    it += addPoints6(it, 0.3165958398598402E-3, 0.5432238388954868E+0, 0.4574484717196220E+0);
    it += addPoints6(it, 0.3174320440957372E-3, 0.5745758685072442E+0, 0.4897311639255524E+0);
    it += addPoints6(it, 0.2182188909812599E-3, 0.1723981437592809E+0, 0.3010630597881105E-1);
    it += addPoints6(it, 0.2399727933921445E-3, 0.2149553257844597E+0, 0.6326031554204694E-1);
    it += addPoints6(it, 0.2579796133514652E-3, 0.2573256081247422E+0, 0.9848566980258631E-1);
    it += addPoints6(it, 0.2727114052623535E-3, 0.2993163751238106E+0, 0.1350835952384266E+0);
    it += addPoints6(it, 0.2846327656281355E-3, 0.3407238005148000E+0, 0.1725184055442181E+0);
    it += addPoints6(it, 0.2941491102051334E-3, 0.3813454978483264E+0, 0.2103559279730725E+0);
    it += addPoints6(it, 0.3016049492136107E-3, 0.4209848104423343E+0, 0.2482278774554860E+0);
    it += addPoints6(it, 0.3072949726175648E-3, 0.4594519699996300E+0, 0.2858099509982883E+0);
    it += addPoints6(it, 0.3114768142886460E-3, 0.4965640166185930E+0, 0.3228075659915428E+0);
    it += addPoints6(it, 0.3143823673666223E-3, 0.5321441655571562E+0, 0.3589459907204151E+0);
    it += addPoints6(it, 0.3162269764661535E-3, 0.5660208438582166E+0, 0.3939630088864310E+0);
    it += addPoints6(it, 0.3172164663759821E-3, 0.5980264315964364E+0, 0.4276029922949089E+0);
    it += addPoints6(it, 0.2554575398967435E-3, 0.2644215852350733E+0, 0.3300939429072552E-1);
    it += addPoints6(it, 0.2701704069135677E-3, 0.3090113743443063E+0, 0.6803887650078501E-1);
    it += addPoints6(it, 0.2823693413468940E-3, 0.3525871079197808E+0, 0.1044326136206709E+0);
    it += addPoints6(it, 0.2922898463214289E-3, 0.3950418005354029E+0, 0.1416751597517679E+0);
    it += addPoints6(it, 0.3001829062162428E-3, 0.4362475663430163E+0, 0.1793408610504821E+0);
    it += addPoints6(it, 0.3062890864542953E-3, 0.4760661812145854E+0, 0.2170630750175722E+0);
    it += addPoints6(it, 0.3108328279264746E-3, 0.5143551042512103E+0, 0.2545145157815807E+0);
    it += addPoints6(it, 0.3140243146201245E-3, 0.5509709026935597E+0, 0.2913940101706601E+0);
    it += addPoints6(it, 0.3160638030977130E-3, 0.5857711030329428E+0, 0.3274169910910705E+0);
    it += addPoints6(it, 0.3171462882206275E-3, 0.6186149917404392E+0, 0.3623081329317265E+0);
    it += addPoints6(it, 0.2812388416031796E-3, 0.3586894569557064E+0, 0.3497354386450040E-1);
    it += addPoints6(it, 0.2912137500288045E-3, 0.4035266610019441E+0, 0.7129736739757095E-1);
    it += addPoints6(it, 0.2993241256502206E-3, 0.4467775312332510E+0, 0.1084758620193165E+0);
    it += addPoints6(it, 0.3057101738983822E-3, 0.4883638346608543E+0, 0.1460915689241772E+0);
    it += addPoints6(it, 0.3105319326251432E-3, 0.5281908348434601E+0, 0.1837790832369980E+0);
    it += addPoints6(it, 0.3139565514428167E-3, 0.5661542687149311E+0, 0.2212075390874021E+0);
    it += addPoints6(it, 0.3161543006806366E-3, 0.6021450102031452E+0, 0.2580682841160985E+0);
    it += addPoints6(it, 0.3172985960613294E-3, 0.6360520783610050E+0, 0.2940656362094121E+0);
    it += addPoints6(it, 0.2989400336901431E-3, 0.4521611065087196E+0, 0.3631055365867002E-1);
    it += addPoints6(it, 0.3054555883947677E-3, 0.4959365651560963E+0, 0.7348318468484350E-1);
    it += addPoints6(it, 0.3104764960807702E-3, 0.5376815804038283E+0, 0.1111087643812648E+0);
    it += addPoints6(it, 0.3141015825977616E-3, 0.5773314480243768E+0, 0.1488226085145408E+0);
    it += addPoints6(it, 0.3164520621159896E-3, 0.6148113245575056E+0, 0.1862892274135151E+0);
    it += addPoints6(it, 0.3176652305912204E-3, 0.6500407462842380E+0, 0.2231909701714456E+0);
    it += addPoints6(it, 0.3105097161023939E-3, 0.5425151448707213E+0, 0.3718201306118944E-1);
    it += addPoints6(it, 0.3143014117890550E-3, 0.5841860556907931E+0, 0.7483616335067346E-1);
    it += addPoints6(it, 0.3168172866287200E-3, 0.6234632186851500E+0, 0.1125990834266120E+0);
    it += addPoints6(it, 0.3181401865570968E-3, 0.6602934551848843E+0, 0.1501303813157619E+0);
    it += addPoints6(it, 0.3170663659156037E-3, 0.6278573968375105E+0, 0.3767559930245720E-1);
    it += addPoints6(it, 0.3185447944625510E-3, 0.6665611711264577E+0, 0.7548443301360158E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk3890ptGrid() {
    static MassPoint grid[3890];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.1807395252196920E-4);
    it += addPoints2(it, 0.2848008782238827E-3);
    it += addPoints3(it, 0.2836065837530581E-3);
    it += addPoints4(it, 0.7013149266673816E-4, 0.1587876419858352E-1);
    it += addPoints4(it, 0.1162798021956766E-3, 0.4069193593751206E-1);
    it += addPoints4(it, 0.1518728583972105E-3, 0.7025888115257997E-1);
    it += addPoints4(it, 0.1798796108216934E-3, 0.1027495450028704E+0);
    it += addPoints4(it, 0.2022593385972785E-3, 0.1371457730893426E+0);
    it += addPoints4(it, 0.2203093105575464E-3, 0.1727758532671953E+0);
    it += addPoints4(it, 0.2349294234299855E-3, 0.2091492038929037E+0);
    it += addPoints4(it, 0.2467682058747003E-3, 0.2458813281751915E+0);
    it += addPoints4(it, 0.2563092683572224E-3, 0.2826545859450066E+0);
    it += addPoints4(it, 0.2639253896763318E-3, 0.3191957291799622E+0);
    it += addPoints4(it, 0.2699137479265108E-3, 0.3552621469299578E+0);
    it += addPoints4(it, 0.2745196420166739E-3, 0.3906329503406230E+0);
    it += addPoints4(it, 0.2779529197397593E-3, 0.4251028614093031E+0);
    it += addPoints4(it, 0.2803996086684265E-3, 0.4584777520111870E+0);
    it += addPoints4(it, 0.2820302356715842E-3, 0.4905711358710193E+0);
    it += addPoints4(it, 0.2830056747491068E-3, 0.5212011669847385E+0);
    it += addPoints4(it, 0.2834808950776839E-3, 0.5501878488737995E+0);
    it += addPoints4(it, 0.2835282339078929E-3, 0.6025037877479342E+0);
    it += addPoints4(it, 0.2833819267065800E-3, 0.6254572689549016E+0);
    it += addPoints4(it, 0.2832858336906784E-3, 0.6460107179528248E+0);
    it += addPoints4(it, 0.2833268235451244E-3, 0.6639541138154251E+0);
    it += addPoints4(it, 0.2835432677029253E-3, 0.6790688515667495E+0);
    it += addPoints4(it, 0.2839091722743049E-3, 0.6911338580371512E+0);
    it += addPoints4(it, 0.2843308178875841E-3, 0.6999385956126490E+0);
    it += addPoints4(it, 0.2846703550533846E-3, 0.7053037748656896E+0);
    it += addPoints5(it, 0.1051193406971900E-3, 0.4732224387180115E-1);
    it += addPoints5(it, 0.1657871838796974E-3, 0.1202100529326803E+0);
    it += addPoints5(it, 0.2064648113714232E-3, 0.2034304820664855E+0);
    it += addPoints5(it, 0.2347942745819741E-3, 0.2912285643573002E+0);
    it += addPoints5(it, 0.2547775326597726E-3, 0.3802361792726768E+0);
    it += addPoints5(it, 0.2686876684847025E-3, 0.4680598511056146E+0);
    it += addPoints5(it, 0.2778665755515867E-3, 0.5528151052155599E+0);
    it += addPoints5(it, 0.2830996616782929E-3, 0.6329386307803041E+0);
    it += addPoints6(it, 0.1403063340168372E-3, 0.8056516651369069E-1, 0.2363454684003124E-1);
    it += addPoints6(it, 0.1696504125939477E-3, 0.1156476077139389E+0, 0.5191291632545936E-1);
    it += addPoints6(it, 0.1935787242745390E-3, 0.1520473382760421E+0, 0.8322715736994519E-1);
    it += addPoints6(it, 0.2130614510521968E-3, 0.1892986699745931E+0, 0.1165855667993712E+0);
    it += addPoints6(it, 0.2289381265931048E-3, 0.2270194446777792E+0, 0.1513077167409504E+0);
    it += addPoints6(it, 0.2418630292816186E-3, 0.2648908185093273E+0, 0.1868882025807859E+0);
    it += addPoints6(it, 0.2523400495631193E-3, 0.3026389259574136E+0, 0.2229277629776224E+0);
    it += addPoints6(it, 0.2607623973449605E-3, 0.3400220296151384E+0, 0.2590951840746235E+0);
    it += addPoints6(it, 0.2674441032689209E-3, 0.3768217953335510E+0, 0.2951047291750847E+0);
    it += addPoints6(it, 0.2726432360343356E-3, 0.4128372900921884E+0, 0.3307019714169930E+0);
    it += addPoints6(it, 0.2765787685924545E-3, 0.4478807131815630E+0, 0.3656544101087634E+0);
    it += addPoints6(it, 0.2794428690642224E-3, 0.4817742034089257E+0, 0.3997448951939695E+0);
    it += addPoints6(it, 0.2814099002062895E-3, 0.5143472814653344E+0, 0.4327667110812024E+0);
    it += addPoints6(it, 0.2826429531578994E-3, 0.5454346213905650E+0, 0.4645196123532293E+0);
    it += addPoints6(it, 0.2832983542550884E-3, 0.5748739313170252E+0, 0.4948063555703345E+0);
    it += addPoints6(it, 0.1886695565284976E-3, 0.1599598738286342E+0, 0.2792357590048985E-1);
    it += addPoints6(it, 0.2081867882748234E-3, 0.1998097412500951E+0, 0.5877141038139065E-1);
    it += addPoints6(it, 0.2245148680600796E-3, 0.2396228952566202E+0, 0.9164573914691377E-1);
    it += addPoints6(it, 0.2380370491511872E-3, 0.2792228341097746E+0, 0.1259049641962687E+0);
    it += addPoints6(it, 0.2491398041852455E-3, 0.3184251107546741E+0, 0.1610594823400863E+0);
    it += addPoints6(it, 0.2581632405881230E-3, 0.3570481164426244E+0, 0.1967151653460898E+0);
    it += addPoints6(it, 0.2653965506227417E-3, 0.3949164710492144E+0, 0.2325404606175168E+0);
    it += addPoints6(it, 0.2710857216747087E-3, 0.4318617293970503E+0, 0.2682461141151439E+0);
    it += addPoints6(it, 0.2754434093903659E-3, 0.4677221009931678E+0, 0.3035720116011973E+0);
    it += addPoints6(it, 0.2786579932519380E-3, 0.5023417939270955E+0, 0.3382781859197439E+0);
    it += addPoints6(it, 0.2809011080679474E-3, 0.5355701836636128E+0, 0.3721383065625942E+0);
    it += addPoints6(it, 0.2823336184560987E-3, 0.5672608451328771E+0, 0.4049346360466055E+0);
    it += addPoints6(it, 0.2831101175806309E-3, 0.5972704202540162E+0, 0.4364538098633802E+0);
    it += addPoints6(it, 0.2221679970354546E-3, 0.2461687022333596E+0, 0.3070423166833368E-1);
    it += addPoints6(it, 0.2356185734270703E-3, 0.2881774566286831E+0, 0.6338034669281885E-1);
    it += addPoints6(it, 0.2469228344805590E-3, 0.3293963604116978E+0, 0.9742862487067941E-1);
    it += addPoints6(it, 0.2562726348642046E-3, 0.3697303822241377E+0, 0.1323799532282290E+0);
    it += addPoints6(it, 0.2638756726753028E-3, 0.4090663023135127E+0, 0.1678497018129336E+0);
    it += addPoints6(it, 0.2699311157390862E-3, 0.4472819355411712E+0, 0.2035095105326114E+0);
    it += addPoints6(it, 0.2746233268403837E-3, 0.4842513377231437E+0, 0.2390692566672091E+0);
    it += addPoints6(it, 0.2781225674454771E-3, 0.5198477629962928E+0, 0.2742649818076149E+0);
    it += addPoints6(it, 0.2805881254045684E-3, 0.5539453011883145E+0, 0.3088503806580094E+0);
    it += addPoints6(it, 0.2821719877004913E-3, 0.5864196762401251E+0, 0.3425904245906614E+0);
    it += addPoints6(it, 0.2830222502333124E-3, 0.6171484466668390E+0, 0.3752562294789468E+0);
    it += addPoints6(it, 0.2457995956744870E-3, 0.3350337830565727E+0, 0.3261589934634747E-1);
    it += addPoints6(it, 0.2551474407503706E-3, 0.3775773224758284E+0, 0.6658438928081572E-1);
    it += addPoints6(it, 0.2629065335195311E-3, 0.4188155229848973E+0, 0.1014565797157954E+0);
    it += addPoints6(it, 0.2691900449925075E-3, 0.4586805892009344E+0, 0.1368573320843822E+0);
    it += addPoints6(it, 0.2741275485754276E-3, 0.4970895714224235E+0, 0.1724614851951608E+0);
    it += addPoints6(it, 0.2778530970122595E-3, 0.5339505133960747E+0, 0.2079779381416412E+0);
    it += addPoints6(it, 0.2805010567646741E-3, 0.5691665792531440E+0, 0.2431385788322288E+0);
    it += addPoints6(it, 0.2822055834031040E-3, 0.6026387682680377E+0, 0.2776901883049853E+0);
    it += addPoints6(it, 0.2831016901243473E-3, 0.6342676150163307E+0, 0.3113881356386632E+0);
    it += addPoints6(it, 0.2624474901131803E-3, 0.4237951119537067E+0, 0.3394877848664351E-1);
    it += addPoints6(it, 0.2688034163039377E-3, 0.4656918683234929E+0, 0.6880219556291447E-1);
    it += addPoints6(it, 0.2738932751287636E-3, 0.5058857069185980E+0, 0.1041946859721635E+0);
    it += addPoints6(it, 0.2777944791242523E-3, 0.5443204666713996E+0, 0.1398039738736393E+0);
    it += addPoints6(it, 0.2806011661660987E-3, 0.5809298813759742E+0, 0.1753373381196155E+0);
    it += addPoints6(it, 0.2824181456597460E-3, 0.6156416039447128E+0, 0.2105215793514010E+0);
    it += addPoints6(it, 0.2833585216577828E-3, 0.6483801351066604E+0, 0.2450953312157051E+0);
    it += addPoints6(it, 0.2738165236962878E-3, 0.5103616577251688E+0, 0.3485560643800719E-1);
    it += addPoints6(it, 0.2778365208203180E-3, 0.5506738792580681E+0, 0.7026308631512033E-1);
    it += addPoints6(it, 0.2807852940418966E-3, 0.5889573040995292E+0, 0.1059035061296403E+0);
    it += addPoints6(it, 0.2827245949674705E-3, 0.6251641589516930E+0, 0.1414823925236026E+0);
    it += addPoints6(it, 0.2837342344829828E-3, 0.6592414921570178E+0, 0.1767207908214530E+0);
    it += addPoints6(it, 0.2809233907610981E-3, 0.5930314017533384E+0, 0.3542189339561672E-1);
    it += addPoints6(it, 0.2829930809742694E-3, 0.6309812253390175E+0, 0.7109574040369549E-1);
    it += addPoints6(it, 0.2841097874111479E-3, 0.6666296011353230E+0, 0.1067259792282730E+0);
    it += addPoints6(it, 0.2843455206008783E-3, 0.6703715271049922E+0, 0.3569455268820809E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk4334ptGrid() {
    static MassPoint grid[4334];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.1449063022537883E-4);
    it += addPoints3(it, 0.2546377329828424E-3);
    it += addPoints4(it, 0.6018432961087496E-4, 0.1462896151831013E-1);
    it += addPoints4(it, 0.1002286583263673E-3, 0.3769840812493139E-1);
    it += addPoints4(it, 0.1315222931028093E-3, 0.6524701904096891E-1);
    it += addPoints4(it, 0.1564213746876724E-3, 0.9560543416134648E-1);
    it += addPoints4(it, 0.1765118841507736E-3, 0.1278335898929198E+0);
    it += addPoints4(it, 0.1928737099311080E-3, 0.1613096104466031E+0);
    it += addPoints4(it, 0.2062658534263270E-3, 0.1955806225745371E+0);
    it += addPoints4(it, 0.2172395445953787E-3, 0.2302935218498028E+0);
    it += addPoints4(it, 0.2262076188876047E-3, 0.2651584344113027E+0);
    it += addPoints4(it, 0.2334885699462397E-3, 0.2999276825183209E+0);
    it += addPoints4(it, 0.2393355273179203E-3, 0.3343828669718798E+0);
    it += addPoints4(it, 0.2439559200468863E-3, 0.3683265013750518E+0);
    it += addPoints4(it, 0.2475251866060002E-3, 0.4015763206518108E+0);
    it += addPoints4(it, 0.2501965558158773E-3, 0.4339612026399770E+0);
    it += addPoints4(it, 0.2521081407925925E-3, 0.4653180651114582E+0);
    it += addPoints4(it, 0.2533881002388081E-3, 0.4954893331080803E+0);
    it += addPoints4(it, 0.2541582900848261E-3, 0.5243207068924930E+0);
    it += addPoints4(it, 0.2545365737525860E-3, 0.5516590479041704E+0);
    it += addPoints4(it, 0.2545726993066799E-3, 0.6012371927804176E+0);
    it += addPoints4(it, 0.2544456197465555E-3, 0.6231574466449819E+0);
    it += addPoints4(it, 0.2543481596881064E-3, 0.6429416514181271E+0);
    it += addPoints4(it, 0.2543506451429194E-3, 0.6604124272943595E+0);
    it += addPoints4(it, 0.2544905675493763E-3, 0.6753851470408250E+0);
    it += addPoints4(it, 0.2547611407344429E-3, 0.6876717970626160E+0);
    it += addPoints4(it, 0.2551060375448869E-3, 0.6970895061319234E+0);
    it += addPoints4(it, 0.2554291933816039E-3, 0.7034746912553310E+0);
    it += addPoints4(it, 0.2556255710686343E-3, 0.7067017217542295E+0);
    it += addPoints5(it, 0.9041339695118195E-4, 0.4382223501131123E-1);
    it += addPoints5(it, 0.1438426330079022E-3, 0.1117474077400006E+0);
    it += addPoints5(it, 0.1802523089820518E-3, 0.1897153252911440E+0);
    it += addPoints5(it, 0.2060052290565496E-3, 0.2724023009910331E+0);
    it += addPoints5(it, 0.2245002248967466E-3, 0.3567163308709902E+0);
    it += addPoints5(it, 0.2377059847731150E-3, 0.4404784483028087E+0);
    it += addPoints5(it, 0.2468118955882525E-3, 0.5219833154161411E+0);
    it += addPoints5(it, 0.2525410872966528E-3, 0.5998179868977553E+0);
    it += addPoints5(it, 0.2553101409933397E-3, 0.6727803154548222E+0);
    it += addPoints6(it, 0.1212879733668632E-3, 0.7476563943166086E-1, 0.2193168509461185E-1);
    it += addPoints6(it, 0.1472872881270931E-3, 0.1075341482001416E+0, 0.4826419281533887E-1);
    it += addPoints6(it, 0.1686846601010828E-3, 0.1416344885203259E+0, 0.7751191883575742E-1);
    it += addPoints6(it, 0.1862698414660208E-3, 0.1766325315388586E+0, 0.1087558139247680E+0);
    it += addPoints6(it, 0.2007430956991861E-3, 0.2121744174481514E+0, 0.1413661374253096E+0);
    it += addPoints6(it, 0.2126568125394796E-3, 0.2479669443408145E+0, 0.1748768214258880E+0);
    it += addPoints6(it, 0.2224394603372113E-3, 0.2837600452294113E+0, 0.2089216406612073E+0);
    it += addPoints6(it, 0.2304264522673135E-3, 0.3193344933193984E+0, 0.2431987685545972E+0);
    it += addPoints6(it, 0.2368854288424087E-3, 0.3544935442438745E+0, 0.2774497054377770E+0);
    it += addPoints6(it, 0.2420352089461772E-3, 0.3890571932288154E+0, 0.3114460356156915E+0);
    it += addPoints6(it, 0.2460597113081295E-3, 0.4228581214259090E+0, 0.3449806851913012E+0);
    it += addPoints6(it, 0.2491181912257687E-3, 0.4557387211304052E+0, 0.3778618641248256E+0);
    it += addPoints6(it, 0.2513528194205857E-3, 0.4875487950541643E+0, 0.4099086391698978E+0);
    it += addPoints6(it, 0.2528943096693220E-3, 0.5181436529962997E+0, 0.4409474925853973E+0);
    it += addPoints6(it, 0.2538660368488136E-3, 0.5473824095600661E+0, 0.4708094517711291E+0);
    it += addPoints6(it, 0.2543868648299022E-3, 0.5751263398976174E+0, 0.4993275140354637E+0);
    it += addPoints6(it, 0.1642595537825183E-3, 0.1489515746840028E+0, 0.2599381993267017E-1);
    it += addPoints6(it, 0.1818246659849308E-3, 0.1863656444351767E+0, 0.5479286532462190E-1);
    it += addPoints6(it, 0.1966565649492420E-3, 0.2238602880356348E+0, 0.8556763251425254E-1);
    it += addPoints6(it, 0.2090677905657991E-3, 0.2612723375728160E+0, 0.1177257802267011E+0);
    it += addPoints6(it, 0.2193820409510504E-3, 0.2984332990206190E+0, 0.1508168456192700E+0);
    it += addPoints6(it, 0.2278870827661928E-3, 0.3351786584663333E+0, 0.1844801892177727E+0);
    it += addPoints6(it, 0.2348283192282090E-3, 0.3713505522209120E+0, 0.2184145236087598E+0);
    it += addPoints6(it, 0.2404139755581477E-3, 0.4067981098954663E+0, 0.2523590641486229E+0);
    it += addPoints6(it, 0.2448227407760734E-3, 0.4413769993687534E+0, 0.2860812976901373E+0);
    it += addPoints6(it, 0.2482110455592573E-3, 0.4749487182516394E+0, 0.3193686757808996E+0);
    it += addPoints6(it, 0.2507192397774103E-3, 0.5073798105075426E+0, 0.3520226949547602E+0);
    it += addPoints6(it, 0.2524765968534880E-3, 0.5385410448878654E+0, 0.3838544395667890E+0);
    it += addPoints6(it, 0.2536052388539425E-3, 0.5683065353670530E+0, 0.4146810037640963E+0);
    it += addPoints6(it, 0.2542230588033068E-3, 0.5965527620663510E+0, 0.4443224094681121E+0);
    it += addPoints6(it, 0.1944817013047896E-3, 0.2299227700856157E+0, 0.2865757664057584E-1);
    it += addPoints6(it, 0.2067862362746635E-3, 0.2695752998553267E+0, 0.5923421684485993E-1);
    it += addPoints6(it, 0.2172440734649114E-3, 0.3086178716611389E+0, 0.9117817776057715E-1);
    it += addPoints6(it, 0.2260125991723423E-3, 0.3469649871659077E+0, 0.1240593814082605E+0);
    it += addPoints6(it, 0.2332655008689523E-3, 0.3845153566319655E+0, 0.1575272058259175E+0);
    it += addPoints6(it, 0.2391699681532458E-3, 0.4211600033403215E+0, 0.1912845163525413E+0);
    it += addPoints6(it, 0.2438801528273928E-3, 0.4567867834329882E+0, 0.2250710177858171E+0);
    it += addPoints6(it, 0.2475370504260665E-3, 0.4912829319232061E+0, 0.2586521303440910E+0);
    it += addPoints6(it, 0.2502707235640574E-3, 0.5245364793303812E+0, 0.2918112242865407E+0);
    it += addPoints6(it, 0.2522031701054241E-3, 0.5564369788915756E+0, 0.3243439239067890E+0);
    it += addPoints6(it, 0.2534511269978784E-3, 0.5868757697775287E+0, 0.3560536787835351E+0);
    it += addPoints6(it, 0.2541284914955151E-3, 0.6157458853519617E+0, 0.3867480821242581E+0);
    it += addPoints6(it, 0.2161509250688394E-3, 0.3138461110672113E+0, 0.3051374637507278E-1);
    it += addPoints6(it, 0.2248778513437852E-3, 0.3542495872050569E+0, 0.6237111233730755E-1);
    it += addPoints6(it, 0.2322388803404617E-3, 0.3935751553120181E+0, 0.9516223952401907E-1);
    it += addPoints6(it, 0.2383265471001355E-3, 0.4317634668111147E+0, 0.1285467341508517E+0);
    it += addPoints6(it, 0.2432476675019525E-3, 0.4687413842250821E+0, 0.1622318931656033E+0);
    it += addPoints6(it, 0.2471122223750674E-3, 0.5044274237060283E+0, 0.1959581153836453E+0);
    it += addPoints6(it, 0.2500291752486870E-3, 0.5387354077925727E+0, 0.2294888081183837E+0);
    it += addPoints6(it, 0.2521055942764682E-3, 0.5715768898356105E+0, 0.2626031152713945E+0);
    it += addPoints6(it, 0.2534472785575503E-3, 0.6028627200136111E+0, 0.2950904075286713E+0);
    it += addPoints6(it, 0.2541599713080121E-3, 0.6325039812653463E+0, 0.3267458451113286E+0);
    it += addPoints6(it, 0.2317380975862936E-3, 0.3981986708423407E+0, 0.3183291458749821E-1);
    it += addPoints6(it, 0.2378550733719775E-3, 0.4382791182133300E+0, 0.6459548193880908E-1);
    it += addPoints6(it, 0.2428884456739118E-3, 0.4769233057218166E+0, 0.9795757037087952E-1);
    it += addPoints6(it, 0.2469002655757292E-3, 0.5140823911194238E+0, 0.1316307235126655E+0);
    it += addPoints6(it, 0.2499657574265851E-3, 0.5496977833862983E+0, 0.1653556486358704E+0);
    it += addPoints6(it, 0.2521676168486082E-3, 0.5837047306512727E+0, 0.1988931724126510E+0);
    it += addPoints6(it, 0.2535935662645334E-3, 0.6160349566926879E+0, 0.2320174581438950E+0);
    it += addPoints6(it, 0.2543356743363214E-3, 0.6466185353209440E+0, 0.2645106562168662E+0);
    it += addPoints6(it, 0.2427353285201535E-3, 0.4810835158795404E+0, 0.3275917807743992E-1);
    it += addPoints6(it, 0.2468258039744386E-3, 0.5199925041324341E+0, 0.6612546183967181E-1);
    it += addPoints6(it, 0.2500060956440310E-3, 0.5571717692207494E+0, 0.9981498331474143E-1);
    it += addPoints6(it, 0.2523238365420979E-3, 0.5925789250836378E+0, 0.1335687001410374E+0);
    it += addPoints6(it, 0.2538399260252846E-3, 0.6261658523859670E+0, 0.1671444402896463E+0);
    it += addPoints6(it, 0.2546255927268069E-3, 0.6578811126669331E+0, 0.2003106382156076E+0);
    it += addPoints6(it, 0.2500583360048449E-3, 0.5609624612998100E+0, 0.3337500940231335E-1);
    it += addPoints6(it, 0.2524777638260203E-3, 0.5979959659984670E+0, 0.6708750335901803E-1);
    it += addPoints6(it, 0.2540951193860656E-3, 0.6330523711054002E+0, 0.1008792126424850E+0);
    it += addPoints6(it, 0.2549524085027472E-3, 0.6660960998103972E+0, 0.1345050343171794E+0);
    it += addPoints6(it, 0.2542569507009158E-3, 0.6365384364585819E+0, 0.3372799460737052E-1);
    it += addPoints6(it, 0.2552114127580376E-3, 0.6710994302899275E+0, 0.6755249309678028E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk4802ptGrid() {
    static MassPoint grid[4802];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.9687521879420705E-4);
    it += addPoints2(it, 0.2307897895367918E-3);
    it += addPoints3(it, 0.2297310852498558E-3);
    it += addPoints4(it, 0.7386265944001919E-4, 0.2335728608887064E-1);
    it += addPoints4(it, 0.8257977698542210E-4, 0.4352987836550653E-1);
    it += addPoints4(it, 0.9706044762057630E-4, 0.6439200521088801E-1);
    it += addPoints4(it, 0.1302393847117003E-3, 0.9003943631993181E-1);
    it += addPoints4(it, 0.1541957004600968E-3, 0.1196706615548473E+0);
    it += addPoints4(it, 0.1704459770092199E-3, 0.1511715412838134E+0);
    it += addPoints4(it, 0.1827374890942906E-3, 0.1835982828503801E+0);
    it += addPoints4(it, 0.1926360817436107E-3, 0.2165081259155405E+0);
    it += addPoints4(it, 0.2008010239494833E-3, 0.2496208720417563E+0);
    it += addPoints4(it, 0.2075635983209175E-3, 0.2827200673567900E+0);
    it += addPoints4(it, 0.2131306638690909E-3, 0.3156190823994346E+0);
    it += addPoints4(it, 0.2176562329937335E-3, 0.3481476793749115E+0);
    it += addPoints4(it, 0.2212682262991018E-3, 0.3801466086947226E+0);
    it += addPoints4(it, 0.2240799515668565E-3, 0.4114652119634011E+0);
    it += addPoints4(it, 0.2261959816187525E-3, 0.4419598786519751E+0);
    it += addPoints4(it, 0.2277156368808855E-3, 0.4714925949329543E+0);
    it += addPoints4(it, 0.2287351772128336E-3, 0.4999293972879466E+0);
    it += addPoints4(it, 0.2293490814084085E-3, 0.5271387221431248E+0);
    it += addPoints4(it, 0.2296505312376273E-3, 0.5529896780837761E+0);
    it += addPoints4(it, 0.2296793832318756E-3, 0.6000856099481712E+0);
    it += addPoints4(it, 0.2295785443842974E-3, 0.6210562192785175E+0);
    it += addPoints4(it, 0.2295017931529102E-3, 0.6401165879934240E+0);
    it += addPoints4(it, 0.2295059638184868E-3, 0.6571144029244334E+0);
    it += addPoints4(it, 0.2296232343237362E-3, 0.6718910821718863E+0);
    it += addPoints4(it, 0.2298530178740771E-3, 0.6842845591099010E+0);
    it += addPoints4(it, 0.2301579790280501E-3, 0.6941353476269816E+0);
    it += addPoints4(it, 0.2304690404996513E-3, 0.7012965242212991E+0);
    it += addPoints4(it, 0.2307027995907102E-3, 0.7056471428242644E+0);
    it += addPoints5(it, 0.9312274696671092E-4, 0.4595557643585895E-1);
    it += addPoints5(it, 0.1199919385876926E-3, 0.1049316742435023E+0);
    it += addPoints5(it, 0.1598039138877690E-3, 0.1773548879549274E+0);
    it += addPoints5(it, 0.1822253763574900E-3, 0.2559071411236127E+0);
    it += addPoints5(it, 0.1988579593655040E-3, 0.3358156837985898E+0);
    it += addPoints5(it, 0.2112620102533307E-3, 0.4155835743763893E+0);
    it += addPoints5(it, 0.2201594887699007E-3, 0.4937894296167472E+0);
    it += addPoints5(it, 0.2261622590895036E-3, 0.5691569694793316E+0);
    it += addPoints5(it, 0.2296458453435705E-3, 0.6405840854894251E+0);
    it += addPoints6(it, 0.1006006990267000E-3, 0.7345133894143348E-1, 0.2177844081486067E-1);
    it += addPoints6(it, 0.1227676689635876E-3, 0.1009859834044931E+0, 0.4590362185775188E-1);
    it += addPoints6(it, 0.1467864280270117E-3, 0.1324289619748758E+0, 0.7255063095690877E-1);
    it += addPoints6(it, 0.1644178912101232E-3, 0.1654272109607127E+0, 0.1017825451960684E+0);
    it += addPoints6(it, 0.1777664890718961E-3, 0.1990767186776461E+0, 0.1325652320980364E+0);
    it += addPoints6(it, 0.1884825664516690E-3, 0.2330125945523278E+0, 0.1642765374496765E+0);
    it += addPoints6(it, 0.1973269246453848E-3, 0.2670080611108287E+0, 0.1965360374337889E+0);
    it += addPoints6(it, 0.2046767775855328E-3, 0.3008753376294316E+0, 0.2290726770542238E+0);
    it += addPoints6(it, 0.2107600125918040E-3, 0.3344475596167860E+0, 0.2616645495370823E+0);
    it += addPoints6(it, 0.2157416362266829E-3, 0.3675709724070786E+0, 0.2941150728843141E+0);
    it += addPoints6(it, 0.2197557816920721E-3, 0.4001000887587812E+0, 0.3262440400919066E+0);
    it += addPoints6(it, 0.2229192611835437E-3, 0.4318956350436028E+0, 0.3578835350611916E+0);
    it += addPoints6(it, 0.2253385110212775E-3, 0.4628239056795531E+0, 0.3888751854043678E+0);
    it += addPoints6(it, 0.2271137107548774E-3, 0.4927563229773636E+0, 0.4190678003222840E+0);
    it += addPoints6(it, 0.2283414092917525E-3, 0.5215687136707969E+0, 0.4483151836883852E+0);
    it += addPoints6(it, 0.2291161673130077E-3, 0.5491402346984905E+0, 0.4764740676087880E+0);
    it += addPoints6(it, 0.2295313908576598E-3, 0.5753520160126075E+0, 0.5034021310998277E+0);
    it += addPoints6(it, 0.1438204721359031E-3, 0.1388326356417754E+0, 0.2435436510372806E-1);
    it += addPoints6(it, 0.1607738025495257E-3, 0.1743686900537244E+0, 0.5118897057342652E-1);
    it += addPoints6(it, 0.1741483853528379E-3, 0.2099737037950268E+0, 0.8014695048539634E-1);
    it += addPoints6(it, 0.1851918467519151E-3, 0.2454492590908548E+0, 0.1105117874155699E+0);
    it += addPoints6(it, 0.1944628638070613E-3, 0.2807219257864278E+0, 0.1417950531570966E+0);
    it += addPoints6(it, 0.2022495446275152E-3, 0.3156842271975842E+0, 0.1736604945719597E+0);
    it += addPoints6(it, 0.2087462382438514E-3, 0.3502090945177752E+0, 0.2058466324693981E+0);
    it += addPoints6(it, 0.2141074754818308E-3, 0.3841684849519686E+0, 0.2381284261195919E+0);
    it += addPoints6(it, 0.2184640913748162E-3, 0.4174372367906016E+0, 0.2703031270422569E+0);
    it += addPoints6(it, 0.2219309165220329E-3, 0.4498926465011892E+0, 0.3021845683091309E+0);
    it += addPoints6(it, 0.2246123118340624E-3, 0.4814146229807701E+0, 0.3335993355165720E+0);
    it += addPoints6(it, 0.2266062766915125E-3, 0.5118863625734701E+0, 0.3643833735518232E+0);
    it += addPoints6(it, 0.2280072952230796E-3, 0.5411947455119144E+0, 0.3943789541958179E+0);
    it += addPoints6(it, 0.2289082025202583E-3, 0.5692301500357246E+0, 0.4234320144403542E+0);
    it += addPoints6(it, 0.2294012695120025E-3, 0.5958857204139576E+0, 0.4513897947419260E+0);
    it += addPoints6(it, 0.1722434488736947E-3, 0.2156270284785766E+0, 0.2681225755444491E-1);
    it += addPoints6(it, 0.1830237421455091E-3, 0.2532385054909710E+0, 0.5557495747805614E-1);
    it += addPoints6(it, 0.1923855349997633E-3, 0.2902564617771537E+0, 0.8569368062950249E-1);
    it += addPoints6(it, 0.2004067861936271E-3, 0.3266979823143256E+0, 0.1167367450324135E+0);
    it += addPoints6(it, 0.2071817297354263E-3, 0.3625039627493614E+0, 0.1483861994003304E+0);
    it += addPoints6(it, 0.2128250834102103E-3, 0.3975838937548699E+0, 0.1803821503011405E+0);
    it += addPoints6(it, 0.2174513719440102E-3, 0.4318396099009774E+0, 0.2124962965666424E+0);
    it += addPoints6(it, 0.2211661839150214E-3, 0.4651706555732742E+0, 0.2445221837805913E+0);
    it += addPoints6(it, 0.2240665257813102E-3, 0.4974752649620969E+0, 0.2762701224322987E+0);
    it += addPoints6(it, 0.2262439516632620E-3, 0.5286517579627517E+0, 0.3075627775211328E+0);
    it += addPoints6(it, 0.2277874557231869E-3, 0.5586001195731895E+0, 0.3382311089826877E+0);
    it += addPoints6(it, 0.2287854314454994E-3, 0.5872229902021319E+0, 0.3681108834741399E+0);
    it += addPoints6(it, 0.2293268499615575E-3, 0.6144258616235123E+0, 0.3970397446872839E+0);
    it += addPoints6(it, 0.1912628201529828E-3, 0.2951676508064861E+0, 0.2867499538750441E-1);
    it += addPoints6(it, 0.1992499672238701E-3, 0.3335085485472725E+0, 0.5867879341903510E-1);
    it += addPoints6(it, 0.2061275533454027E-3, 0.3709561760636381E+0, 0.8961099205022284E-1);
    it += addPoints6(it, 0.2119318215968572E-3, 0.4074722861667498E+0, 0.1211627927626297E+0);
    it += addPoints6(it, 0.2167416581882652E-3, 0.4429923648839117E+0, 0.1530748903554898E+0);
    it += addPoints6(it, 0.2206430730516600E-3, 0.4774428052721736E+0, 0.1851176436721877E+0);
    it += addPoints6(it, 0.2237186938699523E-3, 0.5107446539535904E+0, 0.2170829107658179E+0);
    it += addPoints6(it, 0.2260480075032884E-3, 0.5428151370542935E+0, 0.2487786689026271E+0);
    it += addPoints6(it, 0.2277098884558542E-3, 0.5735699292556964E+0, 0.2800239952795016E+0);
    it += addPoints6(it, 0.2287845715109671E-3, 0.6029253794562866E+0, 0.3106445702878119E+0);
    it += addPoints6(it, 0.2293547268236294E-3, 0.6307998987073145E+0, 0.3404689500841194E+0);
    it += addPoints6(it, 0.2056073839852528E-3, 0.3752652273692719E+0, 0.2997145098184479E-1);
    it += addPoints6(it, 0.2114235865831876E-3, 0.4135383879344028E+0, 0.6086725898678011E-1);
    it += addPoints6(it, 0.2163175629770551E-3, 0.4506113885153907E+0, 0.9238849548435643E-1);
    it += addPoints6(it, 0.2203392158111650E-3, 0.4864401554606072E+0, 0.1242786603851851E+0);
    it += addPoints6(it, 0.2235473176847839E-3, 0.5209708076611709E+0, 0.1563086731483386E+0);
    it += addPoints6(it, 0.2260024141501235E-3, 0.5541422135830122E+0, 0.1882696509388506E+0);
    it += addPoints6(it, 0.2277675929329182E-3, 0.5858880915113817E+0, 0.2199672979126059E+0);
    it += addPoints6(it, 0.2289102112284834E-3, 0.6161399390603444E+0, 0.2512165482924867E+0);
    it += addPoints6(it, 0.2295027954625118E-3, 0.6448296482255090E+0, 0.2818368701871888E+0);
    it += addPoints6(it, 0.2161281589879992E-3, 0.4544796274917948E+0, 0.3088970405060312E-1);
    it += addPoints6(it, 0.2201980477395102E-3, 0.4919389072146628E+0, 0.6240947677636835E-1);
    it += addPoints6(it, 0.2234952066593166E-3, 0.5279313026985183E+0, 0.9430706144280313E-1);
    it += addPoints6(it, 0.2260540098520838E-3, 0.5624169925571135E+0, 0.1263547818770374E+0);
    it += addPoints6(it, 0.2279157981899988E-3, 0.5953484627093287E+0, 0.1583430788822594E+0);
    it += addPoints6(it, 0.2291296918565571E-3, 0.6266730715339185E+0, 0.1900748462555988E+0);
    it += addPoints6(it, 0.2297533752536649E-3, 0.6563363204278871E+0, 0.2213599519592567E+0);
    it += addPoints6(it, 0.2234927356465995E-3, 0.5314574716585696E+0, 0.3152508811515374E-1);
    it += addPoints6(it, 0.2261288012985219E-3, 0.5674614932298185E+0, 0.6343865291465561E-1);
    it += addPoints6(it, 0.2280818160923688E-3, 0.6017706004970264E+0, 0.9551503504223951E-1);
    it += addPoints6(it, 0.2293773295180159E-3, 0.6343471270264178E+0, 0.1275440099801196E+0);
    it += addPoints6(it, 0.2300528767338634E-3, 0.6651494599127802E+0, 0.1593252037671960E+0);
    it += addPoints6(it, 0.2281893855065666E-3, 0.6050184986005704E+0, 0.3192538338496105E-1);
    it += addPoints6(it, 0.2295720444840727E-3, 0.6390163550880400E+0, 0.6402824353962306E-1);
    it += addPoints6(it, 0.2303227649026753E-3, 0.6711199107088448E+0, 0.9609805077002909E-1);
    it += addPoints6(it, 0.2304831913227114E-3, 0.6741354429572275E+0, 0.3211853196273233E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk5294ptGrid() {
    static MassPoint grid[5294];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.9080510764308163E-4);
    it += addPoints3(it, 0.2084824361987793E-3);
    it += addPoints4(it, 0.5011105657239616E-4, 0.2303261686261450E-1);
    it += addPoints4(it, 0.5942520409683854E-4, 0.3757208620162394E-1);
    it += addPoints4(it, 0.9564394826109721E-4, 0.5821912033821852E-1);
    it += addPoints4(it, 0.1185530657126338E-3, 0.8403127529194872E-1);
    it += addPoints4(it, 0.1364510114230331E-3, 0.1122927798060578E+0);
    it += addPoints4(it, 0.1505828825605415E-3, 0.1420125319192987E+0);
    it += addPoints4(it, 0.1619298749867023E-3, 0.1726396437341978E+0);
    it += addPoints4(it, 0.1712450504267789E-3, 0.2038170058115696E+0);
    it += addPoints4(it, 0.1789891098164999E-3, 0.2352849892876508E+0);
    it += addPoints4(it, 0.1854474955629795E-3, 0.2668363354312461E+0);
    it += addPoints4(it, 0.1908148636673661E-3, 0.2982941279900452E+0);
    it += addPoints4(it, 0.1952377405281833E-3, 0.3295002922087076E+0);
    it += addPoints4(it, 0.1988349254282232E-3, 0.3603094918363593E+0);
    it += addPoints4(it, 0.2017079807160050E-3, 0.3905857895173920E+0);
    it += addPoints4(it, 0.2039473082709094E-3, 0.4202005758160837E+0);
    it += addPoints4(it, 0.2056360279288953E-3, 0.4490310061597227E+0);
    it += addPoints4(it, 0.2068525823066865E-3, 0.4769586160311491E+0);
    it += addPoints4(it, 0.2076724877534488E-3, 0.5038679887049750E+0);
    it += addPoints4(it, 0.2081694278237885E-3, 0.5296454286519961E+0);
    it += addPoints4(it, 0.2084157631219326E-3, 0.5541776207164850E+0);
    it += addPoints4(it, 0.2084381531128593E-3, 0.5990467321921213E+0);
    it += addPoints4(it, 0.2083476277129307E-3, 0.6191467096294587E+0);
    it += addPoints4(it, 0.2082686194459732E-3, 0.6375251212901849E+0);
    it += addPoints4(it, 0.2082475686112415E-3, 0.6540514381131168E+0);
    it += addPoints4(it, 0.2083139860289915E-3, 0.6685899064391510E+0);
    it += addPoints4(it, 0.2084745561831237E-3, 0.6810013009681648E+0);
    it += addPoints4(it, 0.2087091313375890E-3, 0.6911469578730340E+0);
    it += addPoints4(it, 0.2089718413297697E-3, 0.6988956915141736E+0);
    it += addPoints4(it, 0.2092003303479793E-3, 0.7041335794868720E+0);
    it += addPoints4(it, 0.2093336148263241E-3, 0.7067754398018567E+0);
    it += addPoints5(it, 0.7591708117365267E-4, 0.3840368707853623E-1);
    it += addPoints5(it, 0.1083383968169186E-3, 0.9835485954117399E-1);
    it += addPoints5(it, 0.1403019395292510E-3, 0.1665774947612998E+0);
    it += addPoints5(it, 0.1615970179286436E-3, 0.2405702335362910E+0);
    it += addPoints5(it, 0.1771144187504911E-3, 0.3165270770189046E+0);
    it += addPoints5(it, 0.1887760022988168E-3, 0.3927386145645443E+0);
    it += addPoints5(it, 0.1973474670768214E-3, 0.4678825918374656E+0);
    it += addPoints5(it, 0.2033787661234659E-3, 0.5408022024266935E+0);
    it += addPoints5(it, 0.2072343626517331E-3, 0.6104967445752438E+0);
    it += addPoints5(it, 0.2091177834226918E-3, 0.6760910702685738E+0);
    it += addPoints6(it, 0.9316684484675566E-4, 0.6655644120217392E-1, 0.1936508874588424E-1);
    it += addPoints6(it, 0.1116193688682976E-3, 0.9446246161270182E-1, 0.4252442002115869E-1);
    it += addPoints6(it, 0.1298623551559414E-3, 0.1242651925452509E+0, 0.6806529315354374E-1);
    it += addPoints6(it, 0.1450236832456426E-3, 0.1553438064846751E+0, 0.9560957491205369E-1);
    it += addPoints6(it, 0.1572719958149914E-3, 0.1871137110542670E+0, 0.1245931657452888E+0);
    it += addPoints6(it, 0.1673234785867195E-3, 0.2192612628836257E+0, 0.1545385828778978E+0);
    it += addPoints6(it, 0.1756860118725188E-3, 0.2515682807206955E+0, 0.1851004249723368E+0);
    it += addPoints6(it, 0.1826776290439367E-3, 0.2838535866287290E+0, 0.2160182608272384E+0);
    it += addPoints6(it, 0.1885116347992865E-3, 0.3159578817528521E+0, 0.2470799012277111E+0);
    it += addPoints6(it, 0.1933457860170574E-3, 0.3477370882791392E+0, 0.2781014208986402E+0);
    it += addPoints6(it, 0.1973060671902064E-3, 0.3790576960890540E+0, 0.3089172523515731E+0);
    it += addPoints6(it, 0.2004987099616311E-3, 0.4097938317810200E+0, 0.3393750055472244E+0);
    it += addPoints6(it, 0.2030170909281499E-3, 0.4398256572859637E+0, 0.3693322470987730E+0);
    it += addPoints6(it, 0.2049461460119080E-3, 0.4690384114718480E+0, 0.3986541005609877E+0);
    it += addPoints6(it, 0.2063653565200186E-3, 0.4973216048301053E+0, 0.4272112491408562E+0);
    it += addPoints6(it, 0.2073507927381027E-3, 0.5245681526132446E+0, 0.4548781735309936E+0);
    it += addPoints6(it, 0.2079764593256122E-3, 0.5506733911803888E+0, 0.4815315355023251E+0);
    it += addPoints6(it, 0.2083150534968778E-3, 0.5755339829522475E+0, 0.5070486445801855E+0);
    it += addPoints6(it, 0.1262715121590664E-3, 0.1305472386056362E+0, 0.2284970375722366E-1);
    it += addPoints6(it, 0.1414386128545972E-3, 0.1637327908216477E+0, 0.4812254338288384E-1);
    it += addPoints6(it, 0.1538740401313898E-3, 0.1972734634149637E+0, 0.7531734457511935E-1);
    it += addPoints6(it, 0.1642434942331432E-3, 0.2308694653110130E+0, 0.1039043639882017E+0);
    it += addPoints6(it, 0.1729790609237496E-3, 0.2643899218338160E+0, 0.1334526587117626E+0);
    it += addPoints6(it, 0.1803505190260828E-3, 0.2977171599622171E+0, 0.1636414868936382E+0);
    it += addPoints6(it, 0.1865475350079657E-3, 0.3307293903032310E+0, 0.1942195406166568E+0);
    it += addPoints6(it, 0.1917182669679069E-3, 0.3633069198219073E+0, 0.2249752879943753E+0);
    it += addPoints6(it, 0.1959851709034382E-3, 0.3953346955922727E+0, 0.2557218821820032E+0);
    it += addPoints6(it, 0.1994529548117882E-3, 0.4267018394184914E+0, 0.2862897925213193E+0);
    it += addPoints6(it, 0.2022138911146548E-3, 0.4573009622571704E+0, 0.3165224536636518E+0);
    it += addPoints6(it, 0.2043518024208592E-3, 0.4870279559856109E+0, 0.3462730221636496E+0);
    it += addPoints6(it, 0.2059450313018110E-3, 0.5157819581450322E+0, 0.3754016870282835E+0);
    it += addPoints6(it, 0.2070685715318472E-3, 0.5434651666465393E+0, 0.4037733784993613E+0);
    it += addPoints6(it, 0.2077955310694373E-3, 0.5699823887764627E+0, 0.4312557784139123E+0);
    it += addPoints6(it, 0.2081980387824712E-3, 0.5952403350947741E+0, 0.4577175367122110E+0);
    it += addPoints6(it, 0.1521318610377956E-3, 0.2025152599210369E+0, 0.2520253617719557E-1);
    it += addPoints6(it, 0.1622772720185755E-3, 0.2381066653274425E+0, 0.5223254506119000E-1);
    it += addPoints6(it, 0.1710498139420709E-3, 0.2732823383651612E+0, 0.8060669688588620E-1);
    it += addPoints6(it, 0.1785911149448736E-3, 0.3080137692611118E+0, 0.1099335754081255E+0);
    it += addPoints6(it, 0.1850125313687736E-3, 0.3422405614587601E+0, 0.1399120955959857E+0);
    it += addPoints6(it, 0.1904229703933298E-3, 0.3758808773890420E+0, 0.1702977801651705E+0);
    it += addPoints6(it, 0.1949259956121987E-3, 0.4088458383438932E+0, 0.2008799256601680E+0);
    it += addPoints6(it, 0.1986161545363960E-3, 0.4410450550841152E+0, 0.2314703052180836E+0);
    it += addPoints6(it, 0.2015790585641370E-3, 0.4723879420561312E+0, 0.2618972111375892E+0);
    it += addPoints6(it, 0.2038934198707418E-3, 0.5027843561874343E+0, 0.2920013195600270E+0);
    it += addPoints6(it, 0.2056334060538251E-3, 0.5321453674452458E+0, 0.3216322555190551E+0);
    it += addPoints6(it, 0.2068705959462289E-3, 0.5603839113834030E+0, 0.3506456615934198E+0);
    it += addPoints6(it, 0.2076753906106002E-3, 0.5874150706875146E+0, 0.3789007181306267E+0);
    it += addPoints6(it, 0.2081179391734803E-3, 0.6131559381660038E+0, 0.4062580170572782E+0);
    it += addPoints6(it, 0.1700345216228943E-3, 0.2778497016394506E+0, 0.2696271276876226E-1);
    it += addPoints6(it, 0.1774906779990410E-3, 0.3143733562261912E+0, 0.5523469316960465E-1);
    it += addPoints6(it, 0.1839659377002642E-3, 0.3501485810261827E+0, 0.8445193201626464E-1);
    it += addPoints6(it, 0.1894987462975169E-3, 0.3851430322303653E+0, 0.1143263119336083E+0);
    it += addPoints6(it, 0.1941548809452595E-3, 0.4193013979470415E+0, 0.1446177898344475E+0);
    it += addPoints6(it, 0.1980078427252384E-3, 0.4525585960458567E+0, 0.1751165438438091E+0);
    it += addPoints6(it, 0.2011296284744488E-3, 0.4848447779622947E+0, 0.2056338306745660E+0);
    it += addPoints6(it, 0.2035888456966776E-3, 0.5160871208276894E+0, 0.2359965487229226E+0);
    it += addPoints6(it, 0.2054516325352142E-3, 0.5462112185696926E+0, 0.2660430223139146E+0);
    it += addPoints6(it, 0.2067831033092635E-3, 0.5751425068101757E+0, 0.2956193664498032E+0);
    it += addPoints6(it, 0.2076485320284876E-3, 0.6028073872853596E+0, 0.3245763905312779E+0);
    it += addPoints6(it, 0.2081141439525255E-3, 0.6291338275278409E+0, 0.3527670026206972E+0);
    it += addPoints6(it, 0.1834383015469222E-3, 0.3541797528439391E+0, 0.2823853479435550E-1);
    it += addPoints6(it, 0.1889540591777677E-3, 0.3908234972074657E+0, 0.5741296374713106E-1);
    it += addPoints6(it, 0.1936677023597375E-3, 0.4264408450107590E+0, 0.8724646633650199E-1);
    it += addPoints6(it, 0.1976176495066504E-3, 0.4609949666553286E+0, 0.1175034422915616E+0);
    it += addPoints6(it, 0.2008536004560983E-3, 0.4944389496536006E+0, 0.1479755652628428E+0);
    it += addPoints6(it, 0.2034280351712291E-3, 0.5267194884346086E+0, 0.1784740659484352E+0);
    it += addPoints6(it, 0.2053944466027758E-3, 0.5577787810220990E+0, 0.2088245700431244E+0);
    it += addPoints6(it, 0.2068077642882360E-3, 0.5875563763536670E+0, 0.2388628136570763E+0);
    it += addPoints6(it, 0.2077250949661599E-3, 0.6159910016391269E+0, 0.2684308928769185E+0);
    it += addPoints6(it, 0.2082062440705320E-3, 0.6430219602956268E+0, 0.2973740761960252E+0);
    it += addPoints6(it, 0.1934374486546626E-3, 0.4300647036213646E+0, 0.2916399920493977E-1);
    it += addPoints6(it, 0.1974107010484300E-3, 0.4661486308935531E+0, 0.5898803024755659E-1);
    it += addPoints6(it, 0.2007129290388658E-3, 0.5009658555287261E+0, 0.8924162698525409E-1);
    it += addPoints6(it, 0.2033736947471293E-3, 0.5344824270447704E+0, 0.1197185199637321E+0);
    it += addPoints6(it, 0.2054287125902493E-3, 0.5666575997416371E+0, 0.1502300756161382E+0);
    it += addPoints6(it, 0.2069184936818894E-3, 0.5974457471404752E+0, 0.1806004191913564E+0);
    it += addPoints6(it, 0.2078883689808782E-3, 0.6267984444116886E+0, 0.2106621764786252E+0);
    it += addPoints6(it, 0.2083886366116359E-3, 0.6546664713575417E+0, 0.2402526932671914E+0);
    it += addPoints6(it, 0.2006593275470817E-3, 0.5042711004437253E+0, 0.2982529203607657E-1);
    it += addPoints6(it, 0.2033728426135397E-3, 0.5392127456774380E+0, 0.6008728062339922E-1);
    it += addPoints6(it, 0.2055008781377608E-3, 0.5726819437668618E+0, 0.9058227674571398E-1);
    it += addPoints6(it, 0.2070651783518502E-3, 0.6046469254207278E+0, 0.1211219235803400E+0);
    it += addPoints6(it, 0.2080953335094320E-3, 0.6350716157434952E+0, 0.1515286404791580E+0);
    it += addPoints6(it, 0.2086284998988521E-3, 0.6639177679185454E+0, 0.1816314681255552E+0);
    it += addPoints6(it, 0.2055549387644668E-3, 0.5757276040972253E+0, 0.3026991752575440E-1);
    it += addPoints6(it, 0.2071871850267654E-3, 0.6090265823139755E+0, 0.6078402297870770E-1);
    it += addPoints6(it, 0.2082856600431965E-3, 0.6406735344387661E+0, 0.9135459984176636E-1);
    it += addPoints6(it, 0.2088705858819358E-3, 0.6706397927793709E+0, 0.1218024155966590E+0);
    it += addPoints6(it, 0.2083995867536322E-3, 0.6435019674426665E+0, 0.3052608357660639E-1);
    it += addPoints6(it, 0.2090509712889637E-3, 0.6747218676375681E+0, 0.6112185773983089E-1);
    return grid;
}

MassPoint const *LebedevGridMgr::mk5810ptGrid() {
    static MassPoint grid[5810];
    MassPoint *it = &grid[0];
    it += addPoints1(it, 0.9735347946175486E-5);
    it += addPoints2(it, 0.1907581241803167E-3);
    it += addPoints3(it, 0.1901059546737578E-3);
    it += addPoints4(it, 0.3926424538919212E-4, 0.1182361662400277E-1);
    it += addPoints4(it, 0.6667905467294382E-4, 0.3062145009138958E-1);
    it += addPoints4(it, 0.8868891315019135E-4, 0.5329794036834243E-1);
    it += addPoints4(it, 0.1066306000958872E-3, 0.7848165532862220E-1);
    it += addPoints4(it, 0.1214506743336128E-3, 0.1054038157636201E+0);
    it += addPoints4(it, 0.1338054681640871E-3, 0.1335577797766211E+0);
    it += addPoints4(it, 0.1441677023628504E-3, 0.1625769955502252E+0);
    it += addPoints4(it, 0.1528880200826557E-3, 0.1921787193412792E+0);
    it += addPoints4(it, 0.1602330623773609E-3, 0.2221340534690548E+0);
    it += addPoints4(it, 0.1664102653445244E-3, 0.2522504912791132E+0);
    it += addPoints4(it, 0.1715845854011323E-3, 0.2823610860679697E+0);
    it += addPoints4(it, 0.1758901000133069E-3, 0.3123173966267560E+0);
    it += addPoints4(it, 0.1794382485256736E-3, 0.3419847036953789E+0);
    it += addPoints4(it, 0.1823238106757407E-3, 0.3712386456999758E+0);
    it += addPoints4(it, 0.1846293252959976E-3, 0.3999627649876828E+0);
    it += addPoints4(it, 0.1864284079323098E-3, 0.4280466458648093E+0);
    it += addPoints4(it, 0.1877882694626914E-3, 0.4553844360185711E+0);
    it += addPoints4(it, 0.1887716321852025E-3, 0.4818736094437834E+0);
    it += addPoints4(it, 0.1894381638175673E-3, 0.5074138709260629E+0);
    it += addPoints4(it, 0.1898454899533629E-3, 0.5319061304570707E+0);
    it += addPoints4(it, 0.1900497929577815E-3, 0.5552514978677286E+0);
    it += addPoints4(it, 0.1900671501924092E-3, 0.5981009025246183E+0);
    it += addPoints4(it, 0.1899837555533510E-3, 0.6173990192228116E+0);
    it += addPoints4(it, 0.1899014113156229E-3, 0.6351365239411131E+0);
    it += addPoints4(it, 0.1898581257705106E-3, 0.6512010228227200E+0);
    it += addPoints4(it, 0.1898804756095753E-3, 0.6654758363948120E+0);
    it += addPoints4(it, 0.1899793610426402E-3, 0.6778410414853370E+0);
    it += addPoints4(it, 0.1901464554844117E-3, 0.6881760887484110E+0);
    it += addPoints4(it, 0.1903533246259542E-3, 0.6963645267094598E+0);
    it += addPoints4(it, 0.1905556158463228E-3, 0.7023010617153579E+0);
    it += addPoints4(it, 0.1907037155663528E-3, 0.7059004636628753E+0);
    it += addPoints5(it, 0.5992997844249967E-4, 0.3552470312472575E-1);
    it += addPoints5(it, 0.9749059382456978E-4, 0.9151176620841283E-1);
    it += addPoints5(it, 0.1241680804599158E-3, 0.1566197930068980E+0);
    it += addPoints5(it, 0.1437626154299360E-3, 0.2265467599271907E+0);
    it += addPoints5(it, 0.1584200054793902E-3, 0.2988242318581361E+0);
    it += addPoints5(it, 0.1694436550982744E-3, 0.3717482419703886E+0);
    it += addPoints5(it, 0.1776617014018108E-3, 0.4440094491758889E+0);
    it += addPoints5(it, 0.1836132434440077E-3, 0.5145337096756642E+0);
    it += addPoints5(it, 0.1876494727075983E-3, 0.5824053672860230E+0);
    it += addPoints5(it, 0.1899906535336482E-3, 0.6468283961043370E+0);
    it += addPoints6(it, 0.8143252820767350E-4, 0.6095964259104373E-1, 0.1787828275342931E-1);
    it += addPoints6(it, 0.9998859890887728E-4, 0.8811962270959388E-1, 0.3953888740792096E-1);
    it += addPoints6(it, 0.1156199403068359E-3, 0.1165936722428831E+0, 0.6378121797722990E-1);
    it += addPoints6(it, 0.1287632092635513E-3, 0.1460232857031785E+0, 0.8985890813745037E-1);
    it += addPoints6(it, 0.1398378643365139E-3, 0.1761197110181755E+0, 0.1172606510576162E+0);
    it += addPoints6(it, 0.1491876468417391E-3, 0.2066471190463718E+0, 0.1456102876970995E+0);
    it += addPoints6(it, 0.1570855679175456E-3, 0.2374076026328152E+0, 0.1746153823011775E+0);
    it += addPoints6(it, 0.1637483948103775E-3, 0.2682305474337051E+0, 0.2040383070295584E+0);
    it += addPoints6(it, 0.1693500566632843E-3, 0.2989653312142369E+0, 0.2336788634003698E+0);
    it += addPoints6(it, 0.1740322769393633E-3, 0.3294762752772209E+0, 0.2633632752654219E+0);
    it += addPoints6(it, 0.1779126637278296E-3, 0.3596390887276086E+0, 0.2929369098051601E+0);
    it += addPoints6(it, 0.1810908108835412E-3, 0.3893383046398812E+0, 0.3222592785275512E+0);
    it += addPoints6(it, 0.1836529132600190E-3, 0.4184653789358347E+0, 0.3512004791195743E+0);
    it += addPoints6(it, 0.1856752841777379E-3, 0.4469172319076166E+0, 0.3796385677684537E+0);
    it += addPoints6(it, 0.1872270566606832E-3, 0.4745950813276976E+0, 0.4074575378263879E+0);
    it += addPoints6(it, 0.1883722645591307E-3, 0.5014034601410262E+0, 0.4345456906027828E+0);
    it += addPoints6(it, 0.1891714324525297E-3, 0.5272493404551239E+0, 0.4607942515205134E+0);
    it += addPoints6(it, 0.1896827480450146E-3, 0.5520413051846366E+0, 0.4860961284181720E+0);
    it += addPoints6(it, 0.1899628417059528E-3, 0.5756887237503077E+0, 0.5103447395342790E+0);
    it += addPoints6(it, 0.1123301829001669E-3, 0.1225039430588352E+0, 0.2136455922655793E-1);
    it += addPoints6(it, 0.1253698826711277E-3, 0.1539113217321372E+0, 0.4520926166137188E-1);
    it += addPoints6(it, 0.1366266117678531E-3, 0.1856213098637712E+0, 0.7086468177864818E-1);
    it += addPoints6(it, 0.1462736856106918E-3, 0.2174998728035131E+0, 0.9785239488772918E-1);
    it += addPoints6(it, 0.1545076466685412E-3, 0.2494128336938330E+0, 0.1258106396267210E+0);
    it += addPoints6(it, 0.1615096280814007E-3, 0.2812321562143480E+0, 0.1544529125047001E+0);
    it += addPoints6(it, 0.1674366639741759E-3, 0.3128372276456111E+0, 0.1835433512202753E+0);
    it += addPoints6(it, 0.1724225002437900E-3, 0.3441145160177973E+0, 0.2128813258619585E+0);
    it += addPoints6(it, 0.1765810822987288E-3, 0.3749567714853510E+0, 0.2422913734880829E+0);
    it += addPoints6(it, 0.1800104126010751E-3, 0.4052621732015610E+0, 0.2716163748391453E+0);
    it += addPoints6(it, 0.1827960437331284E-3, 0.4349335453522385E+0, 0.3007127671240280E+0);
    it += addPoints6(it, 0.1850140300716308E-3, 0.4638776641524965E+0, 0.3294470677216479E+0);
    it += addPoints6(it, 0.1867333507394938E-3, 0.4920046410462687E+0, 0.3576932543699155E+0);
    it += addPoints6(it, 0.1880178688638289E-3, 0.5192273554861704E+0, 0.3853307059757764E+0);
    it += addPoints6(it, 0.1889278925654758E-3, 0.5454609081136522E+0, 0.4122425044452694E+0);
    it += addPoints6(it, 0.1895213832507346E-3, 0.5706220661424140E+0, 0.4383139587781027E+0);
    it += addPoints6(it, 0.1898548277397420E-3, 0.5946286755181518E+0, 0.4634312536300553E+0);
    it += addPoints6(it, 0.1349105935937341E-3, 0.1905370790924295E+0, 0.2371311537781979E-1);
    it += addPoints6(it, 0.1444060068369326E-3, 0.2242518717748009E+0, 0.4917878059254806E-1);
    it += addPoints6(it, 0.1526797390930008E-3, 0.2577190808025936E+0, 0.7595498960495142E-1);
    it += addPoints6(it, 0.1598208771406474E-3, 0.2908724534927187E+0, 0.1036991083191100E+0);
    it += addPoints6(it, 0.1659354368615331E-3, 0.3236354020056219E+0, 0.1321348584450234E+0);
    it += addPoints6(it, 0.1711279910946440E-3, 0.3559267359304543E+0, 0.1610316571314789E+0);
    it += addPoints6(it, 0.1754952725601440E-3, 0.3876637123676956E+0, 0.1901912080395707E+0);
    it += addPoints6(it, 0.1791247850802529E-3, 0.4187636705218842E+0, 0.2194384950137950E+0);
    it += addPoints6(it, 0.1820954300877716E-3, 0.4491449019883107E+0, 0.2486155334763858E+0);
    it += addPoints6(it, 0.1844788524548449E-3, 0.4787270932425445E+0, 0.2775768931812335E+0);
    it += addPoints6(it, 0.1863409481706220E-3, 0.5074315153055574E+0, 0.3061863786591120E+0);
    it += addPoints6(it, 0.1877433008795068E-3, 0.5351810507738336E+0, 0.3343144718152556E+0);
    it += addPoints6(it, 0.1887444543705232E-3, 0.5619001025975381E+0, 0.3618362729028427E+0);
    it += addPoints6(it, 0.1894009829375006E-3, 0.5875144035268046E+0, 0.3886297583620408E+0);
    it += addPoints6(it, 0.1897683345035198E-3, 0.6119507308734495E+0, 0.4145742277792031E+0);
    it += addPoints6(it, 0.1517327037467653E-3, 0.2619733870119463E+0, 0.2540047186389353E-1);
    it += addPoints6(it, 0.1587740557483543E-3, 0.2968149743237949E+0, 0.5208107018543989E-1);
    it += addPoints6(it, 0.1649093382274097E-3, 0.3310451504860488E+0, 0.7971828470885599E-1);
    it += addPoints6(it, 0.1701915216193265E-3, 0.3646215567376676E+0, 0.1080465999177927E+0);
    it += addPoints6(it, 0.1746847753144065E-3, 0.3974916785279360E+0, 0.1368413849366629E+0);
    it += addPoints6(it, 0.1784555512007570E-3, 0.4295967403772029E+0, 0.1659073184763559E+0);
    it += addPoints6(it, 0.1815687562112174E-3, 0.4608742854473447E+0, 0.1950703730454614E+0);
    it += addPoints6(it, 0.1840864370663302E-3, 0.4912598858949903E+0, 0.2241721144376724E+0);
    it += addPoints6(it, 0.1860676785390006E-3, 0.5206882758945558E+0, 0.2530655255406489E+0);
    it += addPoints6(it, 0.1875690583743703E-3, 0.5490940914019819E+0, 0.2816118409731066E+0);
    it += addPoints6(it, 0.1886453236347225E-3, 0.5764123302025542E+0, 0.3096780504593238E+0);
    it += addPoints6(it, 0.1893501123329645E-3, 0.6025786004213506E+0, 0.3371348366394987E+0);
    it += addPoints6(it, 0.1897366184519868E-3, 0.6275291964794956E+0, 0.3638547827694396E+0);
    it += addPoints6(it, 0.1643908815152736E-3, 0.3348189479861771E+0, 0.2664841935537443E-1);
    it += addPoints6(it, 0.1696300350907768E-3, 0.3699515545855295E+0, 0.5424000066843495E-1);
    it += addPoints6(it, 0.1741553103844483E-3, 0.4042003071474669E+0, 0.8251992715430854E-1);
    it += addPoints6(it, 0.1780015282386092E-3, 0.4375320100182624E+0, 0.1112695182483710E+0);
    it += addPoints6(it, 0.1812116787077125E-3, 0.4699054490335947E+0, 0.1402964116467816E+0);
    it += addPoints6(it, 0.1838323158085421E-3, 0.5012739879431952E+0, 0.1694275117584291E+0);
    it += addPoints6(it, 0.1859113119837737E-3, 0.5315874883754966E+0, 0.1985038235312689E+0);
    it += addPoints6(it, 0.1874969220221698E-3, 0.5607937109622117E+0, 0.2273765660020893E+0);
    it += addPoints6(it, 0.1886375612681076E-3, 0.5888393223495521E+0, 0.2559041492849764E+0);
    it += addPoints6(it, 0.1893819575809276E-3, 0.6156705979160163E+0, 0.2839497251976899E+0);
    it += addPoints6(it, 0.1897794748256767E-3, 0.6412338809078123E+0, 0.3113791060500690E+0);
    it += addPoints6(it, 0.1738963926584846E-3, 0.4076051259257167E+0, 0.2757792290858463E-1);
    it += addPoints6(it, 0.1777442359873466E-3, 0.4423788125791520E+0, 0.5584136834984293E-1);
    it += addPoints6(it, 0.1810010815068719E-3, 0.4760480917328258E+0, 0.8457772087727143E-1);
    it += addPoints6(it, 0.1836920318248129E-3, 0.5085838725946297E+0, 0.1135975846359248E+0);
    it += addPoints6(it, 0.1858489473214328E-3, 0.5399513637391218E+0, 0.1427286904765053E+0);
    it += addPoints6(it, 0.1875079342496592E-3, 0.5701118433636380E+0, 0.1718112740057635E+0);
    it += addPoints6(it, 0.1887080239102310E-3, 0.5990240530606021E+0, 0.2006944855985351E+0);
    it += addPoints6(it, 0.1894905752176822E-3, 0.6266452685139695E+0, 0.2292335090598907E+0);
    it += addPoints6(it, 0.1898991061200695E-3, 0.6529320971415942E+0, 0.2572871512353714E+0);
    it += addPoints6(it, 0.1809065016458791E-3, 0.4791583834610126E+0, 0.2826094197735932E-1);
    it += addPoints6(it, 0.1836297121596799E-3, 0.5130373952796940E+0, 0.5699871359683649E-1);
    it += addPoints6(it, 0.1858426916241869E-3, 0.5456252429628476E+0, 0.8602712528554394E-1);
    it += addPoints6(it, 0.1875654101134641E-3, 0.5768956329682385E+0, 0.1151748137221281E+0);
    it += addPoints6(it, 0.1888240751833503E-3, 0.6068186944699046E+0, 0.1442811654136362E+0);
    it += addPoints6(it, 0.1896497383866979E-3, 0.6353622248024907E+0, 0.1731930321657680E+0);
    it += addPoints6(it, 0.1900775530219121E-3, 0.6624927035731797E+0, 0.2017619958756061E+0);
    it += addPoints6(it, 0.1858525041478814E-3, 0.5484933508028488E+0, 0.2874219755907391E-1);
    it += addPoints6(it, 0.1876248690077947E-3, 0.5810207682142106E+0, 0.5778312123713695E-1);
    it += addPoints6(it, 0.1889404439064607E-3, 0.6120955197181352E+0, 0.8695262371439526E-1);
    it += addPoints6(it, 0.1898168539265290E-3, 0.6416944284294319E+0, 0.1160893767057166E+0);
    it += addPoints6(it, 0.1902779940661772E-3, 0.6697926391731260E+0, 0.1450378826743251E+0);
    it += addPoints6(it, 0.1890125641731815E-3, 0.6147594390585488E+0, 0.2904957622341456E-1);
    it += addPoints6(it, 0.1899434637795751E-3, 0.6455390026356783E+0, 0.5823809152617197E-1);
    it += addPoints6(it, 0.1904520856831751E-3, 0.6747258588365477E+0, 0.8740384899884715E-1);
    it += addPoints6(it, 0.1905534498734563E-3, 0.6772135750395347E+0, 0.2919946135808105E-1);
    return grid;
}

class RadialGridMgr {
   private:
    // See P. Gill and S. Chien,  J. Comput. Chem. 24 (2003) 732-740
    static double multiexp_r(double x) { return -log(x); }
    static double multiexp_dr(double x) {
        double logx = log(x);
        return 1 / (logx * logx * x);
    }

    // See C.W. Murray, N.C. Handy, G.J. Laming,  Mol Phys 78 (1993) 997.
    // Good luck procuring a copy.
    static double em_r(double x) {
        double zzz = x / (1 - x);
        return zzz * zzz;
    }
    static double em_dr(double x) {
        double onemx = 1 - x;
        return 2 * x / (onemx * onemx * onemx);
    }

    // See A. D. Becke, J. Chem. Phys. 88 (1988) 2547
    static double becke_r(double x) { return (1 - x) / (1 + x); }
    static double becke_dr(double x) { return 2 / ((1 + x) * (1 + x)); }

    // See M. E. Mura and P. J. Knowles, J. Chem. Phys. 104 (1996) 9848
    // They have this annoying `alpha' prefactor that is five for some atoms and seven for others.
    static double mura5_r(double x) {
        double alpha = 5;
        return -alpha * log(1 - x * x * x);
    }
    static double mura5_dr(double x) {
        double alpha = 5;
        return 3 * alpha * x * x / (1 - x * x * x);
    }
    static double mura7_r(double x) {
        double alpha = 7;
        return -alpha * log(1 - x * x * x);
    }
    static double mura7_dr(double x) {
        double alpha = 7;
        return 3 * alpha * x * x / (1 - x * x * x);
    }
    // If Z corresponds to an element in group one or two, alpha = 7. Otherwise it's five.
    static bool muraKnowlesAlphaIsReallySeven(int Z) {
        return Z == 3 || Z == 4 || Z == 11 || Z == 12 || Z == 19 || Z == 20;
    }

// See O. Treutler and R. Ahlrichs, J. Chem. Phys. 102 (1995) 346
#define INVLN2 1.4426950408889634074  // = 1/log(2)
    static double ahlrichs_r(double x) {
        double alpha = 0.6;
        return -INVLN2 * pow(1 + x, alpha) * log((1 - x) / 2);
    }
    static double ahlrichs_dr(double x) {
        double alpha = 0.6;
        return INVLN2 * pow(1 + x, alpha) * (-alpha * log((1 - x) / 2) / (1 + x) + 1 / (1 - x));
    }
#undef INVLN2

    static void getTrapezoidalRoots(int n, double r[], double w[]);
    static void getChebychevRootsKind2(int n, double r[], double w[]);
    static void getLegendreRoots(
        int n, double r[],
        double w[]);  // We don't actually need this function, but I don't have the heart to delete it.
    static void getLaguerreRoots(int n, double r[], double w[]);
    static void getMultiExpRoots(int n, double r[], double w[]);

    static double maxRowSumNorm(int n, double a[], double b[]);
    static void GolombWelsch(int n, double a[], double b[], double q[]);

    struct SchemeTable {
        void (*getRoots)(int n, double r[], double w[]);
        double (*rFn)(double x);
        double (*drdxFn)(double x);
    };
    static std::map<std::string, SchemeTable> radialschemes;

   public:
    static std::string MuraKnowlesHack(const std::string &scheme, int Z);
    static void validateScheme(const std::string &schemeName);
    static void makeRadialGrid(int n, const std::string &schemeName, double r[], double w[], double Rparam);
    static bool isOutermostFirst(int n, const double r[]);
};

void RadialGridMgr::getTrapezoidalRoots(int n, double r[], double w[]) {
    // True, the weights don't add up to one. That's because
    // we're supposed to have an extra 0.5*f(a) + 0.5*f(b) at
    // the endpoints. But f(b) = f(infinity) is expected to
    // be zero and f(a) = f(0) will be multiplied by r^2 (which
    // is zero) when we use it as the radial part of an integrand.
    // So really, the weights *do* add up to one, but we're omitting
    // two points from the grid because we know they'll evaluate to zero.
    for (int i = 1; i <= n; i++) {
        r[i - 1] = (double)i / (n + 1);
        w[i - 1] = 1.0 / (n + 1);
    }
}

void RadialGridMgr::getChebychevRootsKind2(int n, double r[], double w[]) {
    // Chebyshev quadratures of the second kind: Abramowicz and Stegun, page 889, T2
    double piOverNPlusOne = M_PI / (n + 1);
    for (int i = 1; i <= n; i++) {
        double x = cos(i * piOverNPlusOne);
        r[i - 1] = x;
        w[i - 1] = piOverNPlusOne * sqrt(1.0 - x * x);
        // raw weight for 2nd Kind = piOverNPlusOne * sin^2 (i * piOverNPlusOne) = piOverNPlusOne * (1 - cos^2 (i * piOverNPlusOne)) = piOverNPlusOne * (1 - x^2)
        // for unit form, scale weight by /= sqrt(1 - x^2):
        // final weight = piOverNplusOne * sqrt(1 - x^2) = piOverNPlusOne * sin(i * piOverNPlusOne)
    }
}

double RadialGridMgr::maxRowSumNorm(int n, double a[], double b[]) {
    if (n == 1) return std::fabs(a[0]);

    double norm = std::fabs(a[0]) + std::fabs(b[0]);
    for (int i = 1; i < n - 1; i++) norm = fmax(norm, std::fabs(a[i]) + std::fabs(b[i]) + std::fabs(b[i - 1]));
    norm = fmax(norm, std::fabs(a[n - 1]) + std::fabs(b[n - 2]));
    return norm;
}

// This procedure was copied from the `gaussQuad' routine in the
// microfiche attached to Golomb and Welsch's 1965 paper.
// `a' and `b' are inputs; `a' is the diagonal of the matrix and `b' is the superdiagonal (which is the same as the
// subdiagonal since it's a
// symmetric tridiagonal matrix). These values are destroyed as we go along; after the routine runs, `a' will contain
// the eigenvalues of
// the matrix and `b' will be an array of zeroes.
// `q' is the top row of the eigenvector matrix. It corresponds to `w' in the Golub-Welsch paper's microfiche
// implementation.
// Note: This routine expects b[-1] to be a valid memory location, but doesn't
// require that it be initialized.
void RadialGridMgr::GolombWelsch(int n, double a[], double b[], double q[]) {
    double norm = maxRowSumNorm(n, a, b);
    const double eps = ldexp(norm, -52);  // eps = norm * machine epsilon

    // "q" is the top row of the eigenvector matrix.
    memset(q, 0, n * sizeof(double));
    q[0] = 1;
    b[-1] = 0;  // Initialization only matters when n == 1.
    // No need to clear `t'
    double lambda, lambd1, lambd2, rho;
    lambda = lambd1 = lambd2 = rho = norm;
    for (int m = n - 1; m >= 0;) {
        if (std::fabs(b[m - 1]) <= eps) {
            // Golomb and Welsch set t[i] = a[i] and w[i] = muzero*q[i]*q[i] here;
            // I do it elsewhere to avoid an overflow for high-order Laguerre grids.
            rho = fmin(lambd1, lambd2);
            m--;
            continue;
        }

        // Set `k' equal to the largest number below m-1
        // for which b[i] is approximately zero.
        int k = 0;
        for (int i = m - 2; i >= 0 && std::fabs(b[i]) > eps; i--) k = i;

        int m1 = m - 1;
        // Find eigenvalues of lower 2x2 and select accelerating shift
        double b2 = b[m1] * b[m1];
        double det = sqrt((a[m1] - a[m]) * (a[m1] - a[m]) + 4 * b2);
        double aa = a[m1] + a[m];
        lambd2 = 0.5 * (aa + copysign(det, aa));
        lambd1 = (a[m1] * a[m] - b2) / lambd2;
        double eigmax = fmax(lambd1, lambd2);
        if (8 * std::fabs(eigmax - rho) <= std::fabs(eigmax))
            lambda = rho = eigmax;
        else
            rho = eigmax;

        // Transform block from K to M
        double CJ = b[k];
        b[k - 1] = a[k] - lambda;  // This is bad... MEOW: Why is this bad?
        for (int j = k; j <= m1; j++) {
            // Thinking of CJ and b[j-1] as the two
            // legs of a right triangle, `st' and `ct'
            // are the sine and cosine of the corresponding
            // angle.
            const double r = sqrt(CJ * CJ + b[j - 1] * b[j - 1]);  // hypot
            const double st = CJ / r;
            const double ct = b[j - 1] / r;
            b[j - 1] = r;
            CJ = b[j + 1] * st;
            b[j + 1] *= -ct;

            double aj = a[j];
            double f = aj * ct + b[j] * st;
            double Q = b[j] * ct + a[j + 1] * st;
            a[j] = f * ct + Q * st;
            b[j] = f * st - Q * ct;
            a[j + 1] += aj - a[j];

            double qj = q[j];
            q[j] = qj * ct + q[j + 1] * st;
            q[j + 1] = qj * st - q[j + 1] * ct;
        }
        b[k - 1] = 0;
    }
}

void RadialGridMgr::getLegendreRoots(int n, double r[], double w[]) {
    std::vector<double> a(n), bhack(n + 1);
    double *const b = &(bhack.data()[1]);  // Note that b[n-1] is unused.
    for (int i = 0; i < n; i++) {
        a[i] = 0;
        int k = i + 1;  // Easier to read
        b[i] = k / sqrt(4 * k * k - 1);
    }
    GolombWelsch(n, a.data(), b, w);
    for (int i = 0; i < n; i++) {
        const double muzero = 2;  // Value of $\int_{-1}^1\!dx$
        r[i] = a[i];
        w[i] = muzero * w[i] * w[i];
    }
}

void RadialGridMgr::getLaguerreRoots(int n, double r[], double w[]) {
    // In the Algol 60 implementation provided with the original
    // Golub-Welsch paper, the indices of `a' range from 1 to 10
    // and the indices of `b' range from 0 to 10. (Apparently
    // Algol 60 let you do stuff like that.) The element b[0]
    // was used for some scratch work; the actual recurrence
    // coefficients started at b[1].
    //     In C we index all arrays from zero, but the algorithm
    // still needs to be able to temporarily store numbers at
    // location b[-1]. So we create a `bhack' array that includes
    // space for that extra element, and then declare that `b'
    // starts one element forward. That is, b[0] = bhack[1]. Then
    // b[-1] = bhack[0] is a valid memory location.
    std::vector<double> a(n), bhack(n + 1);
    double *const b =
        &(bhack.data()[1]);  // Note that b[n-1] is unused; it's almost enough to make you want to renumber the arrays.
    for (int i = 0; i < n; i++) {
        a[i] = 2 * i + 1;
        b[i] = -(i + 1);
    }

    GolombWelsch(n, a.data(), b, w);
    // The `w' vector right now just contains the first element of the eigenvectors
    // described in the Golomb-Welsch paper. The actual weights are
    //    w[i] = muzero*w[i]*w[i]
    // where muzero = $\int_0^\infty e^{-x}dx$ = 1.
    // But that's not all; we have to multiply by r[i]*r[i] because a radial grid has
    // that extra r^2 factor. Then we multiply by exp(r[i]) to cancel out the exp(-R)
    // weighting that's implicit in Laguerre integration.
    for (int i = 0; i < n; i++) {
        r[i] = a[i];
        double wr = w[i] * r[i];
        if (a[i] < 700) {
            w[i] = wr * wr * exp(r[i]);
        } else {
            // Sometimes exp(r[i]) overflows
            w[i] = exp(r[i] + 2 * log(std::fabs(wr)));
        }
    }
}

void RadialGridMgr::getMultiExpRoots(int n, double r[], double w[]) {
    // The Golub-Welsch paper gives an algorithm to find the recurrence coefficients for a set of orthogonal
    // polynomials corresponding to a sequence of moments. The trouble is that the algorithm doesn't work
    // very well at finite precision when n > 20 or so. So instead we use Mathematica to build a table of
    // the first sixty recurrence coefficients and we just hope that nobody will need more.
    //
    //    TABSIZE = 200;
    //    MultiExpMoment[n_] = Integrate[Log[x]^2 x^n, {x, 0, 1}, Assumptions -> n \[Element] Integers && n > 0];
    //    MM[n_] := Table[MultiExpMoment[i + j], {i, 0, n}, {j, 0, n}]
    //    RR[n_] := CholeskyDecomposition[MM[n]]
    //    rrr = RR[TABSIZE];
    //    r[i_, j_] := rrr[[i + 1]][[j + 1]]
    //    alpha[0] := r[0, 0 + 1]/r[0, 0]
    //    alpha[j_] := r[j, j + 1]/r[j, j] - r[j - 1, j]/r[j - 1, j - 1]
    //    beta[j_] := r[j + 1, j + 1]/r[j, j]
    //    alphas = Table[N[alpha[k], 20], {k, 0, TABSIZE-1}]
    //    betas  = Table[N[beta[k],  20], {k, 0, TABSIZE-1}]
    //
    // It took about eight hours on my computer at home.

    static const int TABSIZE = 200;

    static const double alphas[TABSIZE] = {
        0.12500000000000000000, 0.38851351351351351351, 0.44960948964368078372, 0.47132321389185047379,
        0.48148774770913868638, 0.48705873760139024365, 0.49044203361145280656, 0.49265083085488972674,
        0.49417258087122388631, 0.49526558057420958454, 0.49607714413613981833, 0.49669630457035850025,
        0.49717945800257970778, 0.49756374195292361666, 0.49787442418046546731, 0.49812918259335408341,
        0.49834068656355736350, 0.49851820881381647575, 0.49866866281552123565, 0.49879728838755605699,
        0.49890811555506378579, 0.49900428501941562840, 0.49908827375964365651, 0.49916205656282679982,
        0.49922722347088890609, 0.49928506637923213968, 0.49933664371345619724, 0.49938282930579401245,
        0.49942434973444107069, 0.49946181313698750503, 0.49949573165283489961, 0.49952653905546637198,
        0.49955460471797204425, 0.49958024475825594512, 0.49960373099668141282, 0.49962529820354387485,
        0.49964514999965760947, 0.49966346368876157780, 0.49968039423719853750, 0.49969607756862924927,
        0.49971063330530065599, 0.49972416705964060166, 0.49973677235856090548, 0.49974853226624978471,
        0.49975952075826964222, 0.49976980388958987723, 0.49977944079113528190, 0.49978848452303558133,
        0.49979698280765435559, 0.49980497866137634573, 0.49981251094082633978, 0.49981961481651472565,
        0.49982632218472571572, 0.49983266202668377213, 0.49983866072257312110, 0.49984434232678235177,
        0.49984972880975178292, 0.49985484027097644035, 0.49985969512703087625, 0.49986431027790861533,
        0.49986870125448854734, 0.49987288234953677914, 0.49987686673431207020, 0.49988066656255521461,
        0.49988429306339878658, 0.49988775662452630577, 0.49989106686673315657, 0.49989423271089060465,
        0.49989726243818493241, 0.49990016374439268890, 0.49990294378885751315, 0.49990560923875159649,
        0.49990816630913363906, 0.49991062079925347893, 0.49991297812550004554, 0.49991524335134274171,
        0.49991742121457580286, 0.49991951615213978044, 0.49992153232276333739, 0.49992347362764142095,
        0.49992534372934207600, 0.49992714606911323809, 0.49992888388274242189, 0.49993056021510597195,
        0.49993217793353019090, 0.49993373974007396289, 0.49993524818283124160, 0.49993670566634179099,
        0.49993811446118969937, 0.49993947671286129679, 0.49994079444992707625, 0.49994206959160594749,
        0.49994330395476455037, 0.49994449926039934384, 0.49994565713964469989, 0.49994677913934620859,
        0.49994786672723478926, 0.49994892129673395727, 0.49994994417142967639, 0.49995093660922959613,
        0.49995189980623610290, 0.49995283490035547268, 0.49995374297466347915, 0.49995462506054606195,
        0.49995548214063207563, 0.49995631515153370446, 0.49995712498640882636, 0.49995791249735842648,
        0.49995867849767108643, 0.49995942376392559785, 0.49996014903796185863, 0.49996085502872939919,
        0.49996154241402214651, 0.49996221184210735811, 0.49996286393325604168, 0.49996349928118161142,
        0.49996411845439301669, 0.49996472199746810523, 0.49996531043225255061, 0.49996588425898927586,
        0.49996644395738294079, 0.49996698998760372548, 0.49996752279123433464, 0.49996804279216386415,
        0.49996855039743191073, 0.49996904599802606534, 0.49996952996963570969, 0.49997000267336483125,
        0.49997046445640638361, 0.49997091565268054522, 0.49997135658343906866, 0.49997178755783776410,
        0.49997220887347902288, 0.49997262081692616015, 0.49997302366419123706, 0.49997341768119791428,
        0.49997380312422078677, 0.49997418024030255590, 0.49997454926765030762, 0.49997491043601208420,
        0.49997526396703486182, 0.49997561007460497592, 0.49997594896517197116, 0.49997628083805679209,
        0.49997660588574517397, 0.49997692429416704052, 0.49997723624296266626, 0.49997754190573631518,
        0.49997784145029802487, 0.49997813503889416498, 0.49997842282842736199, 0.49997870497066634700,
        0.49997898161244625096, 0.49997925289585984107, 0.49997951895844016364, 0.49997977993333503197,
        0.49998003594947377278, 0.49998028713172662124, 0.49998053360105713281, 0.49998077547466795927,
        0.49998101286614031721, 0.49998124588556745892, 0.49998147463968243872, 0.49998169923198045172,
        0.49998191976283600684, 0.49998213632961518203, 0.49998234902678319614, 0.49998255794600751933,
        0.49998276317625673254, 0.49998296480389533480, 0.49998316291277468736, 0.49998335758432027351,
        0.49998354889761544350, 0.49998373692948180570, 0.49998392175455641649, 0.49998410344536591380,
        0.49998428207239773182, 0.49998445770416852752, 0.49998463040728994305, 0.49998480024653182188,
        0.49998496728488299080, 0.49998513158360971425, 0.49998529320231192239, 0.49998545219897730920,
        0.49998560863003339243, 0.49998576255039762259, 0.49998591401352562422, 0.49998606307145764844,
        0.49998620977486331230, 0.49998635417308469678, 0.49998649631417787178, 0.49998663624495291346,
        0.49998677401101247623, 0.49998690965678897860, 0.49998704322558045968, 0.49998717475958516027,
        0.49998730429993488016, 0.49998743188672716096, 0.49998755755905634129, 0.49998768135504352954};
    static const double betas[TABSIZE] = {
        0.14632852434517692845, 0.21415281692418648103, 0.23175854175497285572, 0.23895834934512464263,
        0.24260216275101656141, 0.24469971118791922238, 0.24601697895485778619, 0.24689804818183455702,
        0.24751623882089297161, 0.24796659902484316945, 0.24830479793311862837, 0.24856520018151709847,
        0.24876995136133964298, 0.24893384402785856982, 0.24906706412523836200, 0.24917681101791722883,
        0.24926828978783768267, 0.24934533915605897028, 0.24941084029640356638, 0.24946698975587772258,
        0.24951548575808454705, 0.24955765793855310425, 0.24959455932233066346, 0.24962703259914348934,
        0.24965575858804055835, 0.24968129215845310189, 0.24970408918506646524, 0.24972452700576638446,
        0.24974292011245152684, 0.24975953230313842918, 0.24977458617882722540, 0.24978827062800231889,
        0.24980074677170288246, 0.24981215272064288245, 0.24982260740809675534, 0.24983221369819266673,
        0.24984106092202221647, 0.24984922695883951073, 0.24985677995326102164, 0.24986377973943918296,
        0.24987027902798684273, 0.24987632439976453434, 0.24988195714162623846, 0.24988721395220499565,
        0.24989212754032908472, 0.24989672713433620397, 0.24990103891712987482, 0.24990508639909722941,
        0.24990889073882696228, 0.24991247101981312239, 0.24991584448991426906, 0.24991902676918842421,
        0.24992203203078785388, 0.24992487315883148966, 0.24992756188654334578, 0.24993010891742621940,
        0.24993252403181035452, 0.24993481618075993226, 0.24993699356902288341, 0.24993906372846088562,
        0.24994103358318786562, 0.24994290950746987828, 0.24994469737729119265, 0.24994640261636614459,
        0.24994803023727002156, 0.24994958487827181305, 0.24995107083637452441, 0.24995249209700279432,
        0.24995385236072101907, 0.24995515506731661229, 0.24995640341754120015, 0.24995760039276645241,
        0.24995874877278002862, 0.24995985115192005972, 0.24996090995372308717, 0.24996192744423993430,
        0.24996290574415615973, 0.24996384683983817295, 0.24996475259341246958, 0.24996562475197350263,
        0.24996646495600522120, 0.24996727474709208648, 0.24996805557498725155, 0.24996880880409842305,
        0.24996953571944558896, 0.24997023753213919020, 0.24997091538442234470, 0.24997157035431632209,
        0.24997220345990454619, 0.24997281566328691337, 0.24997340787423310378, 0.24997398095356078730,
        0.24997453571626214513, 0.24997507293439990865, 0.24997559333979212929, 0.24997609762650310954,
        0.24997658645315632461, 0.24997706044508372437, 0.24997752019632451013, 0.24997796627148531344,
        0.24997839920747265152, 0.24997881951510758335, 0.24997922768063163151, 0.24997962416711225755,
        0.24998000941575547471, 0.24998038384713254393, 0.24998074786232711983, 0.24998110184400868768,
        0.24998144615743765430, 0.24998178115140702060, 0.24998210715912516791, 0.24998242449904392843,
        0.24998273347563578156, 0.24998303438012371643, 0.24998332749116702662, 0.24998361307550605155,
        0.24998389138856864909, 0.24998416267504097317, 0.24998442716940493721, 0.24998468509644456696,
        0.24998493667172328370, 0.24998518210203400934, 0.24998542158582384780, 0.24998565531359497044,
        0.24998588346828321708, 0.24998610622561581715, 0.24998632375444953650, 0.24998653621709046427,
        0.24998674376959657049, 0.24998694656206408672, 0.24998714473889869095, 0.24998733843907241107,
        0.24998752779636709997, 0.24998771293960527840, 0.24998789399286908921, 0.24998807107570805718,
        0.24998824430333630416, 0.24998841378681982633, 0.24998857963325440195, 0.24998874194593466146,
        0.24998890082451481802, 0.24998905636516152525, 0.24998920866069929993, 0.24998935780074891988,
        0.24998950387185918226, 0.24998964695763238382, 0.24998978713884386255, 0.24998992449355591981,
        0.24999005909722642278, 0.24999019102281236928, 0.24999032034086868005, 0.24999044711964246846,
        0.24999057142516302240, 0.24999069332132772004, 0.24999081286998408785, 0.24999093013100819784,
        0.24999104516237958911, 0.24999115802025288909, 0.24999126875902629923, 0.24999137743140710120,
        0.24999148408847433081, 0.24999158877973875868, 0.24999169155320030912, 0.24999179245540304151,
        0.24999189153148781176, 0.24999198882524272490, 0.24999208437915148423, 0.24999217823443973649,
        0.24999227043111950752, 0.24999236100803181776, 0.24999245000288756220, 0.24999253745230673530,
        0.24999262339185607676, 0.24999270785608521054, 0.24999279087856134563, 0.24999287249190260357,
        0.24999295272781003443, 0.24999303161709838007, 0.24999310918972564021, 0.24999318547482149432,
        0.24999326050071462966, 0.24999333429495902334, 0.24999340688435922383, 0.24999347829499467526,
        0.24999354855224312574, 0.24999361768080315876, 0.24999368570471588522, 0.24999375264738583149,
        0.24999381853160105738, 0.24999388337955253634, 0.24999394721285282867, 0.24999401005255407695,
        0.24999407191916535180, 0.24999413283266937449, 0.24999419281253864199, 0.24999425187775097866,
        0.24999431004680453772, 0.24999436733773227478, 0.24999442376811591435, 0.24999447935509942976};

    if (n > TABSIZE) throw PSIEXCEPTION("Psi4 does not support MultiExp radial grids for n > 200.");

    std::vector<double> a(n), bhack(n + 1);
    double *const b = &(bhack.data()[1]);  // Note that b[n-1] is unused.
    for (int i = 0; i < n; i++) {
        a[i] = alphas[i];
        b[i] = betas[i];
    }
    GolombWelsch(n, a.data(), b, w);
    for (int i = 0; i < n; i++) {
        const double muzero = 2;  // Value of $\int_0^1(\ln x)^2dx$
        r[i] = a[i];
        w[i] = muzero * w[i] * w[i];
    }
}

// The `getRoots' function finds the roots and weights on a "nice" interval, usually [0,1] or [-1,1].
// Then `rFn' maps the nice interval to [0, \infty)
// `drdxFn' is the derivative of rFn and is used to adjust the weights.
// clang-format off
std::map<std::string, RadialGridMgr::SchemeTable> RadialGridMgr::radialschemes = {
    {"LAGUERRE", {getLaguerreRoots,       nullptr,       nullptr}},   // nullptrs mean we skip the [0,\infty) correction
    {"MULTIEXP", {getMultiExpRoots,       multiexp_r, multiexp_dr}},
    {"AHLRICHS", {getChebychevRootsKind2, ahlrichs_r, ahlrichs_dr}},  // Also called "Treutler" or "Treutler-Ahlrichs"
    {"TREUTLER", {getChebychevRootsKind2, ahlrichs_r, ahlrichs_dr}},
    {"BECKE",    {getChebychevRootsKind2, becke_r,    becke_dr}},
    {"MURA",     {getTrapezoidalRoots,    mura5_r,    mura5_dr}},     // Also called "Knowles" or "Mura-Knowles". Molpro calls this "LOG"
    {"MURA7",    {getTrapezoidalRoots,    mura7_r,    mura7_dr}},     // This is a hack.
    {"EM",       {getTrapezoidalRoots,    em_r,       em_dr}},        // "Euler-MacLaurin", also called "Handy"
};
// clang-format on

std::string RadialGridMgr::MuraKnowlesHack(const std::string &scheme, int Z) {
    // Darn you, Mura-Knowles...
    if (scheme == "MURA" && muraKnowlesAlphaIsReallySeven(Z))
        return "MURA7";
    else
        return scheme;
}

void RadialGridMgr::validateScheme(const std::string &schemeName) {
    // Redundant for usual Options path, check here for DFTGrid.build() API path before omp makeRadialGrid.
    if (radialschemes.contains(schemeName)) return;
    outfile->Printf("Unrecognized radial scheme %s! Registered schemes are:", schemeName.c_str());
    for (const auto &kv : radialschemes) outfile->Printf(" %s", kv.first.c_str());
    outfile->Printf("\n");
    throw PSIEXCEPTION("Unrecognized radial scheme!");
}

void RadialGridMgr::makeRadialGrid(int n, const std::string &schemeName, double r[], double w[], double Rparam) {
    // Get the polynomial roots in the "nice" interval.
    //   .at() throws std::out_of_range on an unregistered scheme in every build
    radialschemes.at(schemeName).getRoots(n, r, w);

    // These are function pointers
    double (*rFn)(double) = radialschemes.at(schemeName).rFn;
    double (*drdxFn)(double) = radialschemes.at(schemeName).drdxFn;
    // So now `r' and `w' store the roots of some nice orthogonal basis.
    // Then we convert to spherical.
    if (rFn != nullptr) {  // LaguerreRoots has its own implementation of this that avoids overflow issues.
        for (int i = 0; i < n; i++) {
            double old_x = r[i];
            r[i] = rFn(old_x);
            w[i] = w[i] * drdxFn(old_x) * r[i] * r[i];
        }
    }
    // Do this for ALL grids, including LaguerreRoots:
    double Rparam3 = Rparam * Rparam * Rparam;
    for (int i = 0; i < n; i++) {
        r[i] *= Rparam;
        w[i] *= Rparam3;
    }
}

  /**
   * @brief Report which direction a radial grid runs, and check that it is strictly monotonic.
   *
   * Radial schemes don't agree on point order: TREUTLER and MULTIEXP put the outermost shell first, while
   * BECKE, EM and MURA put the innermost shell first. Each scheme maps sorted roots through a monotonic
   * function, so a valid grid always runs in one direction. Callers that assign angular grids by position
   * (named-grid partitions, region pruning) use this to read the direction from the radii themselves
   * instead of assuming one per scheme.
   *
   * @param n  Number of radial points: the length of @p r.
   * @param r  Radii as produced by makeRadialGrid(), in its native order (any units; only order is used).
   * @return   true if @p r is strictly decreasing (outermost shell first); false if strictly increasing
   *           (innermost shell first). Also false when n <= 1, where the direction is meaningless.
   * @throws PSIEXCEPTION if @p r is not strictly monotonic, including repeated radii or NaN, which
   *         means a radial scheme is broken.
   */
bool RadialGridMgr::isOutermostFirst(int n, const double r[]) {
    const bool desc = n > 1 && r[0] > r[n - 1];
    for (int i = 1; i < n; i++) {
        if (desc ? !(r[i] < r[i - 1]) : !(r[i] > r[i - 1]))
            throw PSIEXCEPTION("RadialGridMgr: radial grid points are not strictly monotonic.");
    }
    return desc;
}

// StandardGridMgr is used to build the SG-0 and SG-1 grids.
class StandardGridMgr {
   private:
    struct PruneGroup {
        short npts;
        short nreps;
    };
    struct PruneSpec {
        const PruneGroup *group;
        short nrad;     // Number of points for the radial grid
        short npts;     // Total number of points at all
        double rparam;  // Oftentimes the Bragg-Slater radius of the atom
    };

    static void makeCubatureGridFromPruneSpec(PruneSpec const &spec, const std::string &radscheme, MassPoint *grid_out);
    static void Initialize_SG0();
    static void Initialize_SG1();

    static const MassPoint *SG0_grids_[18];
    static int SG0_sizes_[18];

    static const MassPoint *SG1_grids_[19];
    static int SG1_sizes_[19];

   public:
    static void Initialize();
    static void ReleaseMemory();
    static int WhichGrid(const char *name);
    static int GetSG0size(int Z);
    static int GetSG1size(int Z);
    static const MassPoint *GetSG0grid(int Z);
    static const MassPoint *GetSG1grid(int Z);
};

// The MagicInitializer calls various initialization routines at program startup
static class MagicInitializer2 {
   public:
    MagicInitializer2() { StandardGridMgr::Initialize(); }
    ~MagicInitializer2() { StandardGridMgr::ReleaseMemory(); }
} s_magic2;

const MassPoint *StandardGridMgr::SG0_grids_[18];
int StandardGridMgr::SG0_sizes_[18];
const MassPoint *StandardGridMgr::SG1_grids_[19];
int StandardGridMgr::SG1_sizes_[19];

int StandardGridMgr::WhichGrid(const char *name) {
    if (strcmp(name, "") == 0) return -1;
    if (strcmp(name, "SG0") == 0) return 0;
    if (strcmp(name, "SG1") == 0) return 1;
    outfile->Printf("Unrecognized named grid %s!\n", name);
    throw PSIEXCEPTION("Unrecognized named grid!");
}

int StandardGridMgr::GetSG0size(int Z) {
    if ((size_t)Z >= sizeof(SG0_sizes_) / sizeof(SG0_sizes_[0]) || SG0_sizes_[Z] == 0) {
        outfile->Printf("There is no SG-0 grid defined for atomic number %d!\n", Z);
        throw PSIEXCEPTION("There is no SG-0 grid defined for the requested atomic number!");
    }
    return SG0_sizes_[Z];
}

int StandardGridMgr::GetSG1size(int Z) {
    if ((size_t)Z >= sizeof(SG1_sizes_) / sizeof(SG1_sizes_[0]) || SG1_sizes_[Z] == 0) {
        outfile->Printf("There is no SG-1 grid defined for atomic number %d!\n", Z);
        throw PSIEXCEPTION("There is no SG-1 grid defined for the requested atomic number!");
    }
    return SG1_sizes_[Z];
}

const MassPoint *StandardGridMgr::GetSG0grid(int Z) {
    if ((size_t)Z >= sizeof(SG0_grids_) / sizeof(SG0_grids_[0]) || SG0_grids_[Z] == 0) {
        outfile->Printf("There is no SG-0 grid defined for atomic number %d!\n", Z);
        throw PSIEXCEPTION("There is no SG-0 grid defined for the requested atomic number!");
    }
    return SG0_grids_[Z];
}
const MassPoint *StandardGridMgr::GetSG1grid(int Z) {
    if ((size_t)Z >= sizeof(SG1_grids_) / sizeof(SG1_grids_[0]) || SG1_grids_[Z] == 0) {
        outfile->Printf("There is no SG-1 grid defined for atomic number %d!\n", Z);
        throw PSIEXCEPTION("There is no SG-1 grid defined for the requested atomic number!");
    }
    return SG1_grids_[Z];
}

void StandardGridMgr::makeCubatureGridFromPruneSpec(PruneSpec const &spec, const std::string &radscheme,
                                                    MassPoint *grid_out) {
    std::vector<double> r(spec.nrad), wr(spec.nrad);
    RadialGridMgr::makeRadialGrid(spec.nrad, radscheme, r.data(), wr.data(), spec.rparam);

    // The PruneGroup tables (SG-0: Chien & Gill Table 1; SG-1: Gill, Johnson & Pople) list angular
    // point counts from the nucleus outward, but radial schemes don't agree on ordering: e.g., MultiExp
    // (r = -ln x) yields decreasing r while Euler-Maclaurin yields increasing r. Put the radii in
    // ascending order so that the first group always lands on the innermost shells.
    if (RadialGridMgr::isOutermostFirst(spec.nrad, r.data())) {
        std::reverse(r.begin(), r.end());
        std::reverse(wr.begin(), wr.end());
    }
#ifdef USING_BrianQC
    if (brianStoreGridDataInto != nullptr) {
        int groupCount = 0;
        for (groupCount = 0; spec.group[groupCount].npts != 0; groupCount++) {
        }

        brianStoreGridDataInto->resize(groupCount);
    }
#endif

    int k_grid = 0;  // Will index into `grid'.
    int k_rad = 0;   // Will index into `r' and `wr'
    for (int i_grp = 0; spec.group[i_grp].npts != 0; i_grp++) {
        int numAngPoints = spec.group[i_grp].npts;
        const MassPoint *anggrid = LebedevGridMgr::findGridByNPoints(numAngPoints);
#ifdef USING_BrianQC
        if (brianStoreGridDataInto != nullptr) {
            (*brianStoreGridDataInto)[i_grp].radialPoints.resize(spec.group[i_grp].nreps);
            for (int i_rep = 0; i_rep < spec.group[i_grp].nreps; i_rep++) {
                (*brianStoreGridDataInto)[i_grp].radialPoints[i_rep] = {r[k_rad + i_rep], wr[k_rad + i_rep]};
            }

            (*brianStoreGridDataInto)[i_grp].angularPoints.resize(numAngPoints);
            for (int i_ang = 0; i_ang < numAngPoints; i_ang++) {
                // we compensate for an extra factor of 4*pi in Psi4's angular grid generation
                (*brianStoreGridDataInto)[i_grp].angularPoints[i_ang] = {
                    anggrid[i_ang].x, anggrid[i_ang].y, anggrid[i_ang].z, anggrid[i_ang].w / (4.0 * M_PI)};
            }
        }
#endif

        // Iterate over repetitions within the group
        for (int i_rep = 0; i_rep < spec.group[i_grp].nreps; i_rep++) {
            // Iterate over angular points...
            for (int i_ang = 0; i_ang < numAngPoints; i_ang++) {
                grid_out[k_grid].x = r[k_rad] * anggrid[i_ang].x;
                grid_out[k_grid].y = r[k_rad] * anggrid[i_ang].y;
                grid_out[k_grid].z = r[k_rad] * anggrid[i_ang].z;
                grid_out[k_grid].w = wr[k_rad] * anggrid[i_ang].w;
                k_grid++;
            }
            k_rad++;  // Go out to the next radial point.
        }
    }
    assert(spec.nrad == k_rad);
    assert(spec.npts == k_grid);
}

void StandardGridMgr::Initialize() {
    Initialize_SG0();
    Initialize_SG1();
}
void StandardGridMgr::ReleaseMemory() {
    for (size_t i = 0; i < sizeof(SG0_grids_) / sizeof(SG0_grids_[0]); i++)
        if (SG0_grids_[i]) {
            free((void *)SG0_grids_[i]);
            SG0_grids_[i] = nullptr;
        }
    for (size_t i = 0; i < sizeof(SG1_grids_) / sizeof(SG1_grids_[0]); i++)
        if (SG1_grids_[i]) {
            free((void *)SG1_grids_[i]);
            SG1_grids_[i] = nullptr;
        }
}

void StandardGridMgr::Initialize_SG0() {
    // See S. Chien and P. Gill,  J. Comput. Chem. 27 (2006) 730-739.
    // This is Table 1 from that paper, with {0,0} terminators at the end of each row.
    //
    // We need an 18-point rule; this is not a Lebedev rule, but we
    // borrow it from Abramowitz & Stegun, p. 894 (the 5th-degree rule).
    static const PruneGroup H__grp[] = {{6, 6},   {18, 3}, {26, 1}, {38, 1}, {74, 1}, {110, 1},
                                        {146, 6}, {86, 1}, {50, 1}, {38, 1}, {18, 1}, {0, 0}};
    static const PruneGroup Li_grp[] = {{6, 6},   {18, 3}, {26, 1}, {38, 1}, {74, 1}, {110, 1},
                                        {146, 6}, {86, 1}, {50, 1}, {38, 1}, {18, 1}, {0, 0}};
    static const PruneGroup Be_grp[] = {{6, 4},   {18, 2}, {26, 1}, {38, 2}, {74, 1}, {86, 1}, {110, 2},
                                        {146, 5}, {50, 1}, {38, 1}, {18, 1}, {6, 2},  {0, 0}};
    static const PruneGroup B__grp[] = {{6, 4}, {26, 4}, {38, 3}, {86, 3}, {146, 6}, {38, 1}, {6, 2}, {0, 0}};
    static const PruneGroup C__grp[] = {{6, 6},   {18, 2},  {26, 1},  {38, 2}, {50, 2}, {86, 1}, {110, 1},
                                        {146, 1}, {170, 2}, {146, 2}, {86, 1}, {38, 1}, {18, 1}, {0, 0}};
    static const PruneGroup N__grp[] = {{6, 6},   {18, 3},  {26, 1}, {38, 2}, {74, 2}, {110, 1},
                                        {170, 2}, {146, 3}, {86, 1}, {50, 2}, {0, 0}};
    static const PruneGroup O__grp[] = {{6, 5},   {18, 1}, {26, 2}, {38, 1}, {50, 4}, {86, 1},
                                        {110, 5}, {86, 1}, {50, 1}, {38, 1}, {6, 1},  {0, 0}};
    static const PruneGroup F__grp[] = {{6, 4},   {38, 2}, {50, 4}, {74, 2}, {110, 2}, {146, 2},
                                        {110, 2}, {86, 3}, {50, 1}, {6, 1},  {0, 0}};
    static const PruneGroup Na_grp[] = {{6, 6}, {18, 2}, {26, 3}, {38, 1}, {50, 2}, {110, 8}, {74, 2}, {6, 2}, {0, 0}};
    static const PruneGroup Mg_grp[] = {{6, 5},   {18, 2},  {26, 2}, {38, 2}, {50, 2}, {74, 1}, {110, 2},
                                        {146, 4}, {110, 1}, {86, 1}, {38, 2}, {18, 1}, {6, 1},  {0, 0}};
    static const PruneGroup Al_grp[] = {{6, 6},   {18, 2},  {26, 1}, {38, 2}, {50, 2}, {74, 1}, {86, 1}, {146, 2},
                                        {170, 2}, {110, 2}, {86, 1}, {74, 1}, {26, 1}, {18, 1}, {6, 1},  {0, 0}};
    static const PruneGroup Si_grp[] = {{6, 5},   {18, 4},  {38, 4}, {50, 3}, {74, 1}, {110, 2},
                                        {146, 1}, {170, 3}, {86, 1}, {50, 1}, {6, 1},  {0, 0}};
    static const PruneGroup P__grp[] = {{6, 5},   {18, 4},  {38, 4}, {50, 3}, {74, 1}, {110, 2},
                                        {146, 1}, {170, 3}, {86, 1}, {50, 1}, {6, 1},  {0, 0}};
    static const PruneGroup S__grp[] = {{6, 4},   {18, 1},  {26, 8},  {38, 2}, {50, 1}, {74, 2}, {110, 1},
                                        {170, 3}, {146, 1}, {110, 1}, {50, 1}, {6, 1},  {0, 0}};
    static const PruneGroup Cl_grp[] = {{6, 4},   {18, 7},  {26, 2},  {38, 2}, {50, 1}, {74, 1}, {110, 2},
                                        {170, 3}, {146, 1}, {110, 1}, {86, 1}, {6, 1},  {0, 0}};

    // clang-format off
    PruneSpec SG0specs[18] = {
        {nullptr,  0,    0,    0},
        {H__grp,  23, 1406, 1.30},
        {nullptr,  0,    0,    0},
        {Li_grp,  23, 1406, 1.95},
        {Be_grp,  23, 1390, 2.20},
        {B__grp,  23, 1426, 1.45},
        {C__grp,  23, 1390, 1.20},
        {N__grp,  23, 1414, 1.10},
        {O__grp,  23, 1154, 1.10},
        {F__grp,  23, 1494, 1.20},
        {nullptr,  0,    0,    0},
        {Na_grp,  26, 1328, 2.30},
        {Mg_grp,  26, 1468, 2.20},  // Warning: The original paper has 1492 points instead of 1468...
        {Al_grp,  26, 1496, 2.10},
        {Si_grp,  26, 1496, 1.30},
        {P__grp,  26, 1496, 1.30},
        {S__grp,  26, 1456, 1.10},
        {Cl_grp,  26, 1480, 1.45}};
    // clang-format on

#ifdef USING_BrianQC
    if (brianEnableDFT) {
        brianStandardGrids[0].resize(18);
    }
#endif

    for (int Z = 0; Z < 18; Z++) {
        if (SG0specs[Z].rparam == 0) {
            SG0_grids_[Z] = nullptr;
            SG0_sizes_[Z] = 0;
        } else {
#ifdef USING_BrianQC
            if (brianEnableDFT) {
                brianStoreGridDataInto = &(brianStandardGrids[0][Z]);
            }
#endif
            MassPoint *grid = (MassPoint *)malloc(SG0specs[Z].npts * sizeof(MassPoint));
            makeCubatureGridFromPruneSpec(SG0specs[Z], "MULTIEXP", grid);
            SG0_grids_[Z] = grid;
            SG0_sizes_[Z] = SG0specs[Z].npts;
#ifdef USING_BrianQC
            if (brianEnableDFT) {
                brianStoreGridDataInto = nullptr;
            }
#endif
        }
    }
}

void StandardGridMgr::Initialize_SG1() {
    // SG-1 is supposedly defined in "A Standard Grid for Density Functional Calcuations"
    // [P.M.W. Gill, B.G. Johnson, J.A. Pople, Chem. Phys. Letters 209 (1993) 506-512]
    //
    // A literal reading of the paper would furnish a different list of angular point
    // counts for each atom because the atomic radius (from Table 1 of that paper) needs
    // to be multiplied by the alphas in Table 4 to figure out where the cutoffs are
    // between each group. But if we read [Chien and Gill, J. Comput. Chem. 27 (2006) 730-739)]
    // which makes reference to SG-1 while defining SG-0, or alternatively compare results with
    // QChem, we find that all the atoms on the same row of the periodic table have the same SG-1 grid.
    //
    // We aim for compatibility with QChem.
    //
    // The paper also doesn't provide any guidance on how to handle the elements after Argon.

    // These radii are taken from Table 1 of Gill, Johnson, and Pople.
    // clang-format off
    static const double SG1radii[] = {
        0,
        1.0000,                                                     0.5882,
        3.0769, 2.0513,     1.5385, 1.2308, 1.0256, 0.8791, 0.7692, 0.6838,
        4.0909, 3.1579,     2.5714, 2.1687, 1.8750, 1.6514, 1.4754, 1.3333};
    // clang-format on

    // These anglular point counts were selected for compatibility with Q-Chem.
    static const PruneGroup row1spec[] = {{6, 16}, {38, 5}, {86, 4}, {194, 9}, {86, 16}, {0, 0}};  // H and He
    static const PruneGroup row2spec[] = {{6, 14}, {38, 7}, {86, 3}, {194, 9}, {86, 17}, {0, 0}};  // Li to Ne
    static const PruneGroup row3spec[] = {{6, 12}, {38, 7}, {86, 5}, {194, 7}, {86, 19}, {0, 0}};  // Na to Ar
    static const PruneGroup row4spec[] = {{38, 12}, {194, 38}, {0, 0}};  // Everything after Argon

    // rows[Z] tells you on which row of the periodic table you can find element Z.
    // clang-format off
    static const short rows[] = {
        0,
        1,                      1,
        2, 2,    2, 2, 2, 2, 2, 2,
        3, 3,    3, 3, 3, 3, 3, 3,
    };
    // clang-format on

    static const PruneSpec SG1specs[] = {
        {row1spec, 50, 3752, 0}, {row2spec, 50, 3816, 0}, {row3spec, 50, 3760, 0}, {row4spec, 50, 7828, 0}};

#ifdef USING_BrianQC
    if (brianEnableDFT) {
        brianStandardGrids[1].resize(19);
    }
#endif

    for (int Z = 1; Z <= 18; Z++) {
#ifdef USING_BrianQC
        if (brianEnableDFT) {
            brianStoreGridDataInto = &(brianStandardGrids[1][Z]);
        }
#endif
        int whichRow = rows[Z];  // Which row of the periodic table are we looking at?
        PruneSpec spec = SG1specs[whichRow - 1];
        spec.rparam = SG1radii[Z];
        // Make the grid
        MassPoint *grid = (MassPoint *)malloc(spec.npts * sizeof(MassPoint));
        makeCubatureGridFromPruneSpec(spec, "EM", grid);
        SG1_grids_[Z] = grid;
        SG1_sizes_[Z] = spec.npts;
#ifdef USING_BrianQC
        if (brianEnableDFT) {
            brianStoreGridDataInto = nullptr;
        }
#endif
    }
}

class NuclearWeightMgr {
    enum NuclearSchemes { NAIVE, BECKE, TREUTLER, STRATMANN, SBECKE };  // Must match the nuclearschemenames array!
    static const char *nuclearschemenames[];

    //// These are the member variables
    enum NuclearSchemes scheme_;
    std::shared_ptr<Molecule> molecule_;
    double **inv_dist_;
    double **amatrix_;
    ////

    // Reusable per-point scratch for the weight derivative routines. A
    // NuclearWeightMgr is constructed locally per grid block per thread (see
    // MolecularGrid::compute_weight_{gradient,hessian}), so these mutable
    // buffers are never shared between threads. Hoisting them here avoids
    // reallocating O(natom^2)/O(natom^2 * 9) storage on every grid point.
    mutable std::vector<double> s_dist_;
    mutable std::vector<std::array<double, 3>> s_u_;
    mutable std::vector<double> s_sval_, s_schain_, s_s2chain_, s_muval_;
    mutable std::vector<char> s_clipped_;
    mutable std::vector<double> s_prod_, s_prodnz_;
    mutable std::vector<int> s_nzero_, s_jzero0_, s_jzero1_;
    mutable std::vector<double> s_g0_, s_g1_, s_g2_, s_g3_;  // (3 natom) accumulators
    mutable std::vector<double> s_H0_, s_H1_, s_H2_;         // (3 natom)^2, Hessian only
    /// Lazily size the scratch buffers to the current molecule (idempotent).
    void ensure_scratch(bool need_hess) const;

    inline double distToAtom(MassPoint mp, int A) const {
        return sqrt((mp.x - molecule_->x(A)) * (mp.x - molecule_->x(A)) +
                    (mp.y - molecule_->y(A)) * (mp.y - molecule_->y(A)) +
                    (mp.z - molecule_->z(A)) * (mp.z - molecule_->z(A)));
    }

    static double BeckeMu(double ri, double rj, double inv_rij);
    static double SmoothBeckeMu(double ri, double rj, double inv_rij);
    static double BeckeStepFunction(double x);
    static double StratmannStepFunction(double mu);

    // Becke says u = (chi-1)/(chi+1), a = u/(u^2-1), then clip so that |a| <= 1/2.
    // We can save a step and find `a' directly from chi.
    static inline double getAfromChi(double chi) {
        double a = (1 - chi * chi) / (4 * chi);
        return (a < -0.5) ? -0.5 : (a > 0.5) ? 0.5 : a;
    }

   public:
    static int WhichScheme(const char *schemename);
    static const char *SchemeName(int which) { return nuclearschemenames[which]; }

    NuclearWeightMgr(std::shared_ptr<Molecule> mol, int scheme);
    ~NuclearWeightMgr();
    double GetStratmannCutoff(int A) const;
    double computeNuclearWeight(MassPoint mp, int A, double stratmannCutoff) const;
    /// Nuclear-position gradient of the partition weight P_A at FIXED grid
    /// point: fills grad (3 natom, xyz fastest) with dP_A/dR_C and returns
    /// P_A. The riding term of a point attached to its parent atom is the
    /// caller's business (translational closure).
    double computeNuclearWeightGradient(MassPoint mp, int A, double stratmannCutoff, double* grad) const;
    double computeNuclearWeightHessian(MassPoint mp, int A, double stratmannCutoff, double* grad,
                                       double* hess) const;
};

const char *NuclearWeightMgr::nuclearschemenames[] = {"NAIVE", "BECKE", "TREUTLER", "STRATMANN",
                                                      "SBECKE"};  // Must match `enum NuclearSchemes' !

NuclearWeightMgr::NuclearWeightMgr(std::shared_ptr<Molecule> mol, int scheme) {
    int natom = mol->natom();
    scheme_ = (enum NuclearSchemes)scheme;
    molecule_ = mol;
    inv_dist_ = block_matrix(natom, natom);
    amatrix_ = block_matrix(natom, natom);

    // inv_dist[A][B] = 1/(distance between atoms A and B)
    for (int A = 0; A < natom; A++) {
        for (int B = 0; B < A; B++) {
            inv_dist_[A][B] = 1.0 / mol->xyz(A).distance(mol->xyz(B));  // Ewww...
            inv_dist_[B][A] = inv_dist_[A][B];
        }
        inv_dist_[A][A] = NAN;  // For determinacy
    }

    if (scheme == NAIVE || scheme == STRATMANN) {
        for (int i = 0; i < natom; i++)
            for (int j = 0; j < natom; j++) amatrix_[i][j] = 0;
    } else if (scheme == BECKE || scheme == TREUTLER || scheme == SBECKE) {
        for (int i = 0; i < natom; i++) {
            for (int j = 0; j < i; j++) {
                double rad_ratio = GetBSRadius(mol->true_atomic_number(i)) / GetBSRadius(mol->true_atomic_number(j));
                double chi = (scheme == BECKE || scheme == SBECKE) ? rad_ratio : sqrt(rad_ratio);
                double a = getAfromChi(chi);
                amatrix_[i][j] = a;
                amatrix_[j][i] = -a;
            }
            amatrix_[i][i] = 0;  // For determinacy
        }
    } else {
        throw PSIEXCEPTION("Unrecognized weighting scheme!");
    }
}

NuclearWeightMgr::~NuclearWeightMgr() {
    free_block(inv_dist_);
    free_block(amatrix_);
}
int NuclearWeightMgr::WhichScheme(const char *schemename) {
    for (size_t i = 0; i < sizeof(nuclearschemenames) / sizeof(nuclearschemenames[0]); i++)
        if (strcmp(nuclearschemenames[i], schemename) == 0) return i;
    outfile->Printf("Unrecognized nuclear scheme %s!\n", schemename);
    throw PSIEXCEPTION("Unrecognized nuclear scheme!");
}

// See Becke, J. Chem. Phys. 88 (1988) 2547-2553 (standard mu)
double NuclearWeightMgr::BeckeMu(double ri, double rj, double inv_rij) { return (ri - rj) * inv_rij; }

// smoother Becke (SBECKE) integration after Ochsenfeld J. Chem. Phys. 149, 204111 (2018); doi: 10.1063/1.5049435
double NuclearWeightMgr::SmoothBeckeMu(double ri, double rj, double inv_rij) {
    static double RCut = 5.0;
    static double invRCut = 1.0 / RCut;
    double mu = (ri - rj) * std::max(inv_rij, invRCut);
    if (mu <= -1.0) {
        return -1.0;
    } else if (mu >= 1.0) {
        return 1.0;
    } else {
        return mu;
    }
}

// See Becke, J. Chem. Phys. 88 (1988) 2547-2553
double NuclearWeightMgr::BeckeStepFunction(double x) {
    double px = x * (3 - x * x) / 2;
    double ppx = px * (3 - px * px) / 2;
    double pppx = ppx * (3 - ppx * ppx) / 2;  // Same as f(x)
    return (1 - pppx) / 2;
}

// See R. E. Stratmann, G. E. Scuseria, and M. J. Frisch, Chem. Phys. Letters 257 (1996) 213-223
// Note that we often plug `nu' into this step function, not `mu.'
double NuclearWeightMgr::StratmannStepFunction(double mu) {
    const double a = 0.64;
    if (mu < -a) return 1;  // We are much closer to atom i than to atom j.
    if (mu > a) return 0;   // We are very far from atom i.
    double x = mu / a;
    double x2 = x * x;
    double z = x * (35 + x2 * (-35 + x2 * (21 + x2 * -5))) / 16;
    return (1 - z) / 2;  // We are a medium distance from atom i.
}

// If the distance between a grid point and its parent atom is less than the number
// returned by `stratmannCutoff', then the stratmann weighting scheme will assign a
// weight of 1 to this grid point and we can skip a lot of crazy calculations.
double NuclearWeightMgr::GetStratmannCutoff(int A) const {
    if (scheme_ != STRATMANN) return 0;
    double maxInvDist = 0;
    double maxAMatrixEntry = 0;
    int natom = molecule_->natom();
    for (int B = 0; B < natom; B++) {
        if (B != A && inv_dist_[A][B] > maxInvDist) maxInvDist = inv_dist_[A][B];
        if (B != A && amatrix_[A][B] > maxAMatrixEntry) maxAMatrixEntry = amatrix_[A][B];
    }
    // `distToNearestAtom' is the distance to the atom nearest A.
    double distToNearestAtom = 1 / maxInvDist;

    // Section 4 ("Screening Weights") of
    //    R. E. Stratmann, G. E. Scuseria, and M. J. Frisch, Chem. Phys. Letters 257 (1996) 213-223
    // provides a simple test we can run to see if the weight is going to come out to one; running
    // this test lets us sometimes skip the nasty n^2 loop below.
    //     His test doesn't take `nu' into account. The problematic step is with the reasoning that
    // even if our reasoning works for the .
    //
    // Lemma 1: Let `N' be the atom closest to the parent atom A. Then if
    //    dist(grid point G, atom A) <= (1-K)/2 * dist(atom A, atom N)
    // then for *all* atoms B, we have:
    //    mu(A, B) <= K
    // So we can bound `mu' by locating our closest atom.
    //
    //
    // Fact: If s == 1 for the nearest non-parent atom, then ...
    // If we can show that s == 1 for the nearest non-parent atom, then
    //
    // The cutoff is that if nu < -0.64, then s == 1
    //
    // Solving     nu = mu + aij*(1-mu*mu) == -0.64
    // gives:
    //     mu = {1 \pm \sqrt{4a^2-4a\nu+1}  \over  2a}
    // Now since abs(a) <= 0.5, abs(2a) <= 1, so the denominator
    // always increases the absolute value of the numerator. Since \mu is
    // constrained to remain between 1 and -1, the (1 + sqrt(stuff))/2a solution
    // is always out of reach. (If mu were larger than that,
    // always
    //   whe
    // mu = 1+(-1\pm sqrt(1+4*a*(nu-1)))/(2*a)
    // If
    double aij = maxAMatrixEntry;
    double mucutoff = (aij == 0)          ? -0.64  // Then nu = mu, so to get nu < -0.64 we need mu < -0.64
                      : (aij >= 1 / 6.56) ? -1     // If aij > 1/6.56 = 1/(4*(1+0.64)), then there's no solution.
                      : (aij > 0)         ? (1 - sqrt(4 * aij * (aij + 0.64) + 1)) / (2 * aij)
                                          : (1 + sqrt(4 * aij * (aij + 0.64) + 1)) / (2 * aij)  // aij < 0
        ;

    return distToNearestAtom * (1 + mucutoff) / 2;
}

double NuclearWeightMgr::computeNuclearWeight(MassPoint mp, int A, double stratmannCutoff) const {
    // Stratmann's step function gives us this handy check
    if (scheme_ == STRATMANN && distToAtom(mp, A) <= stratmannCutoff) return 1;

    int natom = molecule_->natom();
    // Find the distance from point mp to each atom in the molecule.
    std::vector<double> dist(natom);
    for (int l = 0; l < natom; l++) dist[l] = distToAtom(mp, l);

    double (*stepFunction)(double) = (scheme_ == STRATMANN) ? StratmannStepFunction : BeckeStepFunction;
    double (*muFunction)(double, double, double) = (scheme_ == SBECKE) ? SmoothBeckeMu : BeckeMu;

    double numerator = NAN;
    double denominator = 0;
    for (int i = 0; i < natom; i++) {
        double prod = 1;
        for (int j = 0; j < natom; j++) {
            if (i == j) continue;
            // if ( dist[j] >= (dist[i]+RCut) ) continue; // sugested cutoff
            double mu = muFunction(dist[i], dist[j], inv_dist_[i][j]);
            double nu = mu + amatrix_[i][j] * (1 - mu * mu);  // Adjust for ratios between atomic radii
            double s = stepFunction(nu);
            prod *= s;
            if (prod == 0) break;  // Under the Stratmann scheme, this should happen often enough to be worth the test.
        }
        if (i == A) numerator = prod;  // Meow: If we do `i == A' first, then we can check to see if numerator == 0...
        denominator += prod;
    }
    return numerator / denominator;
}

void NuclearWeightMgr::ensure_scratch(bool need_hess) const {
    const size_t n = molecule_->natom();
    const size_t n2 = n * n;
    const size_t n3 = 3 * n;
    if (s_dist_.size() != n) {
        s_dist_.resize(n);
        s_u_.resize(n);
        s_sval_.resize(n2);
        s_schain_.resize(n2);
        s_muval_.resize(n2);
        s_clipped_.resize(n2);
        s_prod_.resize(n);
        s_prodnz_.resize(n);
        s_nzero_.resize(n);
        s_jzero0_.resize(n);
        s_jzero1_.resize(n);
        s_g0_.resize(n3);
        s_g1_.resize(n3);
        s_g2_.resize(n3);
        s_g3_.resize(n3);
    }
    if (need_hess && s_H0_.size() != n3 * n3) {
        s_s2chain_.resize(n2);
        s_H0_.resize(n3 * n3);
        s_H1_.resize(n3 * n3);
        s_H2_.resize(n3 * n3);
    }
}

double NuclearWeightMgr::computeNuclearWeightGradient(MassPoint mp, int A, double stratmannCutoff,
                                                       double* grad) const {
    int natom = molecule_->natom();
    std::fill(grad, grad + 3 * natom, 0.0);

    // Deep inside its own cell the Stratmann weight is identically one.
    if (scheme_ == STRATMANN && distToAtom(mp, A) <= stratmannCutoff) return 1.0;

    double (*stepFunction)(double) = (scheme_ == STRATMANN) ? StratmannStepFunction : BeckeStepFunction;

    ensure_scratch(false);

    // Distances and unit vectors from every atom to the point.
    auto& dist = s_dist_;
    auto& u = s_u_;
    for (int l = 0; l < natom; l++) {
        double dx = mp.x - molecule_->x(l);
        double dy = mp.y - molecule_->y(l);
        double dz = mp.z - molecule_->z(l);
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        dist[l] = d;
        if (d > 1.0e-14) {
            u[l] = {dx / d, dy / d, dz / d};
        } else {
            u[l] = {0.0, 0.0, 0.0};
        }
    }

    // Cell functions s(nu_ij) and the chain factor ds/dmu = s'(nu) (1 - 2 a mu),
    // with the Stratmann/SBECKE plateaus handled by vanishing derivatives.
    auto& sval = s_sval_;
    auto& schain = s_schain_;
    auto& muval = s_muval_;
    auto& clipped = s_clipped_;
    std::fill(clipped.begin(), clipped.end(), 0);
    for (int i = 0; i < natom; i++) {
        for (int j = 0; j < natom; j++) {
            if (i == j) continue;
            double mu, dmudraw = 1.0;
            if (scheme_ == SBECKE) {
                mu = SmoothBeckeMu(dist[i], dist[j], inv_dist_[i][j]);
                double raw = (dist[i] - dist[j]) * std::max(inv_dist_[i][j], 0.2);
                if (raw <= -1.0 || raw >= 1.0) {
                    dmudraw = 0.0;
                    clipped[i * natom + j] = 1;
                }
            } else {
                mu = BeckeMu(dist[i], dist[j], inv_dist_[i][j]);
            }
            double a = amatrix_[i][j];
            double nu = mu + a * (1 - mu * mu);
            double sv = stepFunction(nu);
            double sp;
            if (scheme_ == STRATMANN) {
                const double aa = 0.64;
                if (nu <= -aa || nu >= aa) {
                    sp = 0.0;
                } else {
                    double xx = nu / aa;
                    double x2 = xx * xx;
                    // z'(x) = 35 (1 - x^2)^3 / 16, s = (1 - z)/2
                    sp = -35.0 * (1 - x2) * (1 - x2) * (1 - x2) / 32.0 / aa;
                }
            } else {
                // Becke: s = (1 - p(p(p(nu))))/2
                double p1 = nu * (3 - nu * nu) / 2;
                double p2 = p1 * (3 - p1 * p1) / 2;
                double dp = 1.5 * (1 - nu * nu) * 1.5 * (1 - p1 * p1) * 1.5 * (1 - p2 * p2);
                sp = -0.5 * dp;
            }
            muval[i * natom + j] = mu;
            sval[i * natom + j] = sv;
            schain[i * natom + j] = sp * (1 - 2 * a * mu) * dmudraw;
        }
    }

    // Cell products with explicit zero handling (Stratmann zeros are exact).
    auto& prod = s_prod_;
    auto& prodnz = s_prodnz_;
    auto& nzero = s_nzero_;
    auto& jzero = s_jzero0_;
    double Z = 0.0;
    for (int i = 0; i < natom; i++) {
        double pnz = 1.0;
        int nz = 0, j0 = -1;
        for (int j = 0; j < natom; j++) {
            if (i == j) continue;
            double sv = sval[i * natom + j];
            if (sv == 0.0) {
                nz++;
                j0 = j;
                if (nz > 1) break;
            } else {
                pnz *= sv;
            }
        }
        prodnz[i] = pnz;
        nzero[i] = nz;
        jzero[i] = j0;
        prod[i] = (nz == 0) ? pnz : 0.0;
        Z += prod[i];
    }
    if (Z <= 0.0) return 0.0;
    double P = prod[A] / Z;

    // mu_ij = (r_i - r_j) / R_ij with r_i = |r - R_i| and R_ij = |R_i - R_j|, so
    // dmu_ij/dR_i = (-u_i - mu e_ij) / R_ij, dmu_ij/dR_j = (u_j + mu e_ij) / R_ij
    // with u_i the unit vector from R_i to the point and e_ij the unit vector from j to i. For SBECKE beyond the 5 bohr
    // cutoff the effective 1/R is constant, so the e_ij term drops.
    auto add_dmu = [&](int i, int j, double coef, double* g) {
        if (clipped[i * natom + j]) return;
        double invr = inv_dist_[i][j];
        double inveff = invr;
        bool r_dep = true;
        if (scheme_ == SBECKE && invr < 0.2) {
            inveff = 0.2;
            r_dep = false;
        }
        double mu = muval[i * natom + j];
        double ex = (molecule_->x(i) - molecule_->x(j)) * invr;
        double ey = (molecule_->y(i) - molecule_->y(j)) * invr;
        double ez = (molecule_->z(i) - molecule_->z(j)) * invr;
        double fac = coef * inveff;
        double mfac = r_dep ? fac * mu : 0.0;
        g[3 * i + 0] += fac * (-u[i][0]) - mfac * ex;
        g[3 * i + 1] += fac * (-u[i][1]) - mfac * ey;
        g[3 * i + 2] += fac * (-u[i][2]) - mfac * ez;
        g[3 * j + 0] += fac * (u[j][0]) + mfac * ex;
        g[3 * j + 1] += fac * (u[j][1]) + mfac * ey;
        g[3 * j + 2] += fac * (u[j][2]) + mfac * ez;
    };

    // dprod_i/dR_C accumulated for the numerator (i == A) and the sum Z.
    auto& dnum = s_g0_;
    auto& dZ = s_g1_;
    auto& dpi = s_g2_;
    std::fill(dnum.begin(), dnum.end(), 0.0);
    std::fill(dZ.begin(), dZ.end(), 0.0);
    for (int i = 0; i < natom; i++) {
        if (nzero[i] > 1) continue;
        std::fill(dpi.begin(), dpi.end(), 0.0);
        if (nzero[i] == 1) {
            // Only the vanishing factor's derivative survives.
            int j = jzero[i];
            add_dmu(i, j, prodnz[i] * schain[i * natom + j], dpi.data());
        } else {
            for (int j = 0; j < natom; j++) {
                if (i == j) continue;
                double sv = sval[i * natom + j];
                add_dmu(i, j, prod[i] * schain[i * natom + j] / sv, dpi.data());
            }
        }
        for (int k = 0; k < 3 * natom; k++) dZ[k] += dpi[k];
        if (i == A) std::copy(dpi.begin(), dpi.end(), dnum.begin());
    }
    for (int k = 0; k < 3 * natom; k++) grad[k] = (dnum[k] - P * dZ[k]) / Z;
    return P;
}

double NuclearWeightMgr::computeNuclearWeightHessian(MassPoint mp, int A, double stratmannCutoff, double* grad,
                                                     double* hess) const {
    // Fixed-point partial first AND second derivatives of the nuclear
    // partition P = p_A / sum_i p_i with respect to all nuclear positions.
    // The caller applies the parent-riding closure (translational
    // invariance) to obtain total derivatives.
    int natom = molecule_->natom();
    int n3 = 3 * natom;
    std::fill(grad, grad + n3, 0.0);
    std::fill(hess, hess + n3 * n3, 0.0);

    if (scheme_ == STRATMANN && distToAtom(mp, A) <= stratmannCutoff) return 1.0;

    double (*stepFunction)(double) = (scheme_ == STRATMANN) ? StratmannStepFunction : BeckeStepFunction;

    ensure_scratch(true);

    auto& dist = s_dist_;
    auto& u = s_u_;
    for (int l = 0; l < natom; l++) {
        double dx = mp.x - molecule_->x(l);
        double dy = mp.y - molecule_->y(l);
        double dz = mp.z - molecule_->z(l);
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        dist[l] = d;
        if (d > 1.0e-14) {
            u[l] = {dx / d, dy / d, dz / d};
        } else {
            u[l] = {0.0, 0.0, 0.0};
        }
    }

    // Cell functions and their first and second chain factors in mu:
    // schain = ds/dmu = s'(nu) (1 - 2 a mu), s2chain = d2s/dmu2 =
    // s''(nu) (1 - 2 a mu)^2 - 2 a s'(nu), with the Stratmann/SBECKE
    // plateaus handled by vanishing derivatives.
    auto& sval = s_sval_;
    auto& schain = s_schain_;
    auto& s2chain = s_s2chain_;
    auto& muval = s_muval_;
    auto& clipped = s_clipped_;
    std::fill(clipped.begin(), clipped.end(), 0);
    for (int i = 0; i < natom; i++) {
        for (int j = 0; j < natom; j++) {
            if (i == j) continue;
            double mu, dmudraw = 1.0;
            if (scheme_ == SBECKE) {
                mu = SmoothBeckeMu(dist[i], dist[j], inv_dist_[i][j]);
                double raw = (dist[i] - dist[j]) * std::max(inv_dist_[i][j], 0.2);
                if (raw <= -1.0 || raw >= 1.0) {
                    dmudraw = 0.0;
                    clipped[i * natom + j] = 1;
                }
            } else {
                mu = BeckeMu(dist[i], dist[j], inv_dist_[i][j]);
            }
            double a = amatrix_[i][j];
            double nu = mu + a * (1 - mu * mu);
            double sv = stepFunction(nu);
            double sp, spp;
            if (scheme_ == STRATMANN) {
                const double aa = 0.64;
                if (nu <= -aa || nu >= aa) {
                    sp = 0.0;
                    spp = 0.0;
                } else {
                    double xx = nu / aa;
                    double x2 = xx * xx;
                    double om = 1 - x2;
                    // z(x) = (35 x - 35 x^3 + 21 x^5 - 5 x^7)/16, s = (1 - z)/2
                    sp = -35.0 * om * om * om / 32.0 / aa;
                    spp = 105.0 * xx * om * om / 16.0 / (aa * aa);
                }
            } else {
                // Becke: s = (1 - p(p(p(nu))))/2, p(x) = x (3 - x^2)/2
                double p1 = nu * (3 - nu * nu) / 2;
                double p2 = p1 * (3 - p1 * p1) / 2;
                double d0 = 1.5 * (1 - nu * nu);
                double d1 = 1.5 * (1 - p1 * p1);
                double d2 = 1.5 * (1 - p2 * p2);
                sp = -0.5 * d2 * d1 * d0;
                // p''(x) = -3 x
                double ddp = (-3.0 * p2) * (d1 * d0) * (d1 * d0) + d2 * (-3.0 * p1) * d0 * d0 + d2 * d1 * (-3.0 * nu);
                spp = -0.5 * ddp;
            }
            double ch = 1 - 2 * a * mu;
            muval[i * natom + j] = mu;
            sval[i * natom + j] = sv;
            schain[i * natom + j] = sp * ch * dmudraw;
            s2chain[i * natom + j] = (spp * ch * ch - 2 * a * sp) * dmudraw;
        }
    }

    // Cell products tracking up to TWO exactly-vanishing factors.
    auto& prod = s_prod_;
    auto& prodnz = s_prodnz_;
    auto& nzero = s_nzero_;
    auto& jzero0 = s_jzero0_;
    auto& jzero1 = s_jzero1_;
    double Z = 0.0;
    for (int i = 0; i < natom; i++) {
        double pnz = 1.0;
        int nz = 0, j0 = -1, j1 = -1;
        for (int j = 0; j < natom; j++) {
            if (i == j) continue;
            double sv = sval[i * natom + j];
            if (sv == 0.0) {
                nz++;
                if (nz == 1)
                    j0 = j;
                else
                    j1 = j;
                if (nz > 2) break;
            } else {
                pnz *= sv;
            }
        }
        prodnz[i] = pnz;
        nzero[i] = nz;
        jzero0[i] = j0;
        jzero1[i] = j1;
        prod[i] = (nz == 0) ? pnz : 0.0;
        Z += prod[i];
    }
    if (Z <= 0.0) return 0.0;
    double P = prod[A] / Z;

    // First derivative of mu_ij: 6 components on the atom-i and atom-j
    // blocks. Second derivative: three 3x3 blocks (ii), (ij), (jj); the
    // (ji) block is the transpose of (ij).
    auto mu_derivs = [&](int i, int j, double* d1, double* Bii, double* Bij, double* Bjj) {
        std::fill(d1, d1 + 6, 0.0);
        std::fill(Bii, Bii + 9, 0.0);
        std::fill(Bij, Bij + 9, 0.0);
        std::fill(Bjj, Bjj + 9, 0.0);
        if (clipped[i * natom + j]) return;
        double invr = inv_dist_[i][j];
        double inveff = invr;
        bool r_dep = true;
        if (scheme_ == SBECKE && invr < 0.2) {
            inveff = 0.2;
            r_dep = false;
        }
        double mu = muval[i * natom + j];
        double e[3] = {(molecule_->x(i) - molecule_->x(j)) * invr, (molecule_->y(i) - molecule_->y(j)) * invr,
                       (molecule_->z(i) - molecule_->z(j)) * invr};
        for (int al = 0; al < 3; al++) {
            d1[al] = inveff * (-u[i][al]) - (r_dep ? inveff * mu * e[al] : 0.0);
            d1[3 + al] = inveff * (u[j][al]) + (r_dep ? inveff * mu * e[al] : 0.0);
        }
        double idi = (dist[i] > 1.0e-14) ? 1.0 / dist[i] : 0.0;
        double idj = (dist[j] > 1.0e-14) ? 1.0 / dist[j] : 0.0;
        if (r_dep) {
            double ir2 = inveff * inveff;
            for (int al = 0; al < 3; al++) {
                for (int be = 0; be < 3; be++) {
                    double del = (al == be) ? 1.0 : 0.0;
                    Bii[3 * al + be] = (del - u[i][al] * u[i][be]) * inveff * idi +
                                       (u[i][al] * e[be] + u[i][be] * e[al]) * ir2 +
                                       mu * (3 * e[al] * e[be] - del) * ir2;
                    Bij[3 * al + be] = ir2 * (-u[i][al] * e[be] - u[j][be] * e[al] + mu * (del - 3 * e[al] * e[be]));
                    Bjj[3 * al + be] = (u[j][al] * u[j][be] - del) * inveff * idj +
                                       (u[j][al] * e[be] + u[j][be] * e[al]) * ir2 +
                                       mu * (3 * e[al] * e[be] - del) * ir2;
                }
            }
        } else {
            // constant effective 1/R: only the point-distance terms remain
            for (int al = 0; al < 3; al++) {
                for (int be = 0; be < 3; be++) {
                    double del = (al == be) ? 1.0 : 0.0;
                    Bii[3 * al + be] = (del - u[i][al] * u[i][be]) * inveff * idi;
                    Bjj[3 * al + be] = (u[j][al] * u[j][be] - del) * inveff * idj;
                }
            }
        }
    };

    auto scatter_d1 = [&](int i, int j, const double* d1, double coef, double* g) {
        for (int al = 0; al < 3; al++) {
            g[3 * i + al] += coef * d1[al];
            g[3 * j + al] += coef * d1[3 + al];
        }
    };
    // rank-1 scatter of coef * d1a (pair ia,ja) x d1b (pair ib,jb), symmetrized
    auto scatter_outer = [&](int ia, int ja, const double* d1a, int ib, int jb, const double* d1b, double coef,
                             double* H) {
        int atoma[2] = {ia, ja};
        int atomb[2] = {ib, jb};
        for (int p = 0; p < 2; p++) {
            for (int q = 0; q < 2; q++) {
                for (int al = 0; al < 3; al++) {
                    for (int be = 0; be < 3; be++) {
                        H[(3 * atoma[p] + al) * n3 + (3 * atomb[q] + be)] += coef * d1a[3 * p + al] * d1b[3 * q + be];
                    }
                }
            }
        }
    };
    auto scatter_d2 = [&](int i, int j, const double* Bii, const double* Bij, const double* Bjj, double coef,
                          double* H) {
        for (int al = 0; al < 3; al++) {
            for (int be = 0; be < 3; be++) {
                H[(3 * i + al) * n3 + (3 * i + be)] += coef * Bii[3 * al + be];
                H[(3 * i + al) * n3 + (3 * j + be)] += coef * Bij[3 * al + be];
                H[(3 * j + be) * n3 + (3 * i + al)] += coef * Bij[3 * al + be];
                H[(3 * j + al) * n3 + (3 * j + be)] += coef * Bjj[3 * al + be];
            }
        }
    };

    auto& gnum = s_g0_;
    auto& gZ = s_g1_;
    auto& gi = s_g2_;
    auto& ti = s_g3_;
    auto& Hnum = s_H0_;
    auto& HZ = s_H1_;
    auto& Hi = s_H2_;
    std::fill(gnum.begin(), gnum.end(), 0.0);
    std::fill(gZ.begin(), gZ.end(), 0.0);
    std::fill(Hnum.begin(), Hnum.end(), 0.0);
    std::fill(HZ.begin(), HZ.end(), 0.0);
    std::vector<double> d1(6), d1b(6), Bii(9), Bij(9), Bjj(9);

    for (int i = 0; i < natom; i++) {
        if (nzero[i] > 2) continue;
        std::fill(gi.begin(), gi.end(), 0.0);
        std::fill(Hi.begin(), Hi.end(), 0.0);
        if (nzero[i] == 0) {
            double pi = prodnz[i];
            for (int j = 0; j < natom; j++) {
                if (i == j) continue;
                mu_derivs(i, j, d1.data(), Bii.data(), Bij.data(), Bjj.data());
                double sv = sval[i * natom + j];
                double c1 = pi * schain[i * natom + j] / sv;
                scatter_d1(i, j, d1.data(), c1, gi.data());
                double c2 = pi * (s2chain[i * natom + j] - schain[i * natom + j] * schain[i * natom + j] / sv) / sv;
                scatter_outer(i, j, d1.data(), i, j, d1.data(), c2, Hi.data());
                scatter_d2(i, j, Bii.data(), Bij.data(), Bjj.data(), c1, Hi.data());
            }
            // + gi (x) gi / p_i
            for (int k = 0; k < n3; k++) {
                if (gi[k] == 0.0) continue;
                double fk = gi[k] / pi;
                for (int l = 0; l < n3; l++) Hi[k * n3 + l] += fk * gi[l];
            }
        } else if (nzero[i] == 1) {
            int j0 = jzero0[i];
            double pnz = prodnz[i];
            mu_derivs(i, j0, d1.data(), Bii.data(), Bij.data(), Bjj.data());
            scatter_d1(i, j0, d1.data(), pnz * schain[i * natom + j0], gi.data());
            scatter_outer(i, j0, d1.data(), i, j0, d1.data(), pnz * s2chain[i * natom + j0], Hi.data());
            scatter_d2(i, j0, Bii.data(), Bij.data(), Bjj.data(), pnz * schain[i * natom + j0], Hi.data());
            // cross with the derivative of the nonvanishing product
            std::fill(ti.begin(), ti.end(), 0.0);
            for (int j = 0; j < natom; j++) {
                if (i == j || j == j0) continue;
                mu_derivs(i, j, d1b.data(), Bii.data(), Bij.data(), Bjj.data());
                scatter_d1(i, j, d1b.data(), pnz * schain[i * natom + j] / sval[i * natom + j], ti.data());
            }
            for (int k = 0; k < n3; k++) {
                double g0k = 0.0;
                if (k / 3 == i) g0k = schain[i * natom + j0] * d1[k % 3];
                if (k / 3 == j0) g0k = schain[i * natom + j0] * d1[3 + k % 3];
                if (g0k == 0.0) continue;
                for (int l = 0; l < n3; l++) {
                    Hi[k * n3 + l] += g0k * ti[l];
                    Hi[l * n3 + k] += ti[l] * g0k;
                }
            }
        } else {  // nzero[i] == 2
            int j0 = jzero0[i], j1 = jzero1[i];
            double pnz = prodnz[i];
            mu_derivs(i, j0, d1.data(), Bii.data(), Bij.data(), Bjj.data());
            mu_derivs(i, j1, d1b.data(), Bii.data(), Bij.data(), Bjj.data());
            double c = pnz * schain[i * natom + j0] * schain[i * natom + j1];
            scatter_outer(i, j0, d1.data(), i, j1, d1b.data(), c, Hi.data());
            scatter_outer(i, j1, d1b.data(), i, j0, d1.data(), c, Hi.data());
        }
        for (int k = 0; k < n3; k++) gZ[k] += gi[k];
        for (int k = 0; k < n3 * n3; k++) HZ[k] += Hi[k];
        if (i == A) {
            std::copy(gi.begin(), gi.end(), gnum.begin());
            std::copy(Hi.begin(), Hi.end(), Hnum.begin());
        }
    }

    for (int k = 0; k < n3; k++) grad[k] = (gnum[k] - P * gZ[k]) / Z;
    for (int k = 0; k < n3; k++) {
        for (int l = 0; l < n3; l++) {
            hess[k * n3 + l] = (Hnum[k * n3 + l] - grad[k] * gZ[l] - grad[l] * gZ[k] - P * HZ[k * n3 + l]) / Z;
        }
    }
    return P;
}

class OrientationMgr {
    // "Local" vector, matrix, atom, and molecule definitions.
    // It makes some of the code easier to read.
    struct LVector {
        double x, y, z;
    };

    struct LMatrix {
        double xx, xy, xz;
        double yx, yy, yz;
        double zx, zy, zz;
    };

    ///// These are the only member variables in the whole class! /////
    std::shared_ptr<Molecule> molecule_;
    LMatrix rotation_;
    ///// Everything else is to set these up /////

    struct LAtom {
        LVector pos;  // This position is ALWAYS relative to the center of charge.
        int atomicNumber;
    };

    typedef LAtom LMolecule[];  // An "LMolecule" is an array of LAtoms.

    static const LMatrix lIdentityMatrix;  // = {1,0,0, 0,1,0, 0,0,1};

    enum SymmetryType {
        SINGLE_ATOM,
        LINEAR,
        ICOSAHEDRAL,
        OCTAHEDRAL,
        TETRAHEDRAL,
        SPHERICAL_MYSTERY,
        SYMMETRIC_TOP,
        ASYMMETRIC
    };
    static const char *symmetryNames[];  // symmetryNames must match SymmetryType!

    // Some handy vector operations
    static inline double vdot(LVector v, LVector w) { return v.x * w.x + v.y * w.y + v.z * w.z; }
    static inline double vnorm(LVector v) { return sqrt(vdot(v, v)); }
    static inline LVector vadd(LVector v, LVector w) {
        LVector sum = {v.x + w.x, v.y + w.y, v.z + w.z};
        return sum;
    }
    static inline LVector vsub(LVector v, LVector w) {
        LVector diff = {v.x - w.x, v.y - w.y, v.z - w.z};
        return diff;
    }
    static inline LVector vcross(LVector v, LVector w) {
        LVector cross = {v.y * w.z - v.z * w.y, v.z * w.x - v.x * w.z, v.x * w.y - v.y * w.x};
        return cross;
    }
    static inline LVector vnormalize(LVector v) {
        double norm = vnorm(v);
        LVector u = {v.x / norm, v.y / norm, v.z / norm};
        return u;
    }
    static inline LVector normalToTriangle(LVector a, LVector b, LVector c) { return vcross(vsub(b, a), vsub(c, a)); }

    static inline LVector mvtimes(const LMatrix &Q, const LVector &v) {
        LVector out = {Q.xx * v.x + Q.xy * v.y + Q.xz * v.z, Q.yx * v.x + Q.yy * v.y + Q.yz * v.z,
                       Q.zx * v.x + Q.zy * v.y + Q.zz * v.z};
        return out;
    }

    static inline LMatrix mmtimes(const LMatrix &A, const LMatrix &B) {
        LMatrix C;
        C.xx = A.xx * B.xx + A.xy * B.yx + A.xz * B.zx;
        C.xy = A.xx * B.xy + A.xy * B.yy + A.xz * B.zy;
        C.xz = A.xx * B.xz + A.xy * B.yz + A.xz * B.zz;
        C.yx = A.yx * B.xx + A.yy * B.yx + A.yz * B.zx;
        C.yy = A.yx * B.xy + A.yy * B.yy + A.yz * B.zy;
        C.yz = A.yx * B.xz + A.yy * B.yz + A.yz * B.zz;
        C.zx = A.zx * B.xx + A.zy * B.yx + A.zz * B.zx;
        C.zy = A.zx * B.xy + A.zy * B.yy + A.zz * B.zy;
        C.zz = A.zx * B.xz + A.zy * B.yz + A.zz * B.zz;
        return C;
    }

    static inline LMatrix cycleXtoZ(const LMatrix &in) {
        // We want to swap the x-row with the z-row, but that
        // can interfere with chirality, so we instead rotate
        // x->z, z->x, x->y.
        LMatrix out;
        out.xx = in.yx;
        out.xy = in.yy;
        out.xz = in.yz;
        out.yx = in.zx;
        out.yy = in.zy;
        out.yz = in.zz;
        out.zx = in.xx;
        out.zy = in.xy;
        out.zz = in.xz;
        return out;
    }

// Floating-point comparisons
#define EPSILON 1e-10
    static inline bool fequ(double a, double b) { return std::fabs(a - b) < EPSILON; }
    static inline bool fless(double a, double b) {
        return a < b + EPSILON;
    }  // We are assured that fequ(a, b) implies !fless(a, b)
    static inline bool fequ2(double a, double b) { return std::fabs(a - b) < EPSILON * EPSILON; }
    static inline bool fvIsZero(LVector v) { return fequ(v.x, 0) && fequ(v.y, 0) && fequ(v.z, 0); }
    static inline bool fvequ(LVector v, LVector w) {
        return std::fabs(v.x - w.x) < EPSILON && std::fabs(v.y - w.y) < EPSILON && std::fabs(v.z - w.z) < EPSILON;
    }
    static inline bool fperp(LVector v, LVector w) { return fequ(vdot(v, w), 0); }
#undef EPSILON

    static inline LVector rotate_xy(LVector v, double theta) {
        double s = sin(theta), c = cos(theta);
        LVector ans = {v.x * c - v.y * s, v.y * s + v.y * c, v.z};
        return ans;
    }

    // Reflect a vector across a vertical plane of angle `theta' with the x-y axis...
    static inline LVector reflect_xy(LVector v, double theta) {
        double s = sin(2 * theta), c = cos(2 * theta);
        LVector ans = {v.x * c + v.y * s, v.x * s - v.y * c, v.z};
        return ans;
    }

    static LMatrix RotMatrixFromTwoAxes(LVector ax1, LVector ax2);
    static LVector someUnitVectorPerpendicularTo(LVector v);
    static LMatrix RotMatrixFromOneAxis(LVector axis3);
    static void diagonalize(LMatrix const &M, LMatrix *Q_out, LVector *D_out);
    static LMatrix buildRotationMatrix(LVector const &axis, double angle);

    static bool isAnAtomLocatedAt(LMolecule mol, int natom, LVector const &position, int true_atomic_number);
    static bool bothAnglesResultInEquivalentGrids(LMolecule mol, int natoms, double angle1, double angle2);
    static LMatrix symmetricTopMatrix(std::shared_ptr<Molecule> mol, LMatrix const &Q, LVector const &center);
    static bool TestAxis(LMolecule mol, int natom, LVector const &axis, int n);

    static bool LookForIcosahedralSymmetry(LMolecule mol, int natom, LMatrix *Q_out);
    static bool LookForOctahedralSymmetry(LMolecule mol, int natom, LMatrix *Q_out);
    static bool LookForTetrahedralSymmetry(LMolecule mol, int natom, LMatrix *Q_out);
    static SymmetryType sphericalTopMatrix(std::shared_ptr<Molecule> origmol, LVector const &center, LMatrix *Q_out);

   public:
    // Use the constructor to determine the standard orientation, and use `MoveIntoPosition' to apply it to a
    // mass-point.
    OrientationMgr(std::shared_ptr<Molecule> mol);
    inline MassPoint MoveIntoPosition(MassPoint mp, int A) {
        LVector oldpos = {mp.x, mp.y, mp.z};
        LVector rotated = mvtimes(rotation_, oldpos);
        LVector atompos = {molecule_->x(A), molecule_->y(A), molecule_->z(A)};
        LVector newpos = vadd(rotated, atompos);
        MassPoint newmp = {newpos.x, newpos.y, newpos.z, mp.w};
        return newmp;
    }

    // Or we could use Matrix like smart people
    std::shared_ptr<Matrix> orientation() const {
        auto O = std::make_shared<Matrix>("O", 3, 3);
        double **Op = O->pointer();
        Op[0][0] = rotation_.xx;
        Op[0][1] = rotation_.xy;
        Op[0][2] = rotation_.xz;
        Op[1][0] = rotation_.yx;
        Op[1][1] = rotation_.yy;
        Op[1][2] = rotation_.yz;
        Op[2][0] = rotation_.zx;
        Op[2][1] = rotation_.zy;
        Op[2][2] = rotation_.zz;
        return O;
    }
};

const OrientationMgr::LMatrix OrientationMgr::lIdentityMatrix = {1, 0, 0, 0, 1, 0, 0, 0, 1};

const char *OrientationMgr::symmetryNames[] = {
    "Single atom",       "Linear",        "Icosahedral",   "Octahedral", "Tetrahedral",
    "Spherical mystery", "Symmetric top", "Asymmetric top"};  // Warning: Must match enum SymmetryType!

OrientationMgr::LMatrix OrientationMgr::RotMatrixFromTwoAxes(LVector ax1, LVector ax2) {
    // The cross product ensures that we get a right-handed coordinate system.
    LVector ax3 = vcross(ax1, ax2);
    ax1 = vnormalize(ax1);
    ax2 = vnormalize(ax2);
    ax3 = vnormalize(ax3);
    // The axes need to be the *rows* of Q.
    LMatrix Q = {ax1.x, ax1.y, ax1.z, ax2.x, ax2.y, ax2.z, ax3.x, ax3.y, ax3.z};
    return Q;
}

OrientationMgr::LVector OrientationMgr::someUnitVectorPerpendicularTo(LVector v) {
    // WE ASSUME THAT V HAS ALREADY BEEN NORMALIZED!
    LVector w = v;
    // Step 1: Find a vector that's linearly independent of v.
    // We can get that by adding 1 to any coordinate as long as it's not
    // already the only nonzero coordinate.
    if (fequ(w.x, 0) || fequ(w.x, w.y))
        w.x += 1;  // It is impossible that x is the only nonzero coordinate.
    else           // w.x can't be zero!
        w.y += 1;  // It is impossible that y is the only nonzero coordinate.

    // Step 2: Subtract off the projection onto v. Here we make
    // use of the fact that v has been normalized.
    double dot = vdot(w, v);
    LVector answer = {w.x - dot * v.x, w.y - dot * v.y, w.z - dot * v.z};
    return answer;
}

OrientationMgr::LMatrix OrientationMgr::RotMatrixFromOneAxis(LVector axis3) {
    // Our goal is to find a rotation matrix that rotates this axis into the z-position.
    // We don't care what gets rotated into the x- and y- axes.
    LVector ax3 = vnormalize(axis3);
    LVector ax2 = someUnitVectorPerpendicularTo(ax3);
    LVector ax1 = vcross(ax2, ax3);  // Be careful to preserve chirality!
    // The axes need to be the *rows* of Q.
    LMatrix Q = {ax1.x, ax1.y, ax1.z, ax2.x, ax2.y, ax2.z, ax3.x, ax3.y, ax3.z};
    return Q;
}

#define EPSILON 1e-14
// I hate to write wrapper functions, but it's easier this way...
void OrientationMgr::diagonalize(LMatrix const &M, LMatrix *Q_out, LVector *D_out) {
    // This is the easiest way to get the eigensystem right now.
    // The eigenvalues are returned in ascending order.
    Matrix I("Matrix to be diagonalized", 3, 3);
    double **Ip = I.pointer();
    // Clean matrix by setting tiny values arising from numerical errors to zero
    // to prevent generation of weird eigenvectors
    Ip[0][0] = (std::fabs(M.xx) < EPSILON ? 0.0 : M.xx);
    Ip[1][1] = (std::fabs(M.yy) < EPSILON ? 0.0 : M.yy);
    Ip[2][2] = (std::fabs(M.zz) < EPSILON ? 0.0 : M.zz);
    Ip[1][0] = Ip[0][1] = (std::fabs(M.xy) < EPSILON ? 0.0 : M.xy);
    Ip[2][0] = Ip[0][2] = (std::fabs(M.xz) < EPSILON ? 0.0 : M.xz);
    Ip[2][1] = Ip[1][2] = (std::fabs(M.yz) < EPSILON ? 0.0 : M.yz);
    Matrix VV("Eigenvectors", 3, 3);
    Vector DD("Eigenvalues", 3);
    I.diagonalize(VV, DD);  // Note: This line ONLY works for symmetric matrices!
    double *evals = DD.pointer();
    D_out->x = evals[0];
    D_out->y = evals[1];
    D_out->z = evals[2];
    double **evects = VV.pointer();
    // Strictly speaking, diagonalization gives us M = VDV^{-1}.
    // But the rotation matrix we want is V^{-1} = V^T since it's orthogonal.
    Q_out->xx = evects[0][0];
    Q_out->xy = evects[0][1];
    Q_out->xz = evects[0][2];
    Q_out->yx = evects[1][0];
    Q_out->yy = evects[1][1];
    Q_out->yz = evects[1][2];
    Q_out->zx = evects[2][0];
    Q_out->zy = evects[2][1];
    Q_out->zz = evects[2][2];
}
#undef EPSILON

OrientationMgr::LMatrix OrientationMgr::buildRotationMatrix(LVector const &axis, double angle) {
    // See http://en.wikipedia.org/wiki/Rotation_matrix#Axis_and_angle
    double n = vnorm(axis);
    double x = axis.x / n;
    double y = axis.y / n;
    double z = axis.z / n;
    double s = sin(angle);
    double c = cos(angle);
    double C = 1 - c;
    LMatrix Q;
    Q.xx = x * x * C + c;
    Q.xy = x * y * C - z * s;
    Q.xz = x * z * C + y * s;
    Q.yx = y * x * C + z * s;
    Q.yy = y * y * C + c;
    Q.yz = y * z * C - x * s;
    Q.zx = z * x * C - y * s;
    Q.zy = z * y * C + x * s;
    Q.zz = z * z * C + c;
    return Q;
}

bool OrientationMgr::isAnAtomLocatedAt(LMolecule mol, int natom, LVector const &position, int true_atomic_number) {
    for (int j = 0; j < natom; j++)
        if (true_atomic_number == mol[j].atomicNumber && fvequ(position, mol[j].pos)) return true;
    return false;
}

bool OrientationMgr::bothAnglesResultInEquivalentGrids(LMolecule mol, int natoms, double angle1, double angle2) {
    // If rotating by angle1 gives the same grid as rotating by angle2, then rotating
    // by (angle2 - angle1) should give the same grid as not rotating at all.
    double angle = angle2 - angle1;
    // Well, almost. Since `angle1` is going to be the new x-axis and our grids have octahedral
    // symmetry, then rotating if we first rotate by angle `angle' and then reflect across a
    // line pointing in the `angle1` direction, and THAT process gives you the same molecule you
    // started with, then the grids are still going to give identical results.
    bool same1 = true, same2 = true;
    for (int i = 0; i < natoms; i++) {
        LVector newpos1_i = rotate_xy(mol[i].pos, angle);
        LVector newpos2_i = reflect_xy(newpos1_i, angle1);
        if (same1 && isAnAtomLocatedAt(mol, natoms, newpos1_i, mol[i].atomicNumber)) same1 = false;
        if (same2 && isAnAtomLocatedAt(mol, natoms, newpos2_i, mol[i].atomicNumber)) same2 = false;
        if (!same1 && !same2) return false;
    }
    return true;
}

OrientationMgr::LMatrix OrientationMgr::symmetricTopMatrix(std::shared_ptr<Molecule> mol, LMatrix const &Q,
                                                           LVector const &center) {
    // First we build a copy of the molecule in which we've rotated the z-axis to where we want it.
    int natom = mol->natom();
    std::vector<LAtom> rotmol(natom);
    for (int i = 0; i < natom; i++) {
        // Translate each atom to the origin and then rotate the system to put the Z-axis where
        // it belongs.
        LVector displaced = {mol->x(i) - center.x, mol->y(i) - center.y, mol->z(i) - center.z};
        rotmol[i].pos = mvtimes(Q, displaced);
        rotmol[i].atomicNumber = mol->true_atomic_number(i);
    }

    // Now we look for the "best" atom. The best atom is as close to the Z-axis as possible without
    // actually being on that axis. In the event of a tie, the better atom will be as close to the
    // X-Y plane as possible. (It's OK to be in the X-Y plane.) If there's still a tie, the best atom
    // will have as low of an atomic number as possible.
    //
    // We expect these rules to still result in several equally-good atoms. What we're hoping is that
    // these atoms are all equivalent up to some rotational symmetry, and that the whole molecule has
    // this symmetry too. If that's the case, then we're happy. If that's *not* the case, then we print
    // a warning announcing that we can't decide which atom is the best.
    //
    // Once we know what our best atom is, we rotate the molecule about the z-axis so that the best
    // atom is located on the z-axis.
    int bestAtom = -1;
    double bestXYDist = INFINITY;  // Square of the distance to the z-axis
    double bestZ = INFINITY;
    double bestAngle = NAN;

    bool warned = false;  // Have we already issued a warning that the grid isn't quite right?
    for (int i = 0; i < mol->natom(); i++) {
        LVector pos = rotmol[i].pos;
        double XYDist = pos.x * pos.x + pos.y * pos.y;
        if (fequ2(XYDist, 0))  // Not much we can do with an atom on the z-axis.
            continue;
        // Is it a better atom?
        if (fless(XYDist, bestXYDist) || (fequ(XYDist, bestXYDist) && fless(pos.z, bestZ)) ||
            (fequ(XYDist, bestXYDist) && fequ(pos.z, bestZ) &&
             rotmol[i].atomicNumber < rotmol[bestAtom].atomicNumber)) {
            bestAtom = i;
            bestXYDist = XYDist;
            bestZ = pos.z;
            bestAngle = atan2(rotmol[i].pos.y, rotmol[i].pos.x);
            continue;
        }
        // Is it an equally-good atom?
        if (!warned && fequ(XYDist, bestXYDist) && fequ(pos.z, bestZ) &&
            rotmol[i].atomicNumber == rotmol[bestAtom].atomicNumber) {
            double alternateAngle = atan2(rotmol[i].pos.y, rotmol[i].pos.x);
            if (!bothAnglesResultInEquivalentGrids(rotmol.data(), natom, bestAngle, alternateAngle)) {
                outfile->Printf("Warning: Arbitrary grid orientation. (You can't do anything about this.)\n");
                warned = true;
            }
        }
    }
    if (bestAtom == -1) {
        // This *should* be impossible; if no best atom was found, then all atoms were on the z-axis, so the molecule
        // would be linear, so symmetricTopMatrix should never have been called. But warnings are cheap.
        outfile->Printf(
            "Warning (supposedly impossible!): Arbitrary grid orientation. (You can't do anything about this.)\n");
        bestAngle = 0;
    }
    // OK, now I have my best angle. Let's turn it into a rotation matrix.
    double s = sin(bestAngle), c = cos(bestAngle);
    LMatrix Q2 = {c, -s, 0, s, c, 0, 0, 0, 1};
    // So the full rotation requires that we first use Q to get the z-axis working, and then apply Q2 to get the x- and
    // y-axes in place.
    return mmtimes(Q2, Q);
}

// Consider a rotation of 2pi/n radians about some axis. Is it the case that
// when I apply this rotation to each atom in the molecule, I find that there's already an atom
// of that type in the new position?
bool OrientationMgr::TestAxis(LMolecule mol, int natom, LVector const &axis, int n) {
    if (fvIsZero(axis)) return false;
    LMatrix Q = buildRotationMatrix(axis, 2 * M_PI / n);
    for (int i = 0; i < natom; i++)
        if (!isAnAtomLocatedAt(mol, natom, mvtimes(Q, mol[i].pos), mol[i].atomicNumber)) return false;
    return true;
}

bool OrientationMgr::LookForIcosahedralSymmetry(LMolecule mol, int natom, LMatrix *Q_out) {
    // An icosahedral system has a bunch of C5 axes but they aren't mutually perpendicular.
    // So what we do is find one C5 axis and make it our Z-axis; then we treat the
    // system as a symmetric (but not spherical) top to pick x- and y- axes. This
    // routine returns a rotation matrix (Q_out) that gets the Z-axis right, if one exists.
    //
    // Each of the C5 axes in an icosahedral system containing more than one atom
    // either passes through an atom or passes through the point (R1+R2+R3+R4+R5)/5
    // where the R's are the positions of five identical atoms.
    //
    // There's nothing fancy about checking for axes that pass through individual atoms
    // except that we skip an atom if it's located at the origin.
    //
    // The way we examine points of the form (R1+R2+R3+R4+R5)/5 is to check each set
    // of three distinct atoms with the same atomic number (and that are located the
    // same distance from the origin). Three distinct points define a plane, and the
    // plane has a normal vector. We then run TestAxis on that normal vector to see
    // if the molecule is symmetric about that axis.
    for (int i = 0; i < natom; i++)
        if (TestAxis(mol, natom, mol[i].pos, 5)) {
            *Q_out = RotMatrixFromOneAxis(mol[i].pos);
            return true;
        }
    for (int i = 0; i < natom; i++) {
        double dist = vnorm(mol[i].pos);
        for (int j = 0; j < i; j++) {
            if (mol[i].atomicNumber != mol[j].atomicNumber || !fequ(dist, vnorm(mol[j].pos))) continue;
            for (int k = 0; k < j; k++) {
                if (mol[i].atomicNumber != mol[k].atomicNumber || !fequ(dist, vnorm(mol[k].pos))) continue;
                LVector axis = normalToTriangle(mol[i].pos, mol[j].pos, mol[k].pos);
                if (TestAxis(mol, natom, axis, 5)) {
                    *Q_out = RotMatrixFromOneAxis(axis);
                    return true;
                }
            }
        }
    }
    return false;
}

bool OrientationMgr::LookForOctahedralSymmetry(LMolecule mol, int natom, LMatrix *Q_out) {
    // An octahedral system has three mutually-perpendicular C_4 axes. If we can find
    // two of them, we get the third for free. The rules about C_4 axes are like the
    // rules for C_5 axes outlined in LookForIcosahedralSymmetry; the only real difference
    // is that we look for *two* axes instead of one, and so the matrix we return
    // doesn't require any further enhancements.
    LVector firstAxis;
    bool foundFirstAxis = false;
    for (int i = 0; i < natom; i++) {
        LVector axis = mol[i].pos;
        if (foundFirstAxis && !fperp(firstAxis, axis)) continue;
        if (TestAxis(mol, natom, axis, 4)) {
            if (foundFirstAxis) {
                *Q_out = RotMatrixFromTwoAxes(firstAxis, axis);
                return true;
            } else {
                foundFirstAxis = true;
                firstAxis = axis;
            }
        }
    }
    // The cute way of doing this: Examine each set of three distinct atoms. If they have
    // the same atomic number and are the same distance from the origin, we can imagine that
    // they *might* be in the in the same circular set around some axis. So we find the
    // plane defined by these three atoms and see if the normal to that plane is an
    // axis with the appropriate symmetry.
    for (int i = 0; i < natom; i++) {
        double dist = vnorm(mol[i].pos);
        for (int j = 0; j < i; j++) {
            if (mol[i].atomicNumber != mol[j].atomicNumber || !fequ(dist, vnorm(mol[j].pos))) continue;
            for (int k = 0; k < j; k++) {
                if (mol[i].atomicNumber != mol[k].atomicNumber || !fequ(dist, vnorm(mol[k].pos))) continue;
                LVector axis = normalToTriangle(mol[i].pos, mol[j].pos, mol[k].pos);
                if (foundFirstAxis && !fperp(firstAxis, axis)) continue;
                if (TestAxis(mol, natom, axis, 4)) {
                    if (foundFirstAxis) {
                        *Q_out = RotMatrixFromTwoAxes(firstAxis, axis);
                        return true;
                    } else {
                        foundFirstAxis = true;
                        firstAxis = axis;
                    }
                }
            }
        }
    }
    return false;
}

bool OrientationMgr::LookForTetrahedralSymmetry(LMolecule mol, int natom, LMatrix *Q_out) {
    // A tetrahedral system has three mutually-perpendicular C_2 axes. If we can find
    // two of them, we get the third for free. We also know that every axis passes through
    // the midpoint of two atoms, so our search is a bit simpler this time.
    LVector firstAxis;
    bool foundFirstAxis = false;
    for (int i = 0; i < natom; i++) {
        double dist = vnorm(mol[i].pos);
        for (int j = 0; j < i; j++) {
            if (mol[i].atomicNumber != mol[j].atomicNumber || !fequ(dist, vnorm(mol[j].pos))) continue;
            LVector axis = vadd(mol[j].pos, mol[i].pos);
            if (foundFirstAxis && !fperp(firstAxis, axis))
                continue;  // The second one should be perpendicular to the first!
            if (TestAxis(mol, natom, axis, 2)) {
                if (foundFirstAxis) {
                    *Q_out = RotMatrixFromTwoAxes(firstAxis, axis);
                    return true;
                } else {
                    foundFirstAxis = true;
                    firstAxis = axis;
                }
            }
        }
    }
    return false;
}

OrientationMgr::SymmetryType OrientationMgr::sphericalTopMatrix(std::shared_ptr<Molecule> origmol,
                                                                LVector const &center, LMatrix *Q_out) {
    // Build a copy of the molecule where all the atoms are shifted to the center.
    int natom = origmol->natom();
    std::vector<LAtom> mol(natom);
    for (int i = 0; i < natom; i++) {
        // Translate each atom to the origin
        LVector displaced = {origmol->x(i) - center.x, origmol->y(i) - center.y, origmol->z(i) - center.z};
        mol[i].pos = displaced;
        mol[i].atomicNumber = origmol->true_atomic_number(i);
    }
    // We have to check for octahedral symmetry before tetrahedral because an octahedrally-symmetric
    // molecule has a bunch of extraneous C_2 axes. The tetrahedral checker will
    // spot them and do the wrong thing.
    if (LookForIcosahedralSymmetry(mol.data(), natom, Q_out)) {
        *Q_out = symmetricTopMatrix(origmol, *Q_out, center);
        return ICOSAHEDRAL;
    } else if (LookForOctahedralSymmetry(mol.data(), natom, Q_out)) {
        return OCTAHEDRAL;
    } else if (LookForTetrahedralSymmetry(mol.data(), natom, Q_out)) {
        return TETRAHEDRAL;
    } else {
        outfile->Printf(
            "Warning: Molecule has a spherically-symmetric moment of charge but lacks icosahedral, octahedral, and "
            "tetrahedral symmetry.");
        *Q_out = lIdentityMatrix;
        return SPHERICAL_MYSTERY;
    }
}

OrientationMgr::OrientationMgr(std::shared_ptr<Molecule> mol) {
    int QQ = 0;                                // We need `Q' to be a rotation matrix.
    LVector center = {0, 0, 0};                // Center of charge
    LMatrix Iq = {0, 0, 0, 0, 0, 0, 0, 0, 0};  // Second moment of charge
    for (int A = 0; A < mol->natom(); A++) {
        int q = mol->true_atomic_number(A);
        double x = mol->x(A);
        double y = mol->y(A);
        double z = mol->z(A);
        QQ += q;
        center.x += x * q;
        center.y += y * q;
        center.z += z * q;
        Iq.xx += x * x * q;
        Iq.yy += y * y * q;
        Iq.zz += z * z * q;
        Iq.xy += x * y * q;
        Iq.xz += x * z * q;
        Iq.yz += y * z * q;
    }

    center.x /= QQ;
    center.y /= QQ;
    center.z /= QQ;
    // Parallel axis theorem
    Iq.xx -= QQ * center.x * center.x;
    Iq.yy -= QQ * center.y * center.y;
    Iq.zz -= QQ * center.z * center.z;
    Iq.xy -= QQ * center.x * center.y;
    Iq.xz -= QQ * center.x * center.z;
    Iq.yz -= QQ * center.y * center.z;

    // The eigenvalues are returned in ascending order.
    LVector evals;
    LMatrix Q;  // The rotation matrix we're trying to produce.
    diagonalize(Iq, &Q, &evals);

    SymmetryType symtype;
    if (fequ(evals.x, 0) && fequ(evals.y, 0) && fequ(evals.z, 0)) {
        // assert(mol->natom() == 1);
        symtype = SINGLE_ATOM;
        Q = lIdentityMatrix;
    } else if (fequ(evals.x, 0) && fequ(evals.y, 0)) {
        symtype = LINEAR;
        // Q is fine the way it is; since eigenvalues are returned in ascending order, the nonzero principal axis is
        // already the z-axis.
    } else if (fequ(evals.x, evals.y) && fequ(evals.y, evals.z)) {  // All eigenvalues equal
        symtype = sphericalTopMatrix(mol, center, &Q);
    } else if (fequ(evals.x, evals.y) || fequ(evals.y, evals.z)) {  // Two out of three match.
        symtype = SYMMETRIC_TOP;
        // Make sure that the non-matching eigenvalue is on the z-axis and not the x-axis.
        if (!fequ(evals.x, evals.y)) Q = cycleXtoZ(Q);
        // OK, so now we have the z-axis correct; let's get the x- and y- axes.
        Q = symmetricTopMatrix(mol, Q, center);
    } else {  // Three distinct eigenvalues
        symtype = ASYMMETRIC;
        // Q is fine the way it is.
    }

    if (Process::environment.options.get_int("DEBUG") > 0) {
        outfile->Printf("\n  => MolecularGrid: Standard Orientation for %s <= \n", mol->name().c_str());
        outfile->Printf("  Total Charge: %d\n", QQ);
        outfile->Printf("  Symmetry: %s\n", symmetryNames[symtype]);
        outfile->Printf("  Center of charge: (%f, %f, %f)\n", center.x, center.y, center.z);
        outfile->Printf("  Principal moments of charge: %f, %f, %f\n", evals.x, evals.y, evals.z);
        outfile->Printf("      / % f  % f  % f \\\n", Q.xx, Q.xy, Q.xz);
        outfile->Printf("  Q = | % f  % f  % f |\n", Q.yx, Q.yy, Q.yz);
        outfile->Printf("      \\ % f  % f  % f /\n\n", Q.zx, Q.zy, Q.zz);
    }

    // Store these things as member variables.
    molecule_ = mol;
    rotation_ = Q;
}

}  // namespace psi

namespace psi {

class RadialPruneMgr {
   private:
    int nominal_order_;
    double alpha_;
    double (*pruneFn_)(double, double);

    // These are ad-hoc functions. The idea is that rho = (distance from center of atom)/(Bragg-Slater radius) and alpha
    // = some settable parameter.
    static double flat(double /*rho*/, double /*alpha*/) { return 1; }
    static double p_slater(double rho, double /*alpha*/) { return rho * exp(1 - rho); }
    static double d_slater(double rho, double alpha) {
        double pslater = p_slater(rho, alpha);
        return pslater * pslater;
    }
    static double log_slater(double rho, double alpha) { return exp(-alpha * std::fabs(log(rho))); }
    static double p_gaussian(double rho, double /*alpha*/) {
        return rho * exp((1 - rho * rho) / 2.0);
    }  // Note: The original implementation had (1 - R*rho) instead of (1 - rho*rho)
    static double d_gaussian(double rho, double /*alpha*/) { return rho * rho * exp(1 - rho * rho); }
    static double log_gaussian(double rho, double alpha) { return exp(-alpha * log(rho) * log(rho)); }

    struct PruneFunctionTable {
        const char *name;
        double (*scalFn)(double, double);
    };
    static PruneFunctionTable prunefunctions[];

   public:
    static int WhichPruneFunction(const char *functionname);
    static const char *FunctionName(int which) { return prunefunctions[which].name; }
    RadialPruneMgr(MolecularGrid::MolecularGridOptions const &opt);
    int GetPrunedNumAngPts(double rho);
    int ShellPruning(int ri, int Z, int radial_pts);
    int TreutlerShellPruning(int ri, int Z, int radial_pts);
};

RadialPruneMgr::PruneFunctionTable RadialPruneMgr::prunefunctions[] = {{"FLAT", flat},
                                                                       {"P_SLATER", p_slater},
                                                                       {"D_SLATER", d_slater},
                                                                       {"LOG_SLATER", log_slater},
                                                                       {"P_GAUSSIAN", p_gaussian},
                                                                       {"D_GAUSSIAN", d_gaussian},
                                                                       {"LOG_GAUSSIAN", log_gaussian},
                                                                       {nullptr, nullptr}};

int RadialPruneMgr::WhichPruneFunction(const char *functionname) {
    for (size_t i = 0; i < sizeof(prunefunctions) / sizeof(prunefunctions[0]); i++)
        if (strcmp(prunefunctions[i].name, functionname) == 0) return i;
    outfile->Printf("Unrecognized pruning function name  %s!\n", functionname);
    throw PSIEXCEPTION("Unrecognized pruning function name!");
}

RadialPruneMgr::RadialPruneMgr(MolecularGrid::MolecularGridOptions const &opt) {
    nominal_order_ = LebedevGridMgr::findOrderByNPoints(opt.nangpts);
    pruneFn_ = prunefunctions[opt.prunefunction].scalFn;
    alpha_ = opt.pruning_alpha;
}
int RadialPruneMgr::GetPrunedNumAngPts(double rho) {
    int pruned_order = (int)ceil(nominal_order_ * pruneFn_(rho, alpha_) - 1.0E-10);
    if (pruned_order > LebedevGridMgr::MaxOrder)
        throw PSIEXCEPTION("DFTGrid: Requested Spherical Order is too high in pruned grid");
    return LebedevGridMgr::findNPointsByOrder_roundUp(pruned_order);
}

int RadialPruneMgr::TreutlerShellPruning(int ri, int Z, int radial_pts) {
    // `ri` is the shell's rank counted from the outermost shell (0), independent of radial scheme ordering
    // prunes grid based on 3 different regions.
    // no pruning for heavy atoms
    // Turbomole appears to use BS radii in Angstrom. The smaller sphere appears
    // to make this more stable. At least for non-diffuse densities.
    if (Z >= 36) {
        if (nominal_order_ > LebedevGridMgr::MaxOrder)
            throw PSIEXCEPTION("DFTGrid: Requested Spherical Order is too high in pruned grid");
        return LebedevGridMgr::findNPointsByOrder_roundUp(nominal_order_);
    }
    int pruned_order = nominal_order_;
    // H, He always 1 smaller
    if (Z <= 2) {
        pruned_order = nominal_order_ - 1;
    };

    int region1 = 7;  // 5, as in the paper, is too small. 7 appears to favored also by other programs.
    int region2 = 11;

    double nr3 = (double)radial_pts / 3.0;
    double nr2 = (double)radial_pts / 2.0;
    if (ri >= 2 * nr3) {
        pruned_order = region1;
    } else if (ri >= nr2) {
        pruned_order = region2;
    };

    if (pruned_order > LebedevGridMgr::MaxOrder)
        throw PSIEXCEPTION("DFTGrid: Requested Spherical Order is too high in pruned grid");
    return LebedevGridMgr::findNPointsByOrder_roundUp(pruned_order);
}

int RadialPruneMgr::ShellPruning(int ri, int Z, int radial_pts) {
    // `ri` is the shell's rank counted from the outermost shell (0), independent of radial scheme ordering
    // prunes grid based on (in principle) 4 different regions.
    // robust version of Treutler pruning.
    if (Z >= 36) {
        if (nominal_order_ > LebedevGridMgr::MaxOrder)
            throw PSIEXCEPTION("DFTGrid: Requested Spherical Order is too high in pruned grid");
        return LebedevGridMgr::findNPointsByOrder_roundUp(nominal_order_);
    }
    int pruned_order = nominal_order_;
    // H, He always reduced by 1
    if (Z <= 2) {
        pruned_order = nominal_order_ - 1;
    };

    // dvide BS shell into 4 equal regions
    double nr = (double)radial_pts / 4.0;
    int region1 = 7;                   // appears safe
    int region2 = nominal_order_ - 6;  // could be further tuned but little influence.
    int region3 = nominal_order_;      // not reducing the grid for this quarter reduces the error greatly.
    int region4 = nominal_order_;
    // S22 interaction energy OK with above
    if (ri <= nr) {  // <= 25
        pruned_order = region4;
    } else if (ri <= 2 * nr) {  // > 25 && <= 50
        pruned_order = region3;
    } else if (ri <= 3 * nr) {  // > 50 && <= 75
        pruned_order = region2;
    } else if (ri >= 3 * nr) {
        pruned_order = region1;
    };
    if (pruned_order > LebedevGridMgr::MaxOrder)
        throw PSIEXCEPTION("DFTGrid: Requested Spherical Order is too high in pruned grid");
    return LebedevGridMgr::findNPointsByOrder_roundUp(pruned_order);
}

void MolecularGrid::buildGridFromOptions(MolecularGridOptions const &opt) {
    options_ = opt;  // Save a copy
    atomic_grids_.clear();
    atomic_grids_.resize(molecule_->natom());

    OrientationMgr std_orientation(molecule_);
    RadialPruneMgr prune(opt);
    NuclearWeightMgr nuc(molecule_, opt.nucscheme);
    // Points whose nuclear partition weight, a dimensionless number in [0, 1],
    // is below this cutoff are discarded: the region is covered by the grids of
    // other atoms, and the point contributes nothing to the molecular quadrature.
    // Unlike the total weight, the partition weight does not depend on the grid
    // size and is never negative, so the same cutoff means the same thing for
    // every grid, and points near the nucleus are never discarded.
    double partitioncut = opt.weights_cutoff;

    // RMP: Like, I want to keep this info, yo?
    orientation_ = std_orientation.orientation();
    if (!opt.orient_grid) {
        // Grid-response derivatives need the grid to translate rigidly with
        // its parent atoms: skip the standard-orientation rotation.
        orientation_ = std::make_shared<Matrix>("Orientation", 3, 3);
        orientation_->identity();
    }
    radial_grids_.clear();
    spherical_grids_.clear();

    if (opt.namedGrid == -1) {
        radial_grids_.resize(molecule_->natom());
        spherical_grids_.resize(molecule_->natom());
    }

#ifdef USING_BrianQC
    std::vector<std::vector<double>> atomRotations(molecule_->natom());
    std::vector<std::vector<BrianBlock>> atomBlocks(molecule_->natom());
#endif

    // Check grid per-atom first so throws happen outside threaded block
    for (int A = 0; A < molecule_->natom(); A++) {
        int Z = molecule_->true_atomic_number(A);

        if (opt.namedGrid != -1) {  // Using a named grid
            assert(opt.namedGrid == 0 || opt.namedGrid == 1);
            int npts = (opt.namedGrid == 0) ? StandardGridMgr::GetSG0size(Z) : StandardGridMgr::GetSG1size(Z);
        }
    }

// Iterate over atoms
#pragma omp parallel for schedule(static)
    for (int A = 0; A < molecule_->natom(); A++) {
        int Z = molecule_->true_atomic_number(A);
        double stratmannCutoff = nuc.GetStratmannCutoff(A);

#ifdef USING_BrianQC
        if (brianEnable and brianEnableDFT) {
            std::shared_ptr<Matrix> rotationMatrix = orientation_->transpose();
            atomRotations[A] = std::vector<double>(rotationMatrix->get_pointer(0), rotationMatrix->get_pointer(0) + 9);
        }
#endif

        if (opt.namedGrid == -1) {  // Not using a named grid
            std::vector<double> r(opt.nradpts), wr(opt.nradpts);
            double alpha = GetBSRadius(Z) * opt.bs_radius_alpha;
            RadialGridMgr::makeRadialGrid(opt.nradpts, RadialGridMgr::MuraKnowlesHack(opt.radscheme, Z), r.data(),
                                          wr.data(), alpha);

            // RMP: Want this stuff too
            radial_grids_[A] = RadialGrid::build("Unknown", opt.nradpts, r.data(), wr.data(), alpha, Z);
            std::vector<std::shared_ptr<SphericalGrid>> spheres;
            spherical_grids_[A] = spheres;

            // Region pruning assigns angular grids by a shell's rank counted from the outermost shell, but
            // radial schemes differ in ordering (TREUTLER/MULTIEXP: outermost first; BECKE/EM/MURA: innermost
            // first). Rank by radius so pruning is independent of the scheme's point ordering.
            const bool outermostFirst = RadialGridMgr::isOutermostFirst(opt.nradpts, r.data());

            for (int i = 0; i < opt.nradpts; i++) {
                const int rank_from_outside = outermostFirst ? i : opt.nradpts - 1 - i;
                int numAngPts = 0;
                if (opt.prunetype == "REGION") {
                    if (opt.prunescheme == "TREUTLER") {
                        numAngPts = prune.TreutlerShellPruning(rank_from_outside, Z, opt.nradpts);
                    } else if (opt.prunescheme == "ROBUST") {
                        numAngPts = prune.ShellPruning(rank_from_outside, Z, opt.nradpts);
                    }
                } else if (opt.prunetype == "FUNCTION" || opt.prunescheme == "NONE") {
                    numAngPts = prune.GetPrunedNumAngPts(r[i] / alpha);
                }
                assert(numAngPts > 0);
                const MassPoint *anggrid = LebedevGridMgr::findGridByNPoints(numAngPts);

#ifdef USING_BrianQC
                if (brianEnable and brianEnableDFT) {
                    if (currentBlockIndex == -1 or atomBlocks[A][currentBlockIndex].angularPoints.size() != numAngPts) {
                        atomBlocks[A].push_back(BrianBlock());
                        currentBlockIndex++;

                        for (int j = 0; j < numAngPts; j++) {
                            // we compensate for an extra factor of 4*pi in Psi4's angular grid generation
                            atomBlocks[A][currentBlockIndex].angularPoints.push_back(
                                {anggrid[j].x, anggrid[j].y, anggrid[j].z, anggrid[j].w / (4.0 * M_PI)});
                        }
                    }

                    atomBlocks[A][currentBlockIndex].radialPoints.push_back({r[i], wr[i]});
                }
#endif

                // RMP: And this stuff! This whole thing is completely and utterly FUBAR.
                spherical_grids_[A].push_back(SphericalGrid::build("Unknown", numAngPts, anggrid));
                for (int j = 0; j < numAngPts; j++) {
                    MassPoint mp = {r[i] * anggrid[j].x, r[i] * anggrid[j].y, r[i] * anggrid[j].z,
                                    wr[i] * anggrid[j].w};
                    if (opt.orient_grid) {
                        mp = std_orientation.MoveIntoPosition(mp, A);
                    } else {
                        // translate to the parent atom without the rotation
                        mp.x += molecule_->x(A);
                        mp.y += molecule_->y(A);
                        mp.z += molecule_->z(A);
                    }
                    double partition = nuc.computeNuclearWeight(mp, A, stratmannCutoff);
                    assert(!std::isnan(partition));
                    if (partition >= partitioncut) {
                        mp.w *= partition;
                        atomic_grids_[A].push_back(mp);
                    }
                }
            }
        } else {
            assert(opt.namedGrid == 0 || opt.namedGrid == 1);
#ifdef USING_BrianQC
            if (brianEnable and brianEnableDFT) {
                atomBlocks[A] = brianStandardGrids.at(opt.namedGrid).at(Z);
            }
#endif
            int npts = (opt.namedGrid == 0) ? StandardGridMgr::GetSG0size(Z) : StandardGridMgr::GetSG1size(Z);
            const MassPoint *sg =
                (opt.namedGrid == 0) ? StandardGridMgr::GetSG0grid(Z) : StandardGridMgr::GetSG1grid(Z);

            for (int i = 0; i < npts; i++) {
                MassPoint mp = sg[i];
                if (opt.orient_grid) {
                    mp = std_orientation.MoveIntoPosition(sg[i], A);
                } else {
                    mp.x += molecule_->x(A);
                    mp.y += molecule_->y(A);
                    mp.z += molecule_->z(A);
                }
                double partition = nuc.computeNuclearWeight(mp, A, stratmannCutoff);
                assert(!std::isnan(partition));
                if (partition >= partitioncut) {
                    mp.w *= partition;
                    atomic_grids_[A].push_back(mp);
                }
            }
        }
    }

#ifdef USING_BrianQC
    // TODO: do the same for the other version of buildGridFromOptions below
    if (brianEnable and brianEnableDFT) {
        BrianGrid brianGrid;
        brianInt atomBlockOffset = 0;
        brianInt radialOffset = 0;
        brianInt angularOffset = 0;

        for (int A = 0; A < molecule_->natom(); A++) {
            brianGrid.atomRotationMatrices.insert(brianGrid.atomRotationMatrices.end(), atomRotations[A].begin(),
                                                  atomRotations[A].end());

            brianGrid.atomBlockCounts.push_back(atomBlocks[A].size());
            brianGrid.atomBlockOffsets.push_back(atomBlockOffset);
            for (int blockIndex = 0; blockIndex < atomBlocks[A].size(); blockIndex++) {
                brianGrid.blockRadialCounts.push_back(atomBlocks[A][blockIndex].radialPoints.size());
                brianGrid.blockRadialOffsets.push_back(radialOffset);
                for (int radialIndex = 0; radialIndex < atomBlocks[A][blockIndex].radialPoints.size(); radialIndex++) {
                    brianGrid.radialCoordinates.push_back(atomBlocks[A][blockIndex].radialPoints[radialIndex].r);
                    brianGrid.radialWeights.push_back(atomBlocks[A][blockIndex].radialPoints[radialIndex].w);
                }
                radialOffset += atomBlocks[A][blockIndex].radialPoints.size();

                brianGrid.blockAngularCounts.push_back(atomBlocks[A][blockIndex].angularPoints.size());
                brianGrid.blockAngularOffsets.push_back(angularOffset);
                for (int angularIndex = 0; angularIndex < atomBlocks[A][blockIndex].angularPoints.size();
                     angularIndex++) {
                    brianGrid.angularCoordinates.push_back(atomBlocks[A][blockIndex].angularPoints[angularIndex].x);
                    brianGrid.angularCoordinates.push_back(atomBlocks[A][blockIndex].angularPoints[angularIndex].y);
                    brianGrid.angularCoordinates.push_back(atomBlocks[A][blockIndex].angularPoints[angularIndex].z);
                    brianGrid.angularWeights.push_back(atomBlocks[A][blockIndex].angularPoints[angularIndex].w);
                }
                angularOffset += atomBlocks[A][blockIndex].angularPoints.size();
            }

            atomBlockOffset += atomBlocks[A].size();
        }

        if (brianBuildingNLCGrid) {
            brianCOMSetNLCGrid(&brianCookie, brianGrid.atomBlockCounts.data(), brianGrid.atomBlockOffsets.data(),
                               brianGrid.blockRadialCounts.data(), brianGrid.blockRadialOffsets.data(),
                               brianGrid.radialCoordinates.data(), brianGrid.radialWeights.data(),
                               brianGrid.blockAngularCounts.data(), brianGrid.blockAngularOffsets.data(),
                               brianGrid.angularCoordinates.data(), brianGrid.angularWeights.data(),
                               brianGrid.atomRotationMatrices.data());
            checkBrian();
        } else {
            brianCOMSetDFTGrid(&brianCookie, brianGrid.atomBlockCounts.data(), brianGrid.atomBlockOffsets.data(),
                               brianGrid.blockRadialCounts.data(), brianGrid.blockRadialOffsets.data(),
                               brianGrid.radialCoordinates.data(), brianGrid.radialWeights.data(),
                               brianGrid.blockAngularCounts.data(), brianGrid.blockAngularOffsets.data(),
                               brianGrid.angularCoordinates.data(), brianGrid.angularWeights.data(),
                               brianGrid.atomRotationMatrices.data());
            checkBrian();
        }
    }
#endif

    npoints_ = 0;
    for (const auto &grid_per_atom : atomic_grids_) {
        npoints_ += grid_per_atom.size();
    }

    x_ = new double[npoints_];
    y_ = new double[npoints_];
    z_ = new double[npoints_];
    w_ = new double[npoints_];

    int grid_vector_index = 0;
    for (const auto &grid_per_atom : atomic_grids_) {  // loop over all atoms
        for (const auto &Q : grid_per_atom) {          // grid points of a given atom
            x_[grid_vector_index] = Q.x;
            y_[grid_vector_index] = Q.y;
            z_[grid_vector_index] = Q.z;
            w_[grid_vector_index] = Q.w;
            ++grid_vector_index;
        }
    }
}

// the third parameter of from_string() should be
// one of std::hex, std::dec or std::oct
template <class T>
bool from_string(T &t, const std::string &s, std::ios_base &(*f)(std::ios_base &)) {
    std::istringstream iss(s);
    return !(iss >> f >> t).fail();
}

BasisExtents::BasisExtents(std::shared_ptr<BasisSet> primary, double delta) : primary_(primary), delta_(delta) {
    shell_extents_ = std::make_shared<Vector>("Shell Extents", primary_->nshell());
    computeExtents();
}
BasisExtents::~BasisExtents() {}
void BasisExtents::computeExtents() {
    // Here we assume the absolute spherical basis functions
    // |\phi|_P(r) = |C_k| r^l exp(-a_k r^2)

    // We are trying to zero the objective function
    // O(r) = |\phi|_P(r) - \delta

    // Bisection is used to avoid accidentally finding the
    // nuclear cusp for p and higher functions

    double *Rp = shell_extents_->pointer();
    maxR_ = 0.0;

    // Compute each shell in turn
    for (int P = 0; P < primary_->nshell(); P++) {
        // Corner case: \delta = 0.0
        if (delta_ == 0.0) {
            Rp[P] = std::numeric_limits<double>::max();
            maxR_ = std::numeric_limits<double>::max();
            continue;
        }

        // Stage 1: Collect information on the shell
        const GaussianShell &Pshell = primary_->shell(P);
        int l = Pshell.am();
        int nprim = Pshell.nprimitive();
        const double *alpha = Pshell.exps();
        const double *norm = Pshell.coefs();

        double norm_max = norm[0];
        double alpha_max = alpha[0];

        // Find most-diffuse primitive
        for (int K = 0; K < nprim; K++) {
            if (alpha_max > alpha[K]) {
                alpha_max = alpha[K];
                norm_max = std::fabs(norm[K]);
            }
        }

        // Stage 2: Form a well-posed bounding box for R

        // A: Force O at the right end of the box to be negative

        // Take a crude guess based on most-diffuse exponent
        // Removing nonlinearity with R0 = 10.0 a.u.
        double Rr = 2.0;
        double Or = 0.0;
        do {
            // Compute Or
            Or = 0.0;
            for (int K = 0; K < nprim; K++) {
                Or += std::fabs(norm[K]) * pow(Rr, l) * exp(-alpha[K] * Rr * Rr);
            }
            Or = std::fabs(Or) - delta_;

            // Move further right
            if (Or > 0.0) Rr *= 2.0;

        } while (Or > 0.0);

        // B: Force O at the left end of the box to be positive
        double Rl = Rr;  // We know this is negative due to Rr
        double Ol = 0.0;
        do {
            // Compute Ol
            Ol = 0.0;
            for (int K = 0; K < nprim; K++) {
                Ol += std::fabs(norm[K]) * pow(Rl, l) * exp(-alpha[K] * Rl * Rl);
            }
            Ol = std::fabs(Ol) - delta_;

            // Move further left
            if (Ol < 0.0) Rl /= 2.0;

            // Check if we missed the positive bit in the middle somehow
            if (std::fabs(Rl) == 0.0) {
                throw PSIEXCEPTION(
                    "BasisExtents: Left root of basis cutoffs found the nuclear cusp.\n"
                    "This is very bad.");
            }

        } while (Ol < 0.0);

        // Stage 3: Locate R via bisection
        double Rc, Oc;
        do {
            Rc = 0.5 * (Rl + Rr);
            Oc = 0.0;
            for (int K = 0; K < nprim; K++) {
                Oc += std::fabs(norm[K]) * pow(Rc, l) * exp(-alpha[K] * Rc * Rc);
            }
            Oc = std::fabs(Oc) - delta_;

            if (Oc > 0.0) {
                Rl = Rc;
                Ol = Oc;
            } else {
                Rr = Rc;
                Or = Oc;
            }
            // My MechE profs would disapprove of this cutoff.
        } while (std::fabs(Rr - Rl) > 1.0E-8 * Rl && std::fabs(Oc) != 0.0);

        // Assign the calculated value
        Rp[P] = Rc;

        // Keep track of the maximum extent
        if (maxR_ < Rc) {
            maxR_ = Rc;
        }
    }
}
void BasisExtents::print(std::string out) {
    std::shared_ptr<psi::PsiOutStream> printer = (out == "outfile" ? outfile : std::make_shared<PsiOutStream>(out));
    printer->Printf("   => BasisExtents: Cutoff = %11.3E <=\n\n", delta_);

    double *Rp = shell_extents_->pointer();
    printer->Printf("   Shell Extents:\n");
    printer->Printf("   %4s %14s %14s %14s %14s\n", "N", "X", "Y", "Z", "R");
    for (int Q = 0; Q < primary_->nshell(); Q++) {
        Vector3 v = primary_->shell(Q).center();
        printer->Printf("   %4d %14.6E %14.6E %14.6E %14.6E\n", Q + 1, v[0], v[1], v[2], Rp[Q]);
    }
    printer->Printf("\n\n");
}
BlockOPoints::BlockOPoints(SharedVector x, SharedVector y, SharedVector z, SharedVector w,
                           std::shared_ptr<BasisExtents> extents)
    : index_(0),
      npoints_(x->dimpi().sum()),
      xvec_(x),
      yvec_(y),
      zvec_(z),
      wvec_(w),
      x_(xvec_->pointer()),
      y_(yvec_->pointer()),
      z_(zvec_->pointer()),
      w_(wvec_->pointer()),
      extents_(extents) {
    bound();
    populate();
}
BlockOPoints::BlockOPoints(size_t index, size_t npoints, double *x, double *y, double *z, double *w,
                           std::shared_ptr<BasisExtents> extents)
    : index_(index), npoints_(npoints), x_(x), y_(y), z_(z), w_(w), extents_(extents) {
    bound();
    populate();
}
BlockOPoints::~BlockOPoints() {}
void BlockOPoints::bound() {
    // Initially: mean center and max spread of point cloud
    double R2 = 0.0;

    xc_[0] = xc_[1] = xc_[2] = R2 = 0.0;

    for (int Q = 0; Q < npoints_; Q++) {
        xc_[0] += x_[Q];
        xc_[1] += y_[Q];
        xc_[2] += z_[Q];
    }

    xc_[0] /= (double)npoints_;
    xc_[1] /= (double)npoints_;
    xc_[2] /= (double)npoints_;

    for (int Q = 0; Q < npoints_; Q++) {
        double R2_candidate = (x_[Q] - xc_[0]) * (x_[Q] - xc_[0]) + (y_[Q] - xc_[1]) * (y_[Q] - xc_[1]) +
                              (z_[Q] - xc_[2]) * (z_[Q] - xc_[2]);
        if (R2 < R2_candidate) R2 = R2_candidate;
    }

    R_ = sqrt(R2);
}
void BlockOPoints::populate() {
    shells_local_to_global_.clear();
    functions_local_to_global_.clear();

    std::shared_ptr<BasisSet> primary = extents_->basis();
    double *Rp = extents_->shell_extents()->pointer();

    // Determine significant shell/functions
    for (int P = 0; P < primary->nshell(); P++) {
        // First pass: mean center/max spread of point clould
        Vector3 v = primary->shell(P).center();
        double Reff = sqrt((v[0] - xc_[0]) * (v[0] - xc_[0]) + (v[1] - xc_[1]) * (v[1] - xc_[1]) +
                           (v[2] - xc_[2]) * (v[2] - xc_[2]));

        if (Reff > R_ + Rp[P]) continue;

        // Second pass: check individual points
        double Rp2 = Rp[P] * Rp[P];
        for (int Q = 0; Q < npoints_; Q++) {
            double R2_candidate =
                (x_[Q] - v[0]) * (x_[Q] - v[0]) + (y_[Q] - v[1]) * (y_[Q] - v[1]) + (z_[Q] - v[2]) * (z_[Q] - v[2]);
            if (R2_candidate < Rp2) {
                // Sig Shell located!
                int nP = primary->shell(P).nfunction();
                int pstart = primary->shell(P).function_index();

                shells_local_to_global_.push_back(P);
                for (int oP = 0; oP < nP; oP++) {
                    functions_local_to_global_.push_back(oP + pstart);
                }

                break;
            }
        }
    }
    local_nbf_ = functions_local_to_global_.size();
}
void BlockOPoints::print(std::string out, int print) {
    std::shared_ptr<psi::PsiOutStream> printer = (out == "outfile" ? outfile : std::make_shared<PsiOutStream>(out));
    printer->Printf("   => BlockOPoints: %zu Points <=\n\n", npoints_);

    printer->Printf("    Center = <%11.3E,%11.3E,%11.3E>, R = %11.3E\n\n", xc_[0], xc_[1], xc_[2], R_);

    printer->Printf("    %-6lu Significant Shells.\n", shells_local_to_global_.size());
    printer->Printf("    %-6lu Significant Functions.\n\n", functions_local_to_global_.size());

    if (print > 3) {
        printer->Printf("    Significant Shells: ");
        for (size_t i = 0; i < shells_local_to_global_.size(); i++) {
            printer->Printf("%d ", shells_local_to_global_[i]);
        }
        printer->Printf("\n\n");
        printer->Printf("    Significant Functions: ");
        for (size_t i = 0; i < functions_local_to_global_.size(); i++) {
            printer->Printf("%d ", functions_local_to_global_[i]);
        }
        printer->Printf("\n\n");
    }

    if (print > 5) {
        printer->Printf("   Quadrature Points:\n\n");
        printer->Printf("   %4s %14s %14s %14s %14s\n", "N", "X", "Y", "Z", "W");
        for (int i = 0; i < npoints_; i++) {
            printer->Printf("   %4d %14.6E %14.6E %14.6E %14.6E\n", i + 1, x_[i], y_[i], z_[i], w_[i]);
        }
        printer->Printf("\n\n");
    }
}
DFTGrid::DFTGrid(std::shared_ptr<Molecule> molecule, std::shared_ptr<BasisSet> primary, Options &options)
    : MolecularGrid(molecule), primary_(primary), options_(options) {
    std::map<std::string, std::string> str_opts_map;
    std::map<std::string, int> int_opts_map;
    std::map<std::string, double> float_opts_map;
    buildGridFromOptions(int_opts_map, str_opts_map, float_opts_map);
}
DFTGrid::DFTGrid(std::shared_ptr<Molecule> molecule, std::shared_ptr<BasisSet> primary,
                 std::map<std::string, int> int_opts_map, std::map<std::string, std::string> str_opts_map, Options &options)
    : MolecularGrid(molecule), primary_(primary), options_(options) {
    std::map<std::string, double> float_opts_map;
    buildGridFromOptions(int_opts_map, str_opts_map, float_opts_map);
}
DFTGrid::DFTGrid(std::shared_ptr<Molecule> molecule, std::shared_ptr<BasisSet> primary,
                 std::map<std::string, int> int_opts_map, std::map<std::string, std::string> str_opts_map,
                 std::map<std::string, double> float_opts_map, Options &options)
    : MolecularGrid(molecule), primary_(primary), options_(options) {
    buildGridFromOptions(int_opts_map, str_opts_map, float_opts_map);
}
DFTGrid::~DFTGrid() {}

void DFTGrid::buildGridFromOptions(std::map<std::string, int> int_opts_map,
                                   std::map<std::string, std::string> str_opts_map,
                                   std::map<std::string, double> float_opts_map) {
    std::map<std::string, std::string> full_str_options;
    std::vector<std::string> str_keys = {"DFT_RADIAL_SCHEME", "DFT_PRUNING_SCHEME", "DFT_NUCLEAR_SCHEME",
                                         "DFT_GRID_NAME", "DFT_BLOCK_SCHEME"};
    for (auto key : str_keys) {
        if (str_opts_map.find(key) != str_opts_map.end()) {
            full_str_options[key] = str_opts_map[key];
        } else {
            full_str_options[key] = options_.get_str(key);
        }
        // printf("%s : %s\n", key.c_str(), full_str_options[key].c_str());
    }

    std::map<std::string, int> full_int_options;
    std::vector<std::string> int_keys = {"DFT_BLOCK_MAX_POINTS",
                                         "DFT_BLOCK_MIN_POINTS",
                                         "DFT_SPHERICAL_POINTS",
                                         "DFT_RADIAL_POINTS",
                                         "PRINT",
                                         "DEBUG",
                                         "BENCH"};
    for (auto key : int_keys) {
        if (int_opts_map.find(key) != int_opts_map.end()) {
            full_int_options[key] = int_opts_map[key];
        } else {
            full_int_options[key] = options_.get_int(key);
        }
        // printf("%s : %d\n", key.c_str(), full_int_options[key]);
    }

    std::map<std::string, double> full_float_options;
    std::vector<std::string> float_keys = {"DFT_BS_RADIUS_ALPHA",
                                           "DFT_PRUNING_ALPHA",
                                           "DFT_WEIGHTS_TOLERANCE",
                                           "DFT_BLOCK_MAX_RADIUS",
                                           "DFT_BASIS_TOLERANCE"};
    for (const auto& key : float_keys) {
        if (float_opts_map.find(key) != float_opts_map.end()) {
            full_float_options[key] = float_opts_map[key];
        } else {
            full_float_options[key] = options_.get_double(key);
        }
    }

    // TODO: Move both the double and bool parts from a global to a grid specific option.
    //  possibly via an approach listed here:
    //  https://stackoverflow.com/questions/24702235/c-stdmap-holding-any-type-of-value/24702596
    MolecularGridOptions opt;
    opt.bs_radius_alpha = full_float_options["DFT_BS_RADIUS_ALPHA"];
    opt.pruning_alpha = full_float_options["DFT_PRUNING_ALPHA"];
    opt.radscheme = full_str_options["DFT_RADIAL_SCHEME"];
    RadialGridMgr::validateScheme(opt.radscheme);
    opt.nucscheme = NuclearWeightMgr::WhichScheme(full_str_options["DFT_NUCLEAR_SCHEME"].c_str());
    opt.namedGrid = StandardGridMgr::WhichGrid(full_str_options["DFT_GRID_NAME"].c_str());
    opt.nradpts = full_int_options["DFT_RADIAL_POINTS"];
    opt.nangpts = full_int_options["DFT_SPHERICAL_POINTS"];
    opt.weights_cutoff = full_float_options["DFT_WEIGHTS_TOLERANCE"];
    opt.blockscheme = full_str_options["DFT_BLOCK_SCHEME"];
    opt.remove_distant_points = options_.get_bool("DFT_REMOVE_DISTANT_POINTS");
    opt.orient_grid = options_.get_bool("DFT_GRID_ORIENTATION");

    // printing and debug options
    opt.print = full_int_options["PRINT"];
    opt.debug = full_int_options["DEBUG"];
    opt.bench = full_int_options["BENCH"];

    // handle pruning options
    static const std::vector<std::string> function_names = {"FLAT",       "P_SLATER",   "D_SLATER",    "LOG_SLATER",
                                                            "P_GAUSSIAN", "D_GAUSSIAN", "LOG_GAUSSIAN"};
    static const std::vector<std::string> region_names = {"ROBUST", "TREUTLER"};
    opt.prunescheme = full_str_options["DFT_PRUNING_SCHEME"];

    for (auto key : region_names) {
        if (opt.prunescheme == key) {
            opt.prunetype = "REGION";
            opt.prunefunction = RadialPruneMgr::WhichPruneFunction("FLAT");
        }
    }
    for (auto key : function_names) {
        if (opt.prunescheme == key) {
            opt.prunetype = "FUNCTION";
            opt.prunefunction = RadialPruneMgr::WhichPruneFunction(opt.prunescheme.c_str());
        }
    }
    // NONE is an alias for FLAT that makes it clear to the user that
    // no pruning is done
    if (opt.prunescheme == "NONE") {
        opt.prunetype = "FUNCTION";
        opt.prunefunction = RadialPruneMgr::WhichPruneFunction("FLAT");
    }

    if (LebedevGridMgr::findOrderByNPoints(opt.nangpts) == -1) {
        LebedevGridMgr::PrintHelp();  // Tell what the admissible values are.
        throw PSIEXCEPTION("Invalid number of spherical points (not a Lebedev number)");
    }

    // Blocking/sieving info
    int max_points = full_int_options["DFT_BLOCK_MAX_POINTS"];
    int min_points = full_int_options["DFT_BLOCK_MIN_POINTS"];
    double max_radius = full_float_options["DFT_BLOCK_MAX_RADIUS"];
    double epsilon = full_float_options["DFT_BASIS_TOLERANCE"];
    auto extents = std::make_shared<BasisExtents>(primary_, epsilon);
    timer_on("build grid");
    MolecularGrid::buildGridFromOptions(opt);
    timer_off("build grid");
    timer_on("post-process grid");
    postProcess(extents, max_points, min_points, max_radius);
    timer_off("post-process grid");
}

// REFACTOR NOTE: PS grids are not used. Not all possible MolecularGridOptions are being set.
PseudospectralGrid::PseudospectralGrid(std::shared_ptr<Molecule> molecule, std::shared_ptr<BasisSet> primary,
                                       Options &options)
    : MolecularGrid(molecule), primary_(primary), filename_(""), options_(options) {
    buildGridFromOptions();
}
PseudospectralGrid::~PseudospectralGrid() {}

void PseudospectralGrid::buildGridFromOptions() {
    MolecularGridOptions opt;
    opt.bs_radius_alpha = options_.get_double("PS_BS_RADIUS_ALPHA");
    opt.pruning_alpha = options_.get_double("PS_PRUNING_ALPHA");
    opt.radscheme = options_.get_str("PS_RADIAL_SCHEME");
    RadialGridMgr::validateScheme(opt.radscheme);
    opt.prunefunction = RadialPruneMgr::WhichPruneFunction(options_.get_str("PS_PRUNING_SCHEME").c_str());
    opt.nucscheme = NuclearWeightMgr::WhichScheme(options_.get_str("PS_NUCLEAR_SCHEME").c_str());
    opt.namedGrid = StandardGridMgr::WhichGrid(options_.get_str("PS_GRID_NAME").c_str());
    opt.nradpts = options_.get_int("PS_RADIAL_POINTS");
    opt.nangpts = options_.get_int("PS_SPHERICAL_POINTS");

    if (LebedevGridMgr::findOrderByNPoints(opt.nangpts) < -1) {
        LebedevGridMgr::PrintHelp();  // Tell what the admissible values are.
        throw PSIEXCEPTION("Invalid number of spherical points (not a Lebedev number)");
    }

    MolecularGrid::buildGridFromOptions(opt);

    // Blocking/sieving info
    int max_points = options_.get_int("PS_BLOCK_MAX_POINTS");
    int min_points = options_.get_int("PS_BLOCK_MIN_POINTS");
    double max_radius = options_.get_double("PS_BLOCK_MAX_RADIUS");
    double epsilon = options_.get_double("PS_BASIS_TOLERANCE");
    auto extents = std::make_shared<BasisExtents>(primary_, epsilon);

    postProcess(extents, max_points, min_points, max_radius);
}

MolecularGrid::MolecularGrid(std::shared_ptr<Molecule> molecule)
    : debug_(0), molecule_(molecule), npoints_(0), max_points_(0), max_functions_(0) {}
MolecularGrid::~MolecularGrid() {
    if (npoints_) {
        delete[] x_;
        delete[] y_;
        delete[] z_;
        delete[] w_;
    }
}

void MolecularGrid::block(int max_points, int min_points, double max_radius) {
    std::shared_ptr<GridBlocker> blocker;
    if (options_.blockscheme == "NAIVE") {
        blocker = std::make_shared<NaiveGridBlocker>(npoints_, x_, y_, z_, w_, max_points, min_points, max_radius, extents_);
    } else if (options_.blockscheme == "OCTREE") {
        blocker = std::make_shared<OctreeGridBlocker>(npoints_, x_, y_, z_, w_, max_points, min_points, max_radius, extents_);
    } else if (options_.blockscheme == "ATOMIC") {
        blocker = std::make_shared<AtomicGridBlocker>(npoints_, x_, y_, z_, w_, max_points, min_points, max_radius, extents_, molecule_, atomic_grids_);
    }

    blocker->set_print(options_.print);
    blocker->set_debug(options_.debug);
    blocker->set_bench(options_.bench);

    blocker->block();

    delete[] x_;
    delete[] y_;
    delete[] z_;
    delete[] w_;

    x_ = blocker->x();
    y_ = blocker->y();
    z_ = blocker->z();
    w_ = blocker->w();

    npoints_ = blocker->npoints();
    max_points_ = blocker->max_points();
    max_functions_ = blocker->max_functions();
    collocation_size_ = blocker->collocation_size();

    blocks_ = blocker->blocks();
    if (options_.blockscheme == "ATOMIC") {
        atomic_blocks_ = blocker->atomic_blocks();
    }
}

std::shared_ptr<NuclearWeightMgr> MolecularGrid::nuclear_weight_mgr(int thread) const {
    // Build one manager per thread the first time we are asked (inside the
    // OpenMP block loop), so the molecule geometry is not rebuilt per block.
    std::call_once(nuc_mgr_once_, [this]() {
        int nthread = 1;
#ifdef _OPENMP
        nthread = omp_get_num_threads();
#endif
        if (nthread < 1) nthread = 1;
        nuc_mgr_pool_.resize(nthread);
        for (auto& m : nuc_mgr_pool_) m = std::make_shared<NuclearWeightMgr>(molecule_, options_.nucscheme);
    });
    if (thread >= 0 && thread < static_cast<int>(nuc_mgr_pool_.size())) return nuc_mgr_pool_[thread];
    // Thread id outside the pool (e.g. a larger team than the first call):
    // fall back to a private manager so correctness never depends on the guess.
    return std::make_shared<NuclearWeightMgr>(molecule_, options_.nucscheme);
}

void MolecularGrid::compute_weight_gradient(std::shared_ptr<BlockOPoints> block, SharedMatrix out) const {
    // Total derivative dw_g/dR_C of the quadrature weights of a block whose
    // points ride their parent atom: the atomic (radial x angular) factor is
    // translation invariant, so only the nuclear partition responds, and the
    // parent-atom column closes the translational sum rule exactly.
    int natom = molecule_->natom();
    int A = block->parent_atom();  // throws for non-atomic blocking
    int npoints = block->npoints();
    if (out->rowdim() < 3 * natom || out->coldim() < npoints) {
        throw PSIEXCEPTION("compute_weight_gradient: output matrix too small.");
    }
    int thread = 0;
#ifdef _OPENMP
    thread = omp_get_thread_num();
#endif
    auto mgr_ptr = nuclear_weight_mgr(thread);
    NuclearWeightMgr& mgr = *mgr_ptr;
    double stratmannCutoff = mgr.GetStratmannCutoff(A);
    double* xp = block->x();
    double* yp = block->y();
    double* zp = block->z();
    double* wp = block->w();
    auto op = out->pointer();
    std::vector<double> dP(3 * natom);
    for (int g = 0; g < npoints; g++) {
        MassPoint mp = {xp[g], yp[g], zp[g], wp[g]};
        double P = mgr.computeNuclearWeightGradient(mp, A, stratmannCutoff, dP.data());
        double w_atomic = (P > 1.0e-300) ? wp[g] / P : 0.0;
        double sx = 0.0, sy = 0.0, sz = 0.0;
        for (int C = 0; C < natom; C++) {
            if (C == A) continue;
            double gx = w_atomic * dP[3 * C + 0];
            double gy = w_atomic * dP[3 * C + 1];
            double gz = w_atomic * dP[3 * C + 2];
            op[3 * C + 0][g] = gx;
            op[3 * C + 1][g] = gy;
            op[3 * C + 2][g] = gz;
            sx += gx;
            sy += gy;
            sz += gz;
        }
        op[3 * A + 0][g] = -sx;
        op[3 * A + 1][g] = -sy;
        op[3 * A + 2][g] = -sz;
    }
}

void MolecularGrid::compute_weight_hessian(std::shared_ptr<BlockOPoints> block, std::shared_ptr<Vector> escal,
                                           SharedMatrix out) const {
    // Accumulate sum_g d2w_g/dR dR e_g into out (3 natom x 3 natom) for a
    // block whose points ride their parent atom. The atomic factor is
    // translation invariant, so only the nuclear partition responds; the
    // fixed-point partials are closed to total derivatives through the
    // translational sum rule, first over columns then over rows (the
    // parent-atom entries are minus the sum of the others).
    int natom = molecule_->natom();
    int n3 = 3 * natom;
    int A = block->parent_atom();  // throws for non-atomic blocking
    int npoints = block->npoints();
    if (out->rowdim() < n3 || out->coldim() < n3) {
        throw PSIEXCEPTION("compute_weight_hessian: output matrix too small.");
    }
    if (escal->dim() < npoints) {
        throw PSIEXCEPTION("compute_weight_hessian: scalar vector too small.");
    }
    int thread = 0;
#ifdef _OPENMP
    thread = omp_get_thread_num();
#endif
    auto mgr_ptr = nuclear_weight_mgr(thread);
    NuclearWeightMgr& mgr = *mgr_ptr;
    double stratmannCutoff = mgr.GetStratmannCutoff(A);
    double* xp = block->x();
    double* yp = block->y();
    double* zp = block->z();
    double* wp = block->w();
    double* ep = escal->pointer();
    std::vector<double> dP(n3), d2P(n3 * n3);
    // contract the fixed-point partials first (the closure is linear)
    std::vector<double> M(n3 * n3, 0.0);
    for (int g = 0; g < npoints; g++) {
        MassPoint mp = {xp[g], yp[g], zp[g], wp[g]};
        double P = mgr.computeNuclearWeightHessian(mp, A, stratmannCutoff, dP.data(), d2P.data());
        if (P <= 1.0e-300) continue;
        double c = wp[g] / P * ep[g];
        for (int k = 0; k < n3 * n3; k++) M[k] += c * d2P[k];
    }
    // column closure (D = A entries), rows C != A
    for (int k = 0; k < n3; k++) {
        if (k / 3 == A) continue;
        for (int be = 0; be < 3; be++) {
            double ssum = 0.0;
            for (int D = 0; D < natom; D++) {
                if (D == A) continue;
                ssum += M[k * n3 + 3 * D + be];
            }
            M[k * n3 + 3 * A + be] = -ssum;
        }
    }
    // row closure (C = A entries), all columns
    for (int l = 0; l < n3; l++) {
        for (int al = 0; al < 3; al++) {
            double ssum = 0.0;
            for (int C = 0; C < natom; C++) {
                if (C == A) continue;
                ssum += M[(3 * C + al) * n3 + l];
            }
            M[(3 * A + al) * n3 + l] = -ssum;
        }
    }
    auto op = out->pointer();
    for (int k = 0; k < n3; k++) {
        for (int l = 0; l < n3; l++) {
            op[k][l] += M[k * n3 + l];
        }
    }
}

void MolecularGrid::remove_distant_points(double Rmax) {
    if (Rmax == std::numeric_limits<double>::max()) return;

    int npoints2 = npoints_;
    int offset = 0;
    int point_index = 0;
    std::vector<std::vector<MassPoint>> temp_grids(molecule_->natom());
    for (int atom = 0; atom < atomic_grids_.size(); ++atom) {
        for (int Q = 0; Q < atomic_grids_[atom].size(); ++Q) {
            auto P = atomic_grids_[atom][Q];
            Vector3 v = molecule_->xyz(atom);
            double R = (P.x - v[0]) * (P.x - v[0]) + (P.y - v[1]) * (P.y - v[1]) + (P.z - v[2]) * (P.z - v[2]);
            for (int A = 0; A < molecule_->natom(); A++) {
                if (Q == A) continue;
                v = molecule_->xyz(A);
                double R2 = (P.x - v[0]) * (P.x - v[0]) + (P.y - v[1]) * (P.y - v[1]) + (P.z - v[2]) * (P.z - v[2]);
                if (R > R2) {
                    R = R2;
                }
            }
            if (R > Rmax * Rmax) {
                npoints2--;
            } else {
                temp_grids[atom].push_back(P);
                x_[offset] = x_[point_index];
                y_[offset] = y_[point_index];
                z_[offset] = z_[point_index];
                w_[offset] = w_[point_index];
                offset++;
            }
            ++point_index;
        }
    }
    npoints_ = npoints2;
    atomic_grids_ = temp_grids;
    // free up allocated storage capacity.
    for (size_t i = 0; i < atomic_grids_.size(); i++){
        atomic_grids_[i].shrink_to_fit();
    }
}

void MolecularGrid::postProcess(std::shared_ptr<BasisExtents> extents, int max_points, int min_points,
                                double max_radius) {
    extents_ = extents;
    primary_ = extents_->basis();

    // => Remove points that are very distant <= //
    if (options_.remove_distant_points) {
        remove_distant_points(extents_->maxR());
    }

    block(max_points, min_points, max_radius);
}

void MolecularGrid::print(std::string out, int /*print*/) const {
    std::shared_ptr<psi::PsiOutStream> printer = (out == "outfile" ? outfile : std::make_shared<PsiOutStream>(out));
    printer->Printf("   => Molecular Quadrature <=\n\n");
    printer->Printf("    Radial Scheme          = %14s\n", options_.radscheme.c_str());
    printer->Printf("    Pruning Scheme         = %14s\n", options_.prunescheme.c_str());
    if (options_.prunescheme != "NONE") {
        printer->Printf("    Pruning Type           = %14s\n", options_.prunetype.c_str());
    }
    printer->Printf("    Nuclear Scheme         = %14s\n", NuclearWeightMgr::SchemeName(options_.nucscheme));
    printer->Printf("\n");
    printer->Printf("    Blocking Scheme        = %14s\n", options_.blockscheme.c_str());
    printer->Printf("    BS radius alpha        = %14g\n", options_.bs_radius_alpha);
    printer->Printf("    Pruning alpha          = %14g\n", options_.pruning_alpha);
    printer->Printf("    Radial Points          = %14d\n", options_.nradpts);
    printer->Printf("    Spherical Points       = %14d\n", options_.nangpts);
    printer->Printf("    Total Points           = %14d\n", npoints_);
    printer->Printf("    Total Blocks           = %14zu\n", blocks_.size());
    printer->Printf("    Max Points             = %14d\n", max_points_);
    printer->Printf("    Max Functions          = %14d\n", max_functions_);
    printer->Printf("    Weights Tolerance      = %14.2E\n", options_.weights_cutoff);
    // printer->Printf("    Collocation Size [MiB] = %14d\n", (int)((8.0 * collocation_size_) / (1024.0 * 1024.0)));
    printer->Printf("\n");
    Process::environment.globals["XC GRID TOTAL POINTS"] = npoints_;
    Process::environment.globals["XC GRID SPHERICAL POINTS"] = options_.nangpts;
    Process::environment.globals["XC GRID RADIAL POINTS"] = options_.nradpts;
}
void MolecularGrid::print_details(std::string out, int /*print*/) const {
    std::shared_ptr<psi::PsiOutStream> printer = (out == "outfile" ? outfile : std::make_shared<PsiOutStream>(out));
    printer->Printf("   > Grid Details <\n\n");
    for (size_t A = 0; A < radial_grids_.size(); A++) {
        printer->Printf("    Atom: %4zu, Nrad = %6d, Alpha = %11.3E:\n", A, radial_grids_[A]->npoints(),
                        radial_grids_[A]->alpha());
        for (size_t R = 0; R < spherical_grids_[A].size(); R++) {
            double Rval = radial_grids_[A]->r()[R];
            double Wval = radial_grids_[A]->w()[R];
            int Nsphere = spherical_grids_[A][R]->npoints();
            int Lsphere = spherical_grids_[A][R]->order();
            printer->Printf("    Node: %4zu, R = %11.3E, WR = %11.3E, Nsphere = %6d, Lsphere = %6d\n", R, Rval, Wval,
                            Nsphere, Lsphere);
        }
    }
    printer->Printf("\n");
}

GridBlocker::GridBlocker(const int npoints_ref, double const *x_ref, double const *y_ref, double const *z_ref,
                         double const *w_ref, const int max_points, const int min_points, const double max_radius,
                         std::shared_ptr<BasisExtents> extents)
    : debug_(0),
      print_(1),
      npoints_ref_(npoints_ref),
      x_ref_(x_ref),
      y_ref_(y_ref),
      z_ref_(z_ref),
      w_ref_(w_ref),
      tol_max_points_(max_points),
      tol_min_points_(min_points),
      tol_max_radius_(max_radius),
      extents_(extents) {}
GridBlocker::~GridBlocker() {}

AtomicGridBlocker::AtomicGridBlocker(const int npoints_ref, double const *x_ref, double const *y_ref,
                                     double const *z_ref, double const *w_ref, const int max_points,
                                     const int min_points, const double max_radius,
                                     std::shared_ptr<BasisExtents> extents, const std::shared_ptr<Molecule> molecule,
                                     const std::vector<std::vector<MassPoint>> atomic_grids)
    : GridBlocker(npoints_ref, x_ref, y_ref, z_ref, w_ref, max_points, min_points, max_radius, extents),
      molecule_(molecule),
      atomic_grids_(atomic_grids) {}
AtomicGridBlocker::~AtomicGridBlocker() {}
void AtomicGridBlocker::block() {
    npoints_ = npoints_ref_;
    max_points_ = tol_max_points_;

    auto nat = molecule_->natom();

    // TODO: add option to re-assign grid points to closest atom.
    // Needed to make a spatial close subdivision for atomic blocking.

    // Need this for BlockOPoints.
    x_ = new double[npoints_];
    y_ = new double[npoints_];
    z_ = new double[npoints_];
    w_ = new double[npoints_];

    atomic_blocks_.clear();
    atomic_blocks_.resize(molecule_->natom());

    // naive subdivision
    blocks_.clear();
    size_t block_index = 0;
    size_t point_index = 0;
    for (size_t i = 0; i < atomic_grids_.size(); i++) {
        size_t points_per_atom = atomic_grids_[i].size();
        for (size_t Q = 0; Q < points_per_atom; Q += max_points_) {
            size_t n = (Q + max_points_ >= points_per_atom ? points_per_atom - Q : max_points_);
            // Need to split up the MassPoint into individual components and assign to arrays.
            for (size_t N = 0; N < n; N++) {
                x_[point_index + N] = atomic_grids_[i][Q + N].x;
                y_[point_index + N] = atomic_grids_[i][Q + N].y;
                z_[point_index + N] = atomic_grids_[i][Q + N].z;
                w_[point_index + N] = atomic_grids_[i][Q + N].w;
            }
            auto bop = std::make_shared<BlockOPoints>(block_index, n, &x_[point_index], &y_[point_index],
                                                      &z_[point_index], &w_[point_index], extents_);
            if (bop->local_nbf()) {
                bop->set_parent_atom(i);
                blocks_.push_back(bop);
                atomic_blocks_[i].push_back(bop);
            }
            block_index += 1;
            point_index += n;
        }
    }
    // Determine max_functions per block and collocation size.
    max_functions_ = 0;
    collocation_size_ = 0;
    for (size_t A = 0; A < blocks_.size(); A++) {
        collocation_size_ += blocks_[A]->local_nbf() * blocks_[A]->npoints();
        if ((size_t)max_functions_ < blocks_[A]->local_nbf()) {
            max_functions_ = blocks_[A]->local_nbf();
        }
    }

}

NaiveGridBlocker::NaiveGridBlocker(const int npoints_ref, double const *x_ref, double const *y_ref, double const *z_ref,
                                   double const *w_ref, const int max_points, const int min_points,
                                   const double max_radius, std::shared_ptr<BasisExtents> extents)
    : GridBlocker(npoints_ref, x_ref, y_ref, z_ref, w_ref, max_points, min_points, max_radius, extents) {}
NaiveGridBlocker::~NaiveGridBlocker() {}
void NaiveGridBlocker::block() {
    npoints_ = npoints_ref_;
    max_points_ = tol_max_points_;

    x_ = new double[npoints_];
    y_ = new double[npoints_];
    z_ = new double[npoints_];
    w_ = new double[npoints_];

    ::memcpy((void *)x_, (void *)x_ref_, sizeof(double) * npoints_);
    ::memcpy((void *)y_, (void *)y_ref_, sizeof(double) * npoints_);
    ::memcpy((void *)z_, (void *)z_ref_, sizeof(double) * npoints_);
    ::memcpy((void *)w_, (void *)w_ref_, sizeof(double) * npoints_);

    blocks_.clear();
    for (size_t Q = 0; Q < npoints_; Q += max_points_) {
        size_t n = (Q + max_points_ >= npoints_ ? npoints_ - Q : max_points_);
        auto bop = std::make_shared<BlockOPoints>(Q, n, &x_[Q], &y_[Q], &z_[Q], &w_[Q], extents_);
        // prevent blocks without bf that will crash collocation caching
        if (bop->local_nbf()) {
            blocks_.push_back(bop);
        }
    }

    max_functions_ = 0;
    collocation_size_ = 0;
    for (size_t A = 0; A < blocks_.size(); A++) {
        collocation_size_ += blocks_[A]->local_nbf() * blocks_[A]->npoints();
        if ((size_t)max_functions_ < blocks_[A]->local_nbf()) {
            max_functions_ = blocks_[A]->local_nbf();
        }
    }

}
OctreeGridBlocker::OctreeGridBlocker(const int npoints_ref, double const *x_ref, double const *y_ref,
                                     double const *z_ref, double const *w_ref, const int max_points,
                                     const int min_points, const double max_radius,
                                     std::shared_ptr<BasisExtents> extents)
    : GridBlocker(npoints_ref, x_ref, y_ref, z_ref, w_ref, max_points, min_points, max_radius, extents) {}
OctreeGridBlocker::~OctreeGridBlocker() {}
void OctreeGridBlocker::block() {
    // K-PR Octree algorithm (Rob Parrish and Justin Turney)

    npoints_ = npoints_ref_;
    max_points_ = tol_max_points_;
    max_functions_ = extents_->basis()->nbf();

    double const *x = x_ref_;
    double const *y = y_ref_;
    double const *z = z_ref_;
    double const *w = w_ref_;

    std::vector<std::vector<int>> active_tree(1);
    std::vector<std::vector<int>> completed_tree(0);
    std::vector<std::vector<int>> new_leaves(0);

    for (int Q = 0; Q < npoints_; Q++) {
        active_tree[0].push_back(Q);
    }

    // => OLD ALGORITHM <= //
    // K-PR Tree blocking
    std::shared_ptr<PsiOutStream> printer;
    if (bench_) {
        printer = std::make_shared<PsiOutStream>("khtree.dat");
        // fh_ktree = fopen("ktree.dat","w");
        // outfile->Printf(fh_ktree,"#  %4s %5s %15s %15s %15s\n", "Dept","ID","X","Y","Z");
    }
    int tree_level = 0;

    double const *dims[3];
    dims[0] = x;
    dims[1] = y;
    dims[2] = z;

    double T2 = tol_max_radius_ * tol_max_radius_;
    while (true) {
        bool completed = false;
        for (int k = 0; k < 3; k++) {
            new_leaves.clear();
            double const *X = dims[k];
            for (size_t A = 0; A < active_tree.size(); A++) {
                // Block to subdivide
                std::vector<int> block = active_tree[A];

                // Determine xcenter of mass
                double xc = 0.0;
                for (size_t Q = 0; Q < block.size(); Q++) {
                    xc += X[block[Q]];
                }
                xc /= block.size();

                if (bench_) {
                    double XC[3];
                    ::memset((void *)XC, '\0', 3 * sizeof(double));
                    for (size_t Q = 0; Q < block.size(); Q++) {
                        XC[0] += x[block[Q]];
                        XC[1] += y[block[Q]];
                        XC[2] += z[block[Q]];
                    }
                    XC[0] /= block.size();
                    XC[1] /= block.size();
                    XC[2] /= block.size();
                    printer->Printf("   %4d %5zu %15.6E %15.6E %15.6E\n", tree_level, A, XC[0], XC[1], XC[2]);
                }

                std::vector<int> left;
                std::vector<int> right;
                for (size_t Q = 0; Q < block.size(); Q++) {
                    if (X[block[Q]] < xc) {
                        left.push_back(block[Q]);
                    } else {
                        right.push_back(block[Q]);
                    }
                }

                // Left side fate
                if (left.size() > (size_t)tol_max_points_) {
                    new_leaves.push_back(left);
                } else if (left.size() <= (size_t)tol_min_points_) {
                    completed_tree.push_back(left);
                } else {
                    double XC[3];
                    ::memset((void *)XC, '\0', 3 * sizeof(double));
                    for (size_t Q = 0; Q < left.size(); Q++) {
                        XC[0] += x[left[Q]];
                        XC[1] += y[left[Q]];
                        XC[2] += z[left[Q]];
                    }
                    XC[0] /= left.size();
                    XC[1] /= left.size();
                    XC[2] /= left.size();

                    // Determine radius of bounding sphere
                    double RC2 = 0.0;
                    for (size_t Q = 0; Q < left.size(); Q++) {
                        double dx = x[left[Q]] - XC[0];
                        double dy = y[left[Q]] - XC[1];
                        double dz = z[left[Q]] - XC[2];
                        double R2 = dx * dx + dy * dy + dz * dz;
                        RC2 = (RC2 > R2 ? RC2 : R2);
                    }

                    // Terminate if necessary
                    if (RC2 < T2) {
                        completed_tree.push_back(left);
                    } else {
                        new_leaves.push_back(left);
                    }
                }

                // Right side fate
                if (right.size() > tol_max_points_) {
                    new_leaves.push_back(right);
                } else if (right.size() <= tol_min_points_) {
                    completed_tree.push_back(right);
                } else {
                    double XC[3];
                    ::memset((void *)XC, '\0', 3 * sizeof(double));
                    for (size_t Q = 0; Q < right.size(); Q++) {
                        XC[0] += x[right[Q]];
                        XC[1] += y[right[Q]];
                        XC[2] += z[right[Q]];
                    }
                    XC[0] /= right.size();
                    XC[1] /= right.size();
                    XC[2] /= right.size();

                    // Determine radius of bounding sphere
                    double RC2 = 0.0;
                    for (size_t Q = 0; Q < right.size(); Q++) {
                        double dx = x[right[Q]] - XC[0];
                        double dy = y[right[Q]] - XC[1];
                        double dz = z[right[Q]] - XC[2];
                        double R2 = dx * dx + dy * dy + dz * dz;
                        RC2 = (RC2 > R2 ? RC2 : R2);
                    }

                    // Terminate if necessary
                    if (RC2 < T2) {
                        completed_tree.push_back(right);
                    } else {
                        new_leaves.push_back(right);
                    }
                }
            }
            active_tree = new_leaves;
            tree_level++;
            if (!active_tree.size()) {
                completed = true;
                break;
            }
        }
        if (completed) break;
    }

    // Move stuff over
    x_ = new double[npoints_];
    y_ = new double[npoints_];
    z_ = new double[npoints_];
    w_ = new double[npoints_];

    int index = 0;
    int unique_block = 0;
    if (bench_) {
        auto mode = std::ostream::app;
        printer = std::make_shared<PsiOutStream>("finished_blocks.dat", mode);
        // outfile->Printf(fh_blocks, "#  %4s %15s %15s %15s %15s\n", "ID", "X", "Y", "Z", "W");
    }
    for (size_t A = 0; A < completed_tree.size(); A++) {
        std::vector<int> block = completed_tree[A];
        for (size_t Q = 0; Q < block.size(); Q++) {
            int delta = block[Q];
            x_[index] = x[delta];
            y_[index] = y[delta];
            z_[index] = z[delta];
            w_[index] = w[delta];
            if (bench_)
                printer->Printf("   %4d %15.6E %15.6E %15.6E %15.6E\n", unique_block, x_[index], y_[index], z_[index],
                                w_[index]);
            index++;
        }
        if (block.size()) unique_block++;
    }

    blocks_.clear();
    index = 0;
    max_points_ = 0;
    for (size_t A = 0; A < completed_tree.size(); A++) {
        std::vector<int> block = completed_tree[A];
        if (!block.size()) continue;
        auto bop =
            std::make_shared<BlockOPoints>(A, block.size(), &x_[index], &y_[index], &z_[index], &w_[index], extents_);
        // BlockOPoints construction performs additional pruning. Need to test if any points remain.
        if (bop->local_nbf()) {
            blocks_.push_back(bop);
            if ((size_t)max_points_ < block.size()) {
                max_points_ = block.size();
            }
        }
        index += block.size();
    }

    max_functions_ = 0;
    collocation_size_ = 0;
    for (size_t A = 0; A < blocks_.size(); A++) {
        collocation_size_ += blocks_[A]->local_nbf() * blocks_[A]->npoints();
        if ((size_t)max_functions_ < blocks_[A]->local_nbf()) {
            max_functions_ = blocks_[A]->local_nbf();
        }
    }

    if (bench_) {
        auto mode = std::ostream::app;
        printer = std::make_shared<PsiOutStream>("extents.dat", mode);
        // FILE* fh_extents = fopen("extents.dat","w");
        // outfile->Printf(fh_extents,"    %4s %15s %15s %15s %15s\n","ID","X","Y","Z","R");
        std::shared_ptr<BasisSet> basis = extents_->basis();
        std::shared_ptr<Vector> Rc = extents_->shell_extents();
        for (int Q = 0; Q < basis->nshell(); Q++) {
            Vector3 v = basis->shell(Q).center();
            printer->Printf("    %4d %15.6E %15.6E %15.6E %15.6E\n", Q, v[0], v[1], v[2], Rc->get(0, Q));
        }
        // fclose(fh_extents);
    }

    if (bench_ > 2) {
        double delta2 = extents_->delta();
        for (int i = 2; i < 20; i++) {
            std::stringstream ss;
            ss << "extents" << i << ".dat";
            auto mode = std::ostream::app;
            printer = std::make_shared<PsiOutStream>(ss.str(), mode);
            // FILE* fh_extents = fopen(ss.str().c_str(),"w");
            // outfile->Printf(fh_extents,"    %4s %15s %15s %15s %15s\n","ID","X","Y","Z","R");
            extents_->set_delta(pow(10.0, -i));
            std::shared_ptr<BasisSet> basis = extents_->basis();
            std::shared_ptr<Vector> Rc = extents_->shell_extents();
            for (int Q = 0; Q < basis->nshell(); Q++) {
                Vector3 v = basis->shell(Q).center();
                printer->Printf("    %4d %15.6E %15.6E %15.6E %15.6E\n", Q, v[0], v[1], v[2], Rc->get(0, Q));
            }
            // fclose(fh_extents);
        }
        extents_->set_delta(delta2);
    }
}

RadialGrid::RadialGrid() : npoints_(0) {}
RadialGrid::~RadialGrid() {
    if (npoints_) {
        delete[] r_;
        delete[] w_;
    }
}
void RadialGrid::print(std::string out, int level) const {
    std::shared_ptr<psi::PsiOutStream> printer = (out == "outfile" ? outfile : std::make_shared<PsiOutStream>(out));
    if (level > 0) {
        printer->Printf("   => RadialGrid: %s Scheme <=\n\n", scheme_.c_str());
        printer->Printf("      Points: %d\n", npoints_);
        printer->Printf("      Alpha:  %24.16E\n\n", alpha_);
        printer->Printf("   %4s %24s %24s\n", "N", "R", "W");
        if (level > 1) {
            for (int i = 0; i < npoints_; i++) {
                printer->Printf("   %4d %24.16E %24.16E\n", i + 1, r_[i], w_[i]);
            }
        }
        printer->Printf("\n");
    }
}
std::shared_ptr<RadialGrid> RadialGrid::build(const std::string &scheme, int npoints, double alpha, int Z) {
    if (scheme == "BECKE") {
        return RadialGrid::build_becke(npoints, alpha, Z);
    } else if (scheme == "TREUTLER") {
        return RadialGrid::build_treutler(npoints, alpha, Z);
    } else {
        throw PSIEXCEPTION("RadialGrid::build: Unrecognized radial grid.");
    }
}
std::shared_ptr<RadialGrid> RadialGrid::build(const std::string &scheme, int npoints, double *r, double *wr,
                                              double alpha, int Z) {
    RadialGrid *grid = new RadialGrid();

    grid->scheme_ = scheme;
    grid->npoints_ = npoints;
    grid->alpha_ = alpha;
    grid->r_ = new double[npoints];
    grid->w_ = new double[npoints];

    ::memcpy(grid->r_, r, sizeof(double) * npoints);
    ::memcpy(grid->w_, wr, sizeof(double) * npoints);

    return std::shared_ptr<RadialGrid>(grid);
}
std::shared_ptr<RadialGrid> RadialGrid::build_becke(int npoints, double alpha, int Z) {
    RadialGrid *grid = new RadialGrid();

    grid->scheme_ = "BECKE";
    grid->npoints_ = npoints;
    grid->alpha_ = alpha;
    grid->r_ = new double[npoints];
    grid->w_ = new double[npoints];

    for (int tau = 1; tau <= npoints; tau++) {
        double x = cos(tau / (npoints + 1.0) * M_PI);
        double r = alpha * (1.0 - x) / (1.0 + x);
        double temp = sin(tau / (npoints + 1.0) * M_PI);
        double w =
            M_PI / (npoints + 1.0) * temp * temp * alpha * 2.0 / ((1.0 + x) * (1.0 + x) * sqrt(1.0 - x * x)) * r * r;
        grid->r_[tau - 1] = r;
        grid->w_[tau - 1] = w;
    }

    return std::shared_ptr<RadialGrid>(grid);
}
std::shared_ptr<RadialGrid> RadialGrid::build_treutler(int npoints, double alpha, int Z) {
    RadialGrid *grid = new RadialGrid();

    // Treutler/Ahlrichs 1995 mapping parameters
    // clang-format off
    static const std::vector<double> TreutlerEta =  { 1.0,
      0.800, 0.900,
      1.800, 1.400,                                                                       1.300, 1.100, 0.900, 0.900, 0.900, 0.900,
      1.400, 1.300,                                                                       1.300, 1.200, 1.100, 1.000, 1.000, 1.000,
      1.500, 1.400, 1.300, 1.200, 1.200, 1.200, 1.200, 1.200, 1.200, 1.100, 1.100, 1.100, 1.100, 1.000, 0.900, 0.900, 0.900, 0.900,
      2.000, 1.700, 1.500, 1.500, 1.350, 1.350, 1.250, 1.200, 1.250, 1.300, 1.500, 1.500, 1.300, 1.200, 1.200, 1.150, 1.150, 1.150,
      2.500, 2.200,
             2.500, 1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,
             1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500, 1.500,
      2.500, 2.100,
             3.685,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,1.500,
    };

    // clang-format on
    grid->scheme_ = "TREUTLER";
    grid->npoints_ = npoints;
    grid->alpha_ = alpha;
    grid->r_ = new double[npoints];
    grid->w_ = new double[npoints];

    double INVLN2 = TreutlerEta.data()[Z] / log(2.0);

    for (int tau = 1; tau <= npoints; tau++) {
        double x = cos(tau / (npoints + 1.0) * M_PI);
        double r = alpha * INVLN2 * pow(1.0 + x, 0.6) * log(2.0 / (1.0 - x));
        double temp = sin(tau / (npoints + 1.0) * M_PI);
        double w = M_PI / (npoints + 1.0) * temp * temp;
        w *= alpha * INVLN2 * (0.6 * pow(1.0 + x, 0.6 - 1.0) * log(2.0 / (1.0 - x)) + pow(1.0 + x, 0.6) / (1.0 - x));
        w *= 1.0 / sqrt(1.0 - x * x);
        w *= r * r;
        grid->r_[tau - 1] = r;
        grid->w_[tau - 1] = w;
    }

    return std::shared_ptr<RadialGrid>(grid);
}

/// Grid npoints to order map
std::map<int, int> SphericalGrid::lebedev_mapping_ = {
    {6,1}, {14,2}, {26,3}, {38,4}, {50,5}, {74,6}, {86,7}, {110,8}, {146,9},
    {170,10}, {194,11}, {230,12}, {266,13}, {302,14}, {350,15}, {434,17},
    {590,20}, {770,23}, {974,26}, {1202,29}, {1454,32}, {1730,35}, {2030,38},
    {2354,41}, {2702,44}, {3074,47}, {3470,50}, {3890,53}, {4334,56},
    {4802,59}, {5294,62}, {5810,65}
};

SphericalGrid::SphericalGrid() : npoints_(0) {}
SphericalGrid::~SphericalGrid() {
    if (npoints_) {
        delete[] x_;
        delete[] y_;
        delete[] z_;
        delete[] w_;
        delete[] phi_;
        delete[] theta_;
    }
}
void SphericalGrid::print(std::string out, int level) const {
    std::shared_ptr<psi::PsiOutStream> printer = (out == "outfile" ? outfile : std::make_shared<PsiOutStream>(out));
    if (level > 0) {
        printer->Printf("   => SphericalGrid: %s Scheme <=\n\n", scheme_.c_str());
        printer->Printf("      Points: %d\n", npoints_);
        printer->Printf("   %4s %24s %24s %24s %24s\n", "N", "X", "Y", "Z", "W");
        if (level > 1) {
            for (int i = 0; i < npoints_; i++) {
                printer->Printf("   %4d %24.16E %24.16E %24.16E %24.16E\n", i + 1, x_[i], y_[i], z_[i], w_[i]);
            }
        }
        printer->Printf("\n");
    }
}
void SphericalGrid::build_angles() {
    phi_ = new double[npoints_];
    theta_ = new double[npoints_];
    for (int i = 0; i < npoints_; i++) {
        double xv = x_[i];
        double yv = y_[i];
        double zv = z_[i];
        phi_[i] = atan2(yv, xv);
        theta_[i] = acos(zv / sqrt(xv * xv + yv * yv + zv * zv));
    }
}
std::shared_ptr<SphericalGrid> SphericalGrid::build(const std::string &scheme, int npoints, const MassPoint *points) {
    auto *s = new SphericalGrid();
    s->scheme_ = scheme;
    if (lebedev_mapping_.count(npoints)) {
        s->order_ = lebedev_mapping_.at(npoints);
    } else {
        s->order_ = -1;
    }
    s->npoints_ = npoints;

    s->x_ = new double[npoints];
    s->y_ = new double[npoints];
    s->z_ = new double[npoints];
    s->w_ = new double[npoints];

    for (int i = 0; i < npoints; i++) {
        s->x_[i] = points[i].x;
        s->y_[i] = points[i].y;
        s->z_[i] = points[i].z;
        s->w_[i] = points[i].w;
    }

    s->build_angles();
    return std::shared_ptr<SphericalGrid>(s);
}

void SphericalGrid::lebedev_error() {
    outfile->Printf("  ==> Valid Lebedev Grids <==\n\n");
    outfile->Printf("    L     2L+1   N   \n");
    outfile->Printf("    1     3      6   \n");
    outfile->Printf("    2     5      14  \n");
    outfile->Printf("    3     7      26  \n");
    outfile->Printf("    4     9      38  \n");
    outfile->Printf("    5     11     50  \n");
    outfile->Printf("    6     13     74  \n");
    outfile->Printf("    7     15     86  \n");
    outfile->Printf("    8     17     110 \n");
    outfile->Printf("    9     19     146 \n");
    outfile->Printf("    10    21     170 \n");
    outfile->Printf("    11    23     194 \n");
    outfile->Printf("    12    25     230 \n");
    outfile->Printf("    13    27     266 \n");
    outfile->Printf("    14    29     302 \n");
    outfile->Printf("    15    31     350 \n");
    outfile->Printf("    17    35     434 \n");
    outfile->Printf("    20    41     590 \n");
    outfile->Printf("    23    47     770 \n");
    outfile->Printf("    26    53     974 \n");
    outfile->Printf("    29    59     1202\n");
    outfile->Printf("    32    65     1454\n");
    outfile->Printf("    35    71     1730\n");
    outfile->Printf("    38    77     2030\n");
    outfile->Printf("    41    83     2354\n");
    outfile->Printf("    44    89     2702\n");
    outfile->Printf("    47    95     3074\n");
    outfile->Printf("    50    101    3470\n");
    outfile->Printf("    53    107    3890\n");
    outfile->Printf("    56    113    4334\n");
    outfile->Printf("    59    119    4802\n");
    outfile->Printf("    62    125    5294\n");
    outfile->Printf("    65    131    5810\n");
    outfile->Printf("\n");
    outfile->Printf("    In Soviet Russia, grid build you!\n\n");
    throw PSIEXCEPTION("SphericalGrid: Bad Lebedev number requested, see outfile for details.");
}
}  // namespace psi
