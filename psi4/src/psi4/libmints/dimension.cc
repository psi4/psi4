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

#include "dimension.h"

#include <algorithm>
#include <limits>
#include <numeric>
#include <string>

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

namespace psi {
Dimension::Dimension() : name_("(empty)") {}
Dimension::Dimension(size_t n, const std::string& name/* = ""*/) : name_(name), blocks_(n, 0) {}
Dimension::Dimension(const std::vector<size_t>& v) : blocks_(v) {}

void Dimension::init(size_t n, const std::string& name/* = ""*/) {
    name_ = name;
    blocks_.assign(n, 0);
}

size_t Dimension::sum() const {
    size_t total = 0;
    for (auto n : blocks_) {
        if (n > std::numeric_limits<size_t>::max() - total) throw PSIEXCEPTION("Dimension sum overflow.");
        total += n;
    }
    return total;
}

int Dimension::int_block(size_t h) const {
    if (blocks_[h] > std::numeric_limits<int>::max()) throw PSIEXCEPTION("Dimension block exceeds INT_MAX.");
    return static_cast<int>(blocks_[h]);
}

std::vector<int> Dimension::int_blocks() const {
    if (sum() > std::numeric_limits<int>::max()) throw PSIEXCEPTION("Dimension exceeds the integer orbital limit.");
    return {begin(), end()};
}
size_t Dimension::max() const { return blocks_.empty() ? 0 : *(std::max_element(blocks_.begin(), blocks_.end())); }

void Dimension::zero() { std::fill(blocks_.begin(), blocks_.end(), 0); }
void Dimension::fill(size_t v) { std::fill(blocks_.begin(), blocks_.end(), v); }

void Dimension::print() const {
    outfile->Printf("  %s (n = %zu): ", name_.c_str(), n());
    for (auto ni : blocks_) {
        outfile->Printf("%zu  ", ni);
    }
    outfile->Printf("\n");
}

Dimension& Dimension::operator=(const int* other) {
    for (size_t i = 0; i < n(); ++i) {
        if (other[i] < 0) throw PSIEXCEPTION("Negative Dimension block.");
        blocks_[i] = other[i];
    }
    return *this;
}

Dimension& Dimension::operator+=(const Dimension& b) {
    if (n() == b.n()) {
        for (size_t i = 0; i < n(); ++i)
            if (b[i] > std::numeric_limits<size_t>::max() - blocks_[i]) throw PSIEXCEPTION("Dimension arithmetic out of range.");
        for (size_t i = 0; i < n(); ++i) blocks_[i] += b[i];
    } else {
        std::string msg = "Dimension operator+=: adding operators of different size (" + std::to_string(n()) + " and " +
                          std::to_string(b.n()) + ")";
        throw PSIEXCEPTION(msg);
    }

    return *this;
}

Dimension& Dimension::operator-=(const Dimension& b) {
    if (n() == b.n()) {
        for (size_t i = 0; i < n(); ++i)
            if (blocks_[i] < b[i]) throw PSIEXCEPTION("Dimension arithmetic out of range.");
        for (size_t i = 0; i < n(); ++i) blocks_[i] -= b[i];
    } else {
        std::string msg = "Dimension operator-=: subtracting operators of different size (" + std::to_string(n()) +
                          " and " + std::to_string(b.n()) + ")";
        throw PSIEXCEPTION(msg);
    }

    return *this;
}

PSI_API bool operator==(const Dimension& a, const Dimension& b) { return (a.blocks_ == b.blocks_); }
PSI_API bool operator!=(const Dimension& a, const Dimension& b) { return !operator==(a, b); }

PSI_API Dimension operator+(const Dimension& a, const Dimension& b) {
    Dimension result = a;
    result += b;
    return result;
}

PSI_API Dimension operator-(const Dimension& a, const Dimension& b) {
    Dimension result = a;
    result -= b;
    return result;
}

Slice::Slice(const Dimension& begin, const Dimension& end) : begin_(begin), end_(end) { validate_slice(); }
Slice::Slice(const Slice& other) : begin_(other.begin()), end_(other.end()) { validate_slice(); }

Slice& Slice::operator+=(const Dimension& increment) {
    begin_ += increment;
    end_ += increment;
    validate_slice();
    return *this;
}

bool Slice::validate_slice() {
    bool valid = true;
    std::string msg;
    if (begin_.n() != end_.n()) {
        valid = false;
        msg = "Invalid Slice: begin and end Dimension objects have different size.";
        begin_.print();
        end_.print();
        throw PSIEXCEPTION(msg);
    }

    // Check that begin[h] >= 0 and end[h] >= begin[h]
    for (size_t h = 0, max_h = begin_.n(); h < max_h; h++) {
        if (end_[h] < begin_[h]) {
            valid = false;
            msg = "Invalid Slice: element " + std::to_string(h) +
                  " has end less than begin.";
            break;
        }
    }
    if (!valid) {
        begin_.print();
        end_.print();
        throw PSIEXCEPTION(msg);
    }
    return valid;
}
}  // namespace psi
