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

// Standalone test for PSIO::reserve. Without it, an entry can only grow while it
// is the last one in its file. Checks that a reserved entry can be written in
// pieces, in any order and with other entries added in between, and that
// reserving never harms the data that is already in the file.

#include <algorithm>
#include <csignal>
#include <cstddef>
#include <exception>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

// _WIN32 rather than _MSC_VER, because MinGW does not have this header either
#ifndef _WIN32
#include <sys/resource.h>
#endif

#include "psi4/libpsio/psio.h"
#include "psi4/libpsio/psio.hpp"

namespace {

using namespace psi;

const size_t unit = 84;
bool g_failed = false;

void check(bool cond, const std::string &what) {
    if (!cond) {
        std::cerr << "  FAIL: " << what << "\n";
        g_failed = true;
    }
}

// Runs f and returns the number of the PSIO error that it raises: 0 if there is
// none, and -1 for any other exception.
template <typename F>
int error_in(F f) {
    try {
        f();
    } catch (const std::exception &e) {
        const std::string message = e.what(), tag = "PSIO_ERROR: ";
        const auto pos = message.find(tag);
        return pos == std::string::npos ? -1 : std::stoi(message.substr(pos + tag.size()));
    }
    return 0;
}

// Runs a test. An error that it does not expect itself is a failure, and its file
// is removed in any case.
template <typename F>
void run(const std::string &name, F test) {
    const auto error = error_in(test);
    check(error == 0, name + " stopped with error " + std::to_string(error));
    auto psio = PSIO::shared_object();
    if (psio->open_check(unit)) psio->close(unit, /*keep*/ 0);
}

// The contents of an entry, as rows that are written one at a time. The data is
// random, so that a row cannot be mistaken for another one or for a shifted one.
using Rows = std::vector<std::vector<char>>;

Rows make_rows(size_t nrow, size_t nbytes, unsigned seed) {
    std::mt19937 generator(seed);
    Rows rows(nrow, std::vector<char>(nbytes));
    for (auto &row : rows)
        for (auto &byte : row) byte = static_cast<char>(generator() & 0xff);
    return rows;
}

void write_row(const std::string &key, Rows &rows, size_t r) {
    const auto start = psio_get_address(PSIO_ZERO, r * rows[r].size());
    psio_address end;
    PSIO::shared_object()->write(unit, key.c_str(), rows[r].data(), rows[r].size(), start, &end);
}

void check_rows(const std::string &key, const Rows &rows, const std::string &when) {
    for (size_t r = 0; r < rows.size(); ++r) {
        const auto start = psio_get_address(PSIO_ZERO, r * rows[r].size());
        psio_address end;
        std::vector<char> got(rows[r].size());
        const auto error =
            error_in([&] { PSIO::shared_object()->read(unit, key.c_str(), got.data(), got.size(), start, &end); });
        check(error == 0 && got == rows[r], "row " + std::to_string(r) + " of " + key + " is intact " + when);
    }
}

// Writes A and B in turns, a few rows at a time, like two quantities that are
// computed together in batches.
void write_in_turns(Rows &a, Rows &b) {
    const size_t batch = 4;
    for (size_t first = 0; first < a.size(); first += batch) {
        const auto last = std::min(first + batch, a.size());
        for (auto r = first; r < last; ++r) write_row("A", a, r);
        for (auto r = first; r < last; ++r) write_row("B", b, r);
    }
}

void test_write_in_turns(size_t nbytes) {
    auto psio = PSIO::shared_object();
    auto a = make_rows(9, nbytes, 1);
    auto b = make_rows(9, nbytes, 2);
    const auto label = "with " + std::to_string(nbytes) + "-byte rows";

    // write() alone cannot do this, which is why reserve() exists
    psio->open(unit, PSIO_OPEN_NEW);
    check(error_in([&] { write_in_turns(a, b); }) == PSIO_ERROR_BLKEND, "A cannot grow behind B " + label);
    psio->close(unit, /*keep*/ 0);

    psio->open(unit, PSIO_OPEN_NEW);
    psio->reserve(unit, "A", a.size() * nbytes);
    check(error_in([&] { write_in_turns(a, b); }) == 0, "A and B are written in turns " + label);
    psio->close(unit, /*keep*/ 1);

    psio->open(unit, PSIO_OPEN_OLD);
    check_rows("A", a, label);
    check_rows("B", b, label);
}

void test_any_order() {
    auto psio = PSIO::shared_object();
    const size_t nrow = 5, nbytes = 30000;
    const std::vector<std::string> keys = {"A", "B", "C"};
    std::vector<Rows> data;
    for (unsigned i = 0; i < keys.size(); ++i) data.push_back(make_rows(nrow, nbytes, i));

    psio->open(unit, PSIO_OPEN_NEW);
    check(error_in([&] { write_row("A", data[0], nrow - 1); }) == PSIO_ERROR_BLKSTART,
          "the last row cannot be written first without reserve");

    // Several entries reserved in a row, then filled backwards and in turns
    for (const auto &key : keys) psio->reserve(unit, key, nrow * nbytes);
    for (size_t r = nrow; r-- > 0;)
        for (size_t i = 0; i < keys.size(); ++i) write_row(keys[i], data[i], r);
    for (size_t i = 0; i < keys.size(); ++i) check_rows(keys[i], data[i], "after writing backwards");
}

void test_existing_data() {
    auto psio = PSIO::shared_object();
    const size_t nbytes = 30000;
    auto a = make_rows(6, nbytes, 1);
    auto b = make_rows(6, nbytes, 2);
    const Rows first_half(a.begin(), a.begin() + 3);

    // The first half of A is there. Reserving no more than that changes nothing.
    psio->open(unit, PSIO_OPEN_NEW);
    for (size_t r = 0; r < 3; ++r) write_row("A", a, r);
    for (const size_t nrow : {1, 3}) {
        psio->reserve(unit, "A", nrow * nbytes);
        check_rows("A", first_half, "after reserving " + std::to_string(nrow) + " of its 3 rows");
    }

    // Reserving more adds space behind the rows that are there
    psio->reserve(unit, "A", 6 * nbytes);
    for (size_t r = 0; r < 6; ++r) write_row("B", b, r);
    for (size_t r = 3; r < 6; ++r) write_row("A", a, r);
    check_rows("A", a, "after extending A");
    check_rows("B", b, "after extending A");

    // Now that B is behind it, A can still be reserved again, but not extended
    for (const size_t nrow : {1, 6}) psio->reserve(unit, "A", nrow * nbytes);
    check(error_in([&] { psio->reserve(unit, "A", 6 * nbytes + 1); }) == PSIO_ERROR_BLKEND, "A cannot run into B");
    psio->close(unit, /*keep*/ 1);

    psio->open(unit, PSIO_OPEN_OLD);
    check_rows("A", a, "after a refused reservation");
    check_rows("B", b, "after a refused reservation");
}

void test_reopen_before_writing() {
    auto psio = PSIO::shared_object();
    const size_t nbytes = 30000;
    auto a = make_rows(5, nbytes, 1);
    auto b = make_rows(5, nbytes, 2);

    psio->open(unit, PSIO_OPEN_NEW);
    psio->reserve(unit, "A", a.size() * nbytes);
    check(psio->tocentry_exists(unit, "A"), "A exists as soon as it is reserved");
    psio->close(unit, /*keep*/ 1);

    psio->open(unit, PSIO_OPEN_OLD);
    check(psio->tocentry_exists(unit, "A"), "the reservation is saved in the file");
    for (size_t r = 0; r < b.size(); ++r) write_row("B", b, r);
    for (size_t r = 0; r < a.size(); ++r) write_row("A", a, r);
    check_rows("A", a, "after reopening");
    check_rows("B", b, "after reopening");
}

void test_read_before_writing() {
    auto psio = PSIO::shared_object();
    const size_t nbytes = 30000;
    auto a = make_rows(1, nbytes, 1);
    auto b = make_rows(1, nbytes, 2);

    // Reads the first nrow rows of an entry. Only row 0 ever gets written, so the contents of the others are undefined.
    const auto read_error = [&](const std::string &key, size_t nrow) {
        std::vector<char> got(nrow * nbytes);
        return error_in([&] { psio->read_entry(unit, key, got.data(), got.size()); });
    };

    psio->open(unit, PSIO_OPEN_NEW);
    psio->reserve(unit, "A", 2 * nbytes);
    check(read_error("A", 2) == 0, "A can be read before it is written");
    write_row("A", a, 0);
    psio->reserve(unit, "A", 3 * nbytes);
    check(read_error("A", 3) == 0, "A can be read after extending it");
    psio->rehash(unit);
    check(read_error("A", 3) == 0, "A can be read after reopening the file");

    // An entry can also be empty
    psio->reserve(unit, "Empty", 0);
    psio->reserve(unit, "B", nbytes);
    check(read_error("B", 1) == 0, "B can be read before it is written");
    write_row("B", b, 0);
    check(read_error("A", 3) == 0, "A can be read with other entries behind it");
    check_rows("A", a, "with other entries behind it");
    check_rows("B", b, "behind other entries");
}

void test_too_large() {
    auto psio = PSIO::shared_object();
    const size_t nbytes = 30000;
    auto a = make_rows(3, nbytes, 1);
    auto b = make_rows(3, nbytes, 2);

    // No file can be this large. The first size is what a small negative number turns into.
    psio->open(unit, PSIO_OPEN_NEW);
    for (size_t r = 0; r < a.size(); ++r) write_row("A", a, r);
    for (const size_t huge : {static_cast<size_t>(-8), std::numeric_limits<size_t>::max() / 2})
        for (const std::string key : {"A", "B"})
            check(error_in([&] { psio->reserve(unit, key, huge); }) == PSIO_ERROR_BLKSIZ,
                  key + " cannot have " + std::to_string(huge) + " bytes");

#ifndef _WIN32
    // Here a limit on the file size stands in for a file system that cannot make the file long enough
    const size_t max_size = 1000000000;
    rlimit old_limit;
    getrlimit(RLIMIT_FSIZE, &old_limit);
    const rlimit limit = {max_size, old_limit.rlim_max};
    std::signal(SIGXFSZ, SIG_IGN);
    setrlimit(RLIMIT_FSIZE, &limit);
    for (const std::string key : {"A", "B"})
        check(error_in([&] { psio->reserve(unit, key, 2 * max_size); }) == PSIO_ERROR_WRITE,
              key + " cannot go beyond the limit");
    setrlimit(RLIMIT_FSIZE, &old_limit);
#endif
    check(!psio->tocentry_exists(unit, "B"), "a refused reservation does not add an entry");

    // The file can still be used
    for (size_t r = 0; r < b.size(); ++r) write_row("B", b, r);
    psio->close(unit, /*keep*/ 1);

    psio->open(unit, PSIO_OPEN_OLD);
    check_rows("A", a, "after reservations that are too large");
    check_rows("B", b, "after reservations that are too large");
}

void test_failed_seek() {
    auto psio = PSIO::shared_object();
    char byte = 1;
    psio->open(unit, PSIO_OPEN_NEW);
    for (const std::string key : {"A", "B"}) psio->write_entry(unit, key, &byte, 1);

    // Give B an address that cannot be reached, so that the TOC cannot be saved. psio_error() tries to save the TOC
    // too, which must not go on forever.
    auto entry = psio->tocscan(unit, "B");
    const auto address = entry->sadd;
    entry->sadd.offset = std::numeric_limits<size_t>::max() / 2 + 1;
    check(error_in([&] { psio->tocwrite(unit); }) == PSIO_ERROR_LSEEK, "a failed seek is reported");
    entry->sadd = address;
}

void test_closed_unit() {
    auto psio = PSIO::shared_object();
    check(error_in([&] { psio->reserve(unit, "A", 8); }) == PSIO_ERROR_UNOPENED, "the unit has to be open");
    check(!psio->exists(unit), "no file is left behind");
}

}  // namespace

int main() {
    psio_init();
    std::cerr << "This test provokes PSIO errors, so the messages about them are expected.\n";

    // Rows shorter than a page, of exactly one page, and spanning several pages
    for (const size_t nbytes : {800, PSIO_PAGELEN, 2 * PSIO_PAGELEN + 137})
        run("test_write_in_turns", [&] { test_write_in_turns(nbytes); });
    run("test_any_order", test_any_order);
    run("test_existing_data", test_existing_data);
    run("test_reopen_before_writing", test_reopen_before_writing);
    run("test_read_before_writing", test_read_before_writing);
    run("test_too_large", test_too_large);
    run("test_failed_seek", test_failed_seek);
    run("test_closed_unit", test_closed_unit);

    if (g_failed) {
        std::cerr << "psio_reserve: FAILED\n";
        return 1;
    }
    std::cout << "psio_reserve: all checks passed\n";
    return 0;
}
