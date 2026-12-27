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

/*!
 \file
 \ingroup PSIO
 */

#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include "psi4/pragma.h"
#include <memory>
#include "psi4/libpsio/psio.h"
#include "psi4/libpsio/psio.hpp"

namespace psi {

psio_address PSIO::prepare_write(const size_t unit, const char* key, const size_t size, const psio_address& start) {
    psio_ud *this_unit;
    psio_tocentry *this_entry, *last_entry;
    psio_address start_toc, start_data, end_data; /* global addresses */
    size_t tocentry_size;
    int dirty = 0;

    this_unit = &(psio_unit[unit]);

    /* Find the entry in the TOC */
    this_entry = tocscan(unit, key);

    tocentry_size = sizeof(psio_tocentry) - 2 * sizeof(psio_tocentry *);

    if (this_entry == nullptr) { /* New TOC entry */
        if (start.page || start.offset) psio_error(unit, PSIO_ERROR_BLKSTART);

        dirty = 1; /* set flag for writing the TOC header */

        this_entry = (psio_tocentry *)malloc(sizeof(psio_tocentry));
        ::strncpy(this_entry->key, key, PSIO_KEYLEN);
        this_entry->key[PSIO_KEYLEN - 1] = '\0';
        this_entry->next = nullptr;
        this_entry->last = nullptr;

        /* Compute the global address of the new entry */
        if (!(this_unit->toclen)) { /* First TOC entry */
            this_entry->sadd.page = 0;
            this_entry->sadd.offset = sizeof(size_t); /* offset for the toclen value stored first */
            this_unit->toc = this_entry;
        } else { /* Use ending address from last TOC entry */
            last_entry = toclast(unit);
            this_entry->sadd = last_entry->eadd;
            last_entry->next = this_entry;
            this_entry->last = last_entry;
        }

        /* compute important global addresses for the entry */
        start_toc = this_entry->sadd;
        start_data = psio_get_address(start_toc, tocentry_size);
        start_data = psio_get_global_address(start_data, start);
        end_data = psio_get_address(start_data, size);

        /* Set the end address for this_entry */
        this_entry->eadd = end_data;

        /* Update the unit's TOC stats */
        this_unit->toclen++;
        wt_toclen(unit, this_unit->toclen);
    } else { /* Old TOC entry */

        /* Compute the global starting page and offset for the block */
        start_toc = this_entry->sadd;
        start_data = psio_get_address(start_toc, tocentry_size);
        start_data = psio_get_global_address(start_data, start);

        /* Make sure this block doesn't start past the end of the entry */
        if (start_data.page > this_entry->eadd.page)
            psio_error(unit, PSIO_ERROR_BLKSTART);
        else if ((start_data.page == this_entry->eadd.page) && (start_data.offset > this_entry->eadd.offset))
            psio_error(unit, PSIO_ERROR_BLKSTART);

        /* Compute the new global ending address for the entry, if necessary */
        end_data = psio_get_address(start_data, size);
        if (end_data.page > this_entry->eadd.page) {
            if (this_entry->next != nullptr) {
                fprintf(stderr, "PSIO_ERROR: Attempt to write into next entry: %zu, %s\n", unit, key);
                psio_error(unit, PSIO_ERROR_BLKEND);
            }
            this_entry->eadd = end_data;
            dirty = 1; /* set flag for writing the TOC header */
        } else if ((end_data.page == this_entry->eadd.page) && (end_data.offset > this_entry->eadd.offset)) {
            if (this_entry->next != nullptr) {
                fprintf(stderr, "PSIO_ERROR: Attempt to write into next entry: %zu, %s\n", unit, key);
                psio_error(unit, PSIO_ERROR_BLKEND);
            }
            this_entry->eadd = end_data;
            dirty = 1; /* set flag for writing the TOC header */
        }
    }

    if (dirty) /* Need to first write/update the TOC header for this record */
        rw(unit, (char *)this_entry, start_toc, tocentry_size, 1);

    return start_data;
}

void PSIO::write(size_t unit, const char *key, char *buffer, size_t size, psio_address start, psio_address *end) {
    const auto start_data = prepare_write(unit, key, size, start);

    /* Update end (an entry-relative address) for the caller */
    *end = psio_get_address(start, size);

    /* Now write the actual data to the unit */
    rw(unit, buffer, start_data, size, 1);

#ifdef PSIO_STATS
    psio_writlen[unit] += size;
#endif
}

void PSIO::reserve(const size_t unit, const char* const key, const size_t size) {
    if (!open_check(unit)) psio_error(unit, PSIO_ERROR_UNOPENED);

    // Only the last entry can grow. If another one follows, prepare_write() refuses a size that does not fit.
    const auto *const this_entry = tocscan(unit, key);
    if (this_entry == nullptr || this_entry->next == nullptr) {
        // Compute the global address at which the entry will end
        psio_address start_toc = {0, sizeof(size_t)};  // the first entry follows the toclen value stored first
        if (this_entry != nullptr)
            start_toc = this_entry->sadd;
        else if (psio_unit[unit].toclen)
            start_toc = toclast(unit)->eadd;
        const auto start_data = psio_get_address(start_toc, sizeof(psio_tocentry) - 2 * sizeof(psio_tocentry *));
        const auto end_data = psio_get_address(start_data, size);
        const size_t end_offset = end_data.page * PSIO_PAGELEN + end_data.offset;

        // Refuse a size that the file system cannot handle while the TOC is still unchanged. Otherwise, the next entry
        // would start at an address that cannot be reached, and from then on the TOC could not be saved either.
        const auto stream = psio_unit[unit].stream;
        constexpr size_t max_page = std::numeric_limits<std::int64_t>::max() / PSIO_PAGELEN;
        if (end_data.page > max_page || SYSTEM_LSEEK(stream, end_offset, SEEK_SET) == -1) {
            const std::string errmsg = "Cannot reserve " + std::to_string(size) + " bytes for TOC entry " + key +
                                       ", unit " + std::to_string(unit) +
                                       ". The file would be too large for the file system.";
            psio_error(unit, PSIO_ERROR_BLKSIZ, errmsg);
        }

        // Make the file long enough for the whole entry. Otherwise, reading space that is not written yet would fail as
        // long as the entry is the last one, because the file would end before the entry does.
        const auto file_size = SYSTEM_LSEEK(stream, 0, SEEK_END);
        const int saved_errno = errno;
        if (file_size == -1) {
            const std::string errmsg =
                psio_compose_err_msg("LSEEK failed.", "Cannot seek to the end of the file", unit, saved_errno);
            psio_error(unit, PSIO_ERROR_LSEEK, errmsg);
        }
        if (size > 0 && static_cast<size_t>(file_size) < end_offset) {
            char last_byte = 0;
            rw(unit, &last_byte, psio_get_address(start_data, size - 1), 1, 1);
        }
    }

    prepare_write(unit, key, size, PSIO_ZERO);
}

/*!
 ** PSIO_WRITE(): Writes data to a TOC entry in a PSI file.
 **
 **  \param unit    = The PSI unit number used to identify the file to all read
 **                   and write functions.
 **  \param key     = The TOC keyword identifying the desired entry.
 **  \param buffer  = The buffer from which the data is written.
 **  \param size    = The number of bytes to write.
 **  \param start   = The entry-relative starting page/offset to write the data.
 **  \param end     = A pointer to the entry-relative page/offset for the next
 **                   byte after the end of the write request.
 **
 ** \ingroup PSIO
 */

int psio_write(size_t unit, const char *key, char *buffer, size_t size, psio_address start, psio_address *end) {
    _default_psio_lib_->write(unit, key, buffer, size, start, end);
    return 1;
}

}  // namespace psi
