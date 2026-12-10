/**
 * @file meta.h
 * @brief Coding of the non-coordinate columns of the atom table.
 *
 * Strategies differ only in coordinate prediction: all of them share this
 * metadata layer, so metadata cannot confound the comparison.
 *
 * Columns are coded row by row.  Each cell is first tried against a short list of
 * candidates; only a total miss codes a dictionary index explicitly.  Candidates
 * are the value seen last in a similar context, the value in the row aligned by a
 * row-level copy expert (Cao et al., 2007), the previous row's value, its integer
 * successor, and the next dictionary token not yet used.
 */
#ifndef RPZ_META_H
#define RPZ_META_H

#include <stdint.h>

#include "cif.h"
#include "rangecoder.h"

/**
 * Encode or decode every dictionary column.  When decoding, dictionaries must be
 * populated and value arrays allocated.
 *
 * @param rc         Arithmetic coder; its direction selects the operation.
 * @param t          Atom table.
 * @param match_row  Receives nrows entries: for each row, the row aligned to it by
 *                   the copy expert, or -1.
 */
void meta_code_columns(RcCoder *rc, AtomTable *t, int32_t *match_row);

/**
 * Encode or decode the B-factor column, if the table has a fixed-point one.  Needs
 * the columns and match_row produced by meta_code_columns().
 */
void meta_code_bfactors(RcCoder *rc, AtomTable *t, const int32_t *match_row);

#endif /* RPZ_META_H */
