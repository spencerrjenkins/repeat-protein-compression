/**
 * @file cif.h
 * @brief Lossless decomposition of a PDBx/mmCIF file into a columnar atom table.
 *
 * A file is split into three parts: the text before the first atom_site row,
 * the rows of the `_atom_site` loop, and the text after the last row.  Rows are
 * parsed into typed columns.  The column-oriented layout follows the rationale
 * of MMTF (Bradley et al., 2017) and BinaryCIF (Sehnal et al., 2020), namely
 * that like values compress better when stored together.
 *
 * Byte exactness: parsing records enough layout information to regenerate every
 * row exactly, and cif_parse() verifies this by construction.  A token that
 * cannot be regenerated from its parsed value (for example "-0.000") is stored
 * as an explicit exception.  Files whose layout cannot be reproduced are
 * rejected, and the container then falls back to whole-file byte coding.
 */
#ifndef RPZ_CIF_H
#define RPZ_CIF_H

#include <stddef.h>
#include <stdint.h>

#include "bytebuf.h"

/** Storage class of a column. */
typedef enum {
    COL_DICT,    /**< Tokens replaced by indices into a per-column dictionary. */
    COL_AP,      /**< Canonical integers forming an arithmetic progression. */
    COL_FIXED    /**< Fixed-point decimal values with a constant digit count. */
} ColumnKind;

/** Semantic role of a column, resolved from its mmCIF item name. */
typedef enum {
    ROLE_OTHER = 0,
    ROLE_X, ROLE_Y, ROLE_Z,
    ROLE_B, ROLE_OCCUPANCY,
    ROLE_ATOM_NAME, ROLE_COMP, ROLE_ASYM, ROLE_SEQ, ROLE_AUTH_SEQ,
    ROLE_INS, ROLE_ALT, ROLE_MODEL, ROLE_ELEMENT
} ColumnRole;

/** A raw token overriding the regenerated text of one cell. */
typedef struct {
    uint32_t row;  /**< Row index. */
    uint32_t off;  /**< Offset of the raw text in Column.exc_pool. */
    uint32_t len;  /**< Length of the raw text. */
} CellException;

/** One column of the atom table. */
typedef struct {
    char *name;            /**< Item name, e.g. "_atom_site.Cartn_x". */
    ColumnKind kind;       /**< Storage class. */
    ColumnRole role;       /**< Semantic role. */
    int32_t *values;       /**< nrows values: dictionary index or fixed-point. */
    /* COL_AP */
    int64_t ap_start;      /**< First value of the progression. */
    int64_t ap_step;       /**< Common difference. */
    /* COL_FIXED */
    int decimals;          /**< Digits after the decimal point. */
    CellException *exc;    /**< Exceptions, ascending by row. */
    size_t nexc;           /**< Number of exceptions. */
    ByteBuf exc_pool;      /**< Text of the exceptions. */
    /* COL_DICT */
    char **dict;           /**< Dictionary tokens, NUL-terminated. */
    uint32_t ndict;        /**< Number of dictionary tokens. */
    /* Layout */
    int width;             /**< Longest rendered token in the column. */
} Column;

/** Row layout schemes that can be regenerated without per-row information. */
typedef enum {
    LAYOUT_ALIGNED = 0,        /**< Padded to column width, trailing separator. */
    LAYOUT_ALIGNED_NOTRAIL = 1,/**< Padded, nothing after the last column. */
    LAYOUT_SINGLE = 2,         /**< Single spaces, trailing separator. */
    LAYOUT_SINGLE_NOTRAIL = 3  /**< Single spaces, nothing after last column. */
} RowLayout;

/** A parsed mmCIF file. */
typedef struct {
    const uint8_t *prefix;  /**< Bytes preceding the first row (not owned). */
    size_t prefix_len;      /**< Length of the prefix. */
    const uint8_t *suffix;  /**< Bytes following the last row (not owned). */
    size_t suffix_len;      /**< Length of the suffix. */
    size_t nrows;           /**< Number of atom rows. */
    int ncols;              /**< Number of columns. */
    Column *cols;           /**< Column array. */
    RowLayout layout;       /**< Row layout scheme. */
} AtomTable;

/**
 * Parse an mmCIF buffer.
 *
 * @param data Input bytes; must outlive the table.
 * @param len  Input length.
 * @param t    Receives the parsed table on success.
 * @return 1 on success; 0 when the file is outside the supported subset, in
 *         which case nothing needs to be released.
 */
int cif_parse(const uint8_t *data, size_t len, AtomTable *t);

/**
 * Parse values for comparison only, without requiring that the row whitespace
 * regenerates.  Lossy decoding keeps the padding of the original file, so rounding that
 * shortens the widest token of a column gives a valid file that cif_parse() declines.
 * The table must not be rendered in place of the input.
 */
int cif_parse_values(const uint8_t *data, size_t len, AtomTable *t);

/** Render a table back to mmCIF bytes, appending prefix, rows and suffix. */
void cif_render(const AtomTable *t, ByteBuf *out);

/** Index of the first column with the given role, or -1 when absent. */
int cif_find_role(const AtomTable *t, ColumnRole role);

/** Release everything owned by the table. */
void cif_free(AtomTable *t);

/** Resolve a column role from its item name (exposed for the decoder). */
ColumnRole cif_role_from_name(const char *name);

/** Parse a fixed-decimal token.  Returns 1 when v formats back to exactly it. */
int cif_parse_fixed(const char *s, size_t n, int decimals, int32_t *v);

/** Format a fixed-point value, returning the rendered length. */
size_t cif_format_fixed(int32_t v, int decimals, char *dst);

#endif /* RPZ_CIF_H */
