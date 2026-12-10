/**
 * @file cif.c
 * @brief mmCIF atom_site parser and regenerator.
 *
 * Input is untrusted: every scan is bounded by the buffer length, and anything
 * outside the supported subset (multi-line text values in atom rows, several
 * atom_site loops, jagged rows, more than 2^31 rows) makes the parser decline
 * the file rather than guess.
 */
#include "cif.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rpz_common.h"

/** Open-addressing hash table mapping token text to dictionary index. */
typedef struct {
    uint32_t *slots;  /**< 0 = empty; otherwise index + 1. */
    uint32_t mask;    /**< Table size minus one. */
} TokenIndex;

static uint64_t hash_token(const char *s, size_t n)
{
    uint64_t h = UINT64_C(14695981039346656037); /* FNV-1a */
    for (size_t i = 0; i < n; i++) {
        h = (h ^ (uint8_t)s[i]) * UINT64_C(1099511628211);
    }
    return h;
}

static void dict_grow_index(TokenIndex *idx, const Column *c)
{
    uint32_t size = (idx->mask + 1U) * 2U;
    uint32_t *slots = rpz_calloc(size, sizeof(uint32_t));
    for (uint32_t i = 0; i < c->ndict; i++) {
        const char *tok = c->dict[i];
        uint32_t h = (uint32_t)hash_token(tok, strlen(tok)) & (size - 1U);
        while (slots[h] != 0) {
            h = (h + 1U) & (size - 1U);
        }
        slots[h] = i + 1U;
    }
    free(idx->slots);
    idx->slots = slots;
    idx->mask = size - 1U;
}

/** Return the dictionary index of a token, inserting it when new. */
static uint32_t dict_intern(Column *c, TokenIndex *idx, const char *s, size_t n)
{
    uint32_t h = (uint32_t)hash_token(s, n) & idx->mask;
    while (idx->slots[h] != 0) {
        uint32_t i = idx->slots[h] - 1U;
        if (strncmp(c->dict[i], s, n) == 0 && c->dict[i][n] == '\0') {
            return i;
        }
        h = (h + 1U) & idx->mask;
    }
    if ((c->ndict & (c->ndict - 1U)) == 0) { /* capacity doubles at powers of 2 */
        size_t cap = c->ndict == 0 ? 1 : (size_t)c->ndict * 2U;
        c->dict = rpz_realloc(c->dict, cap * sizeof(char *));
    }
    c->dict[c->ndict] = rpz_strndup(s, n);
    idx->slots[h] = c->ndict + 1U;
    uint32_t id = c->ndict++;
    if ((uint64_t)c->ndict * 2U > (uint64_t)idx->mask) {
        dict_grow_index(idx, c);
    }
    return id;
}

ColumnRole cif_role_from_name(const char *name)
{
    static const struct {
        const char *item;
        ColumnRole role;
    } map[] = {
        {"_atom_site.Cartn_x", ROLE_X},
        {"_atom_site.Cartn_y", ROLE_Y},
        {"_atom_site.Cartn_z", ROLE_Z},
        {"_atom_site.B_iso_or_equiv", ROLE_B},
        {"_atom_site.occupancy", ROLE_OCCUPANCY},
        {"_atom_site.label_atom_id", ROLE_ATOM_NAME},
        {"_atom_site.label_comp_id", ROLE_COMP},
        {"_atom_site.label_asym_id", ROLE_ASYM},
        {"_atom_site.label_seq_id", ROLE_SEQ},
        {"_atom_site.auth_seq_id", ROLE_AUTH_SEQ},
        {"_atom_site.pdbx_PDB_ins_code", ROLE_INS},
        {"_atom_site.label_alt_id", ROLE_ALT},
        {"_atom_site.pdbx_PDB_model_num", ROLE_MODEL},
        {"_atom_site.type_symbol", ROLE_ELEMENT},
    };
    for (size_t i = 0; i < sizeof(map) / sizeof(map[0]); i++) {
        if (strcmp(name, map[i].item) == 0) {
            return map[i].role;
        }
    }
    return ROLE_OTHER;
}

int cif_find_role(const AtomTable *t, ColumnRole role)
{
    for (int i = 0; i < t->ncols; i++) {
        if (t->cols[i].role == role) {
            return i;
        }
    }
    return -1;
}

int cif_parse_fixed(const char *s, size_t n, int decimals, int32_t *v)
{
    size_t i = 0;
    int negative = 0;
    if (i < n && s[i] == '-') {
        negative = 1;
        i++;
    }
    size_t int_start = i;
    int64_t value = 0;
    while (i < n && s[i] >= '0' && s[i] <= '9') {
        value = value * 10 + (s[i] - '0');
        if (value > INT64_C(1000000000000)) {
            return 0;
        }
        i++;
    }
    size_t int_digits = i - int_start;
    if (int_digits == 0 || (int_digits > 1 && s[int_start] == '0')) {
        return 0; /* no integer part, or a non-canonical leading zero */
    }
    if (decimals > 0) {
        if (i >= n || s[i] != '.') {
            return 0;
        }
        i++;
        for (int d = 0; d < decimals; d++) {
            if (i >= n || s[i] < '0' || s[i] > '9') {
                return 0;
            }
            value = value * 10 + (s[i] - '0');
            if (value > INT64_C(1000000000000)) {
                return 0;
            }
            i++;
        }
    }
    if (i != n || value > INT32_MAX || (negative && value == 0)) {
        return 0;
    }
    *v = (int32_t)(negative ? -value : value);
    return 1;
}

size_t cif_format_fixed(int32_t v, int decimals, char *dst)
{
    char tmp[32];
    int len = 0;
    uint32_t u = v < 0 ? 0U - (uint32_t)v : (uint32_t)v;
    int digits = 0;
    while (u != 0 || digits <= decimals) {
        if (digits == decimals && decimals > 0) {
            tmp[len++] = '.';
        }
        tmp[len++] = (char)('0' + u % 10U);
        u /= 10U;
        digits++;
    }
    size_t out = 0;
    if (v < 0) {
        dst[out++] = '-';
    }
    while (len > 0) {
        dst[out++] = tmp[--len];
    }
    return out;
}

/** Bounds of one token within a row. */
typedef struct {
    const char *start;
    size_t len;
} Token;

/**
 * Split a row into tokens.  Handles CIF single and double quotes, where a
 * closing quote only counts when followed by whitespace or the end of the row.
 * @return The number of tokens, or -1 if there are more than max or a quote is
 *         left unterminated.
 */
static int tokenize_row(const char *p, const char *end, Token *tok, int max)
{
    int n = 0;
    while (p < end) {
        while (p < end && (*p == ' ' || *p == '\t')) {
            p++;
        }
        if (p >= end) {
            break;
        }
        if (n == max) {
            return -1;
        }
        const char *start = p;
        if (*p == '\'' || *p == '"') {
            char quote = *p++;
            for (;;) {
                if (p >= end) {
                    return -1;
                }
                if (*p == quote && (p + 1 == end || p[1] == ' ' || p[1] == '\t')) {
                    p++;
                    break;
                }
                p++;
            }
        } else {
            while (p < end && *p != ' ' && *p != '\t') {
                p++;
            }
        }
        tok[n].start = start;
        tok[n].len = (size_t)(p - start);
        n++;
    }
    return n;
}

static const char *next_line(const char *p, const char *end)
{
    const char *nl = memchr(p, '\n', (size_t)(end - p));
    return nl != NULL ? nl + 1 : end;
}

static int starts_with(const char *p, const char *end, const char *lit)
{
    size_t n = strlen(lit);
    return (size_t)(end - p) >= n && memcmp(p, lit, n) == 0;
}

/** True when a line ends the rows of a loop. */
static int is_loop_terminator(const char *p, const char *end)
{
    return p == end || *p == '#' || *p == '_' || *p == '\n' || *p == '\r' ||
           starts_with(p, end, "loop_") || starts_with(p, end, "data_");
}

/** Locate the atom_site loop header; returns NULL if absent. */
static const char *find_atom_site_loop(const char *data, const char *end)
{
    const char *p = data;
    while (p < end) {
        if (starts_with(p, end, "loop_")) {
            const char *q = next_line(p, end);
            if (starts_with(q, end, "_atom_site.")) {
                return q;
            }
        }
        p = next_line(p, end);
    }
    return NULL;
}

/** Decide whether a column can be stored as an arithmetic progression. */
static int canonical_int(const char *s, size_t n, int64_t *v)
{
    size_t i = 0;
    int negative = 0;
    if (n > 0 && s[0] == '-') {
        negative = 1;
        i = 1;
    }
    if (i >= n || n - i > 15 || (n - i > 1 && s[i] == '0')) {
        return 0;
    }
    int64_t value = 0;
    for (; i < n; i++) {
        if (s[i] < '0' || s[i] > '9') {
            return 0;
        }
        value = value * 10 + (s[i] - '0');
    }
    if (negative && value == 0) {
        return 0;
    }
    *v = negative ? -value : value;
    return 1;
}

static void add_exception(Column *c, size_t *cap, uint32_t row, const char *s, size_t n)
{
    if (c->nexc == *cap) {
        *cap = *cap == 0 ? 16 : *cap * 2U;
        c->exc = rpz_realloc(c->exc, *cap * sizeof(CellException));
    }
    if (c->exc_pool.len + n >= UINT32_MAX) {
        rpz_die("exception text too large");
    }
    c->exc[c->nexc].row = row;
    c->exc[c->nexc].off = (uint32_t)c->exc_pool.len;
    c->exc[c->nexc].len = (uint32_t)n;
    c->nexc++;
    bb_append(&c->exc_pool, s, n);
}

/** Number of digits after the point in a numeric token, or -1 if not numeric. */
static int token_decimals(const char *s, size_t n)
{
    size_t i = (n > 0 && s[0] == '-') ? 1 : 0;
    size_t digits = 0;
    while (i < n && s[i] >= '0' && s[i] <= '9') {
        i++;
        digits++;
    }
    if (digits == 0) {
        return -1;
    }
    if (i == n) {
        return 0;
    }
    if (s[i] != '.') {
        return -1;
    }
    size_t dot = i++;
    while (i < n && s[i] >= '0' && s[i] <= '9') {
        i++;
    }
    return i == n ? (int)(n - dot - 1U) : -1;
}

/** Numeric roles coded as fixed-point values rather than through a dictionary. */
static int role_is_fixed(ColumnRole r)
{
    return r == ROLE_X || r == ROLE_Y || r == ROLE_Z || r == ROLE_B;
}

/** Render one cell into dst; returns its length.  exc_cursor tracks exceptions. */
static size_t render_cell(const Column *c, size_t row, size_t *exc_cursor, char *dst)
{
    if (c->kind == COL_AP) {
        int64_t v = c->ap_start + c->ap_step * (int64_t)row;
        return (size_t)snprintf(dst, 32, "%lld", (long long)v);
    }
    if (c->kind == COL_FIXED) {
        if (*exc_cursor < c->nexc && c->exc[*exc_cursor].row == row) {
            const CellException *e = &c->exc[(*exc_cursor)++];
            memcpy(dst, c->exc_pool.data + e->off, e->len);
            return e->len;
        }
        return cif_format_fixed(c->values[row], c->decimals, dst);
    }
    const char *tok = c->dict[c->values[row]];
    size_t n = strlen(tok);
    memcpy(dst, tok, n);
    return n;
}

/** Length of the longest rendered token, needed to size the row buffer. */
static size_t max_token_length(const AtomTable *t)
{
    size_t total = 64;
    for (int i = 0; i < t->ncols; i++) {
        total += (size_t)t->cols[i].width + 2U;
    }
    return total;
}

/** Append one rendered row (including the newline) under a layout. */
static void render_row(const AtomTable *t, size_t row, RowLayout layout, size_t *cursors,
                       char *cell, ByteBuf *out)
{
    int aligned = layout == LAYOUT_ALIGNED || layout == LAYOUT_ALIGNED_NOTRAIL;
    int trailing = layout == LAYOUT_ALIGNED || layout == LAYOUT_SINGLE;
    for (int i = 0; i < t->ncols; i++) {
        const Column *c = &t->cols[i];
        size_t n = render_cell(c, row, &cursors[i], cell);
        bb_append(out, cell, n);
        int last = i == t->ncols - 1;
        if (last && !trailing) {
            break;
        }
        if (aligned) {
            for (size_t k = n; k < (size_t)c->width; k++) {
                bb_put(out, ' ');
            }
        }
        bb_put(out, ' ');
    }
    bb_put(out, '\n');
}

void cif_render(const AtomTable *t, ByteBuf *out)
{
    bb_append(out, t->prefix, t->prefix_len);
    size_t *cursors = rpz_calloc((size_t)t->ncols, sizeof(size_t));
    char *cell = rpz_malloc(max_token_length(t));
    for (size_t row = 0; row < t->nrows; row++) {
        render_row(t, row, t->layout, cursors, cell, out);
    }
    free(cell);
    free(cursors);
    bb_append(out, t->suffix, t->suffix_len);
}

/** Check that the rows regenerate exactly under a layout. */
static int layout_matches(const AtomTable *t, RowLayout layout, const char *rows, size_t rows_len)
{
    size_t *cursors = rpz_calloc((size_t)t->ncols, sizeof(size_t));
    char *cell = rpz_malloc(max_token_length(t));
    ByteBuf line;
    bb_init(&line);
    size_t pos = 0;
    int ok = 1;
    for (size_t row = 0; row < t->nrows && ok; row++) {
        line.len = 0;
        render_row(t, row, layout, cursors, cell, &line);
        if (line.len > rows_len - pos || memcmp(rows + pos, line.data, line.len) != 0) {
            ok = 0;
        }
        pos += line.len;
    }
    if (pos != rows_len) {
        ok = 0;
    }
    bb_free(&line);
    free(cell);
    free(cursors);
    return ok;
}

void cif_free(AtomTable *t)
{
    for (int i = 0; i < t->ncols; i++) {
        Column *c = &t->cols[i];
        free(c->name);
        free(c->values);
        free(c->exc);
        bb_free(&c->exc_pool);
        for (uint32_t k = 0; k < c->ndict; k++) {
            free(c->dict[k]);
        }
        free(c->dict);
    }
    free(t->cols);
    t->cols = NULL;
    t->ncols = 0;
}

/** Shared parser; when verify_layout is zero, whitespace is not required to regenerate. */
static int parse_table(const uint8_t *data, size_t len, AtomTable *t, int verify_layout)
{
    enum { MAX_COLS = 128 };
    const char *text = (const char *)data;
    const char *end = text + len;
    memset(t, 0, sizeof(*t));

    const char *p = find_atom_site_loop(text, end);
    if (p == NULL) {
        return 0;
    }

    /* Column headers. */
    Column *cols = rpz_calloc(MAX_COLS, sizeof(Column));
    int ncols = 0;
    while (p < end && starts_with(p, end, "_atom_site.")) {
        const char *q = next_line(p, end);
        const char *e = q;
        while (e > p && (e[-1] == '\n' || e[-1] == '\r' || e[-1] == ' ' || e[-1] == '\t')) {
            e--;
        }
        if (ncols == MAX_COLS) {
            for (int i = 0; i < ncols; i++) {
                free(cols[i].name);
            }
            free(cols);
            return 0;
        }
        cols[ncols].name = rpz_strndup(p, (size_t)(e - p));
        cols[ncols].role = cif_role_from_name(cols[ncols].name);
        ncols++;
        p = q;
    }
    t->cols = cols;
    t->ncols = ncols;
    t->prefix = data;
    t->prefix_len = (size_t)(p - text);

    /* First pass: count rows and validate that rows are well formed. */
    Token tokens[MAX_COLS + 1];
    const char *rows_start = p;
    size_t nrows = 0;
    const char *r = p;
    while (r < end && !is_loop_terminator(r, end)) {
        const char *q = next_line(r, end);
        const char *e = q;
        if (e > r && e[-1] == '\n') {
            e--;
        }
        if (*r == ';' || tokenize_row(r, e, tokens, MAX_COLS + 1) != ncols || q[-1] != '\n') {
            cif_free(t);
            return 0;
        }
        nrows++;
        r = q;
    }
    const char *rows_end = r;
    if (nrows == 0 || nrows >= INT32_MAX || find_atom_site_loop(rows_end, end) != NULL) {
        cif_free(t);
        return 0;
    }
    t->nrows = nrows;
    t->suffix = (const uint8_t *)rows_end;
    t->suffix_len = (size_t)(end - rows_end);

    /* Decide the digit count of each fixed-point column from its first tokens. */
    int have_decimals[MAX_COLS] = {0};
    for (int i = 0; i < ncols; i++) {
        cols[i].decimals = -1;
    }
    r = rows_start;
    for (size_t row = 0; row < nrows && row < 64; row++) {
        const char *q = next_line(r, end);
        tokenize_row(r, q - 1, tokens, MAX_COLS + 1);
        for (int i = 0; i < ncols; i++) {
            int d = token_decimals(tokens[i].start, tokens[i].len);
            if (role_is_fixed(cols[i].role) && d > cols[i].decimals && d <= 8) {
                cols[i].decimals = d;
                have_decimals[i] = 1;
            }
        }
        r = q;
    }

    /* Second pass: fill the columns. */
    TokenIndex *index = rpz_calloc((size_t)ncols, sizeof(TokenIndex));
    size_t *exc_cap = rpz_calloc((size_t)ncols, sizeof(size_t));
    int64_t *ap_prev = rpz_calloc((size_t)ncols, sizeof(int64_t));
    uint8_t *ap_ok = rpz_malloc((size_t)ncols);
    for (int i = 0; i < ncols; i++) {
        Column *c = &cols[i];
        c->values = rpz_malloc_array(nrows, sizeof(int32_t));
        if (role_is_fixed(c->role) && have_decimals[i]) {
            c->kind = COL_FIXED;
            ap_ok[i] = 0;
        } else {
            c->kind = COL_DICT;
            ap_ok[i] = 1;
        }
        index[i].mask = 1023U;
        index[i].slots = rpz_calloc(1024, sizeof(uint32_t));
    }
    r = rows_start;
    for (size_t row = 0; row < nrows; row++) {
        const char *q = next_line(r, end);
        tokenize_row(r, q - 1, tokens, MAX_COLS + 1);
        for (int i = 0; i < ncols; i++) {
            Column *c = &cols[i];
            const char *s = tokens[i].start;
            size_t n = tokens[i].len;
            if (n > (size_t)c->width) {
                if (n > 4096U) {
                    /* Tokens this long indicate a file outside the supported subset. */
                    for (int k = 0; k < ncols; k++) {
                        free(index[k].slots);
                    }
                    free(index);
                    free(exc_cap);
                    free(ap_prev);
                    free(ap_ok);
                    cif_free(t);
                    return 0;
                }
                c->width = (int)n;
            }
            if (c->kind == COL_FIXED) {
                int32_t v;
                if (!cif_parse_fixed(s, n, c->decimals, &v)) {
                    v = row > 0 ? c->values[row - 1] : 0;
                    add_exception(c, &exc_cap[i], (uint32_t)row, s, n);
                }
                c->values[row] = v;
                continue;
            }
            /* Dictionary column: track whether it is really a progression. */
            if (ap_ok[i]) {
                int64_t v;
                if (!canonical_int(s, n, &v)) {
                    ap_ok[i] = 0;
                } else if (row == 0) {
                    c->ap_start = v;
                } else if (row == 1) {
                    c->ap_step = v - c->ap_start;
                } else if (v - ap_prev[i] != c->ap_step) {
                    ap_ok[i] = 0;
                }
                ap_prev[i] = v;
            }
            c->values[row] = (int32_t)dict_intern(c, &index[i], s, n);
        }
        r = q;
    }
    for (int i = 0; i < ncols; i++) {
        Column *c = &cols[i];
        /* A constant column is cheaper in a dictionary; only true progressions
         * with many distinct values are converted. */
        if (c->kind == COL_DICT && ap_ok[i] && nrows >= 2 && c->ap_step != 0) {
            for (uint32_t k = 0; k < c->ndict; k++) {
                free(c->dict[k]);
            }
            free(c->dict);
            c->dict = NULL;
            c->ndict = 0;
            c->kind = COL_AP;
        }
        free(index[i].slots);
    }
    free(index);
    free(exc_cap);
    free(ap_prev);
    free(ap_ok);

    if (!verify_layout) {
        t->layout = LAYOUT_ALIGNED;
        return 1;
    }
    static const RowLayout layouts[4] = {LAYOUT_ALIGNED, LAYOUT_ALIGNED_NOTRAIL, LAYOUT_SINGLE,
                                         LAYOUT_SINGLE_NOTRAIL};
    for (int i = 0; i < 4; i++) {
        if (layout_matches(t, layouts[i], rows_start, (size_t)(rows_end - rows_start))) {
            t->layout = layouts[i];
            return 1;
        }
    }
    cif_free(t);
    return 0;
}

int cif_parse(const uint8_t *data, size_t len, AtomTable *t)
{
    return parse_table(data, len, t, 1);
}

int cif_parse_values(const uint8_t *data, size_t len, AtomTable *t)
{
    return parse_table(data, len, t, 0);
}
