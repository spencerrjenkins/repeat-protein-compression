/**
 * @file meta.c
 * @brief Implementation of the metadata column coder.
 */
#include "meta.h"

#include <stdlib.h>
#include <string.h>

#include "cm.h"
#include "intcoder.h"
#include "rpz_common.h"

enum {
    N_CANDIDATES = 5,
    SUCC_BITS = 20,        /* successor table */
    FLAG_HASH_BITS = 18,   /* hashed flag-context counters */
    LITERAL_BITS = 18,     /* hashed literal-tree counters */
    MATCH_BITS = 20,       /* row-level seed table */
    MATCH_K = 4,           /* rows hashed to find an alignment */
    MAX_COLS = 128
};

/** Rank columns so that residue identity precedes the atom name that depends on it. */
static int column_rank(ColumnRole role)
{
    switch (role) {
    case ROLE_MODEL: return 0;
    case ROLE_ASYM: return 1;
    case ROLE_SEQ: return 2;
    case ROLE_COMP: return 3;
    case ROLE_ATOM_NAME: return 4;
    case ROLE_ELEMENT: return 5;
    default: return 6;
    }
}

/** Value paired with its dictionary index, for building the successor map. */
typedef struct {
    int64_t value;
    int32_t id;
} IntToken;

static int compare_int_token(const void *pa, const void *pb)
{
    const IntToken *a = pa;
    const IntToken *b = pb;
    return a->value < b->value ? -1 : (a->value > b->value ? 1 : 0);
}

/** Parse a token as a plain integer. */
static int token_int(const char *s, int64_t *out)
{
    size_t i = s[0] == '-' ? 1U : 0U;
    size_t digits = 0;
    int64_t v = 0;
    for (; s[i] != '\0'; i++) {
        if (s[i] < '0' || s[i] > '9' || digits >= 15U) {
            return 0;
        }
        v = v * 10 + (s[i] - '0');
        digits++;
    }
    if (digits == 0) {
        return 0;
    }
    *out = s[0] == '-' ? -v : v;
    return 1;
}

/** For each integer token, the dictionary index of its successor, or -1. */
static int32_t *build_next_ids(const Column *c)
{
    int32_t *next = rpz_malloc_array((size_t)c->ndict + 1U, sizeof(int32_t));
    IntToken *tokens = rpz_malloc_array((size_t)c->ndict + 1U, sizeof(IntToken));
    size_t n = 0;
    for (uint32_t i = 0; i < c->ndict; i++) {
        next[i] = -1;
        int64_t v;
        if (token_int(c->dict[i], &v)) {
            tokens[n].value = v;
            tokens[n].id = (int32_t)i;
            n++;
        }
    }
    qsort(tokens, n, sizeof(IntToken), compare_int_token);
    for (size_t i = 0; i + 1U < n; i++) {
        if (tokens[i + 1U].value == tokens[i].value + 1) {
            next[tokens[i].id] = tokens[i + 1U].id;
        }
    }
    free(tokens);
    return next;
}

/** Shared state of the column coder. */
typedef struct {
    CmCounter *flag_direct;
    CmCounter *flag_hist;
    CmCounter *flag_hash;
    CmCounter *literal;
    CmMixer flag_mixer;
    uint8_t history[MAX_COLS];
} MetaModel;

/** Code one candidate-hit flag. */
static int code_flag(MetaModel *m, RcCoder *rc, int bit, int col, int cand, uint32_t agree,
                     uint32_t key)
{
    size_t base = (size_t)col * N_CANDIDATES + (size_t)cand;
    CmCounter *a = &m->flag_direct[base * 32U + (agree & 31U)];
    CmCounter *b = &m->flag_hist[base * 256U + m->history[col]];
    uint64_t h = rpz_hash_mix((uint64_t)base, key);
    CmCounter *c = &m->flag_hash[h >> (64 - FLAG_HASH_BITS)];
    cm_mixer_add(&m->flag_mixer, cm_stretch(cm_counter_p12(*a)));
    cm_mixer_add(&m->flag_mixer, cm_stretch(cm_counter_p12(*b)));
    cm_mixer_add(&m->flag_mixer, cm_stretch(cm_counter_p12(*c)));
    cm_mixer_add(&m->flag_mixer, 256);
    int st = cm_mixer_mix(&m->flag_mixer, (int)base);
    uint32_t p16 = cm_clamp_p16((uint32_t)cm_squash(st) << 4);
    bit = rc_code_bit(rc, bit, p16);
    cm_counter_update(a, bit, 1023U);
    cm_counter_update(b, bit, 1023U);
    cm_counter_update(c, bit, 255U);
    cm_mixer_update(&m->flag_mixer, bit);
    return bit;
}

/** Code a dictionary index explicitly, most significant bit first. */
static int32_t code_literal(MetaModel *m, RcCoder *rc, int32_t value, int col, uint32_t ndict,
                            int32_t previous)
{
    unsigned bits = rpz_bitlen(ndict - 1U);
    uint32_t node = 1;
    for (unsigned k = bits; k-- > 0;) {
        int bit = rc_is_decoder(rc) ? 0 : (int)(((uint32_t)value >> k) & 1U);
        uint64_t h = rpz_hash_mix((uint64_t)col << 32 | (uint64_t)(uint32_t)previous, node);
        CmCounter *c1 = &m->literal[h >> (64 - LITERAL_BITS)];
        uint64_t g = rpz_hash_mix((uint64_t)col + 1000U, node);
        CmCounter *c2 = &m->literal[g >> (64 - LITERAL_BITS)];
        /* Order-1 when it has been trained, order-0 otherwise: average the two. */
        uint32_t p = (cm_counter_p16(*c1) + cm_counter_p16(*c2)) / 2U;
        bit = rc_code_bit(rc, bit, cm_clamp_p16(p));
        cm_counter_update(c1, bit, 255U);
        cm_counter_update(c2, bit, 255U);
        node = (node << 1) | (uint32_t)bit;
    }
    uint32_t mask = bits >= 32U ? UINT32_MAX : (UINT32_C(1) << bits) - 1U;
    uint32_t result = node & mask;
    if (result >= ndict) {
        rpz_die("corrupt metadata stream: dictionary index out of range");
    }
    return (int32_t)result;
}

void meta_code_columns(RcCoder *rc, AtomTable *t, int32_t *match_row)
{
    cm_init_tables();
    if (t->ncols > MAX_COLS) {
        rpz_die("too many atom_site columns");
    }

    /* Coding order: by rank, then file order. */
    int order[MAX_COLS];
    int ncoded = 0;
    for (int rank = 0; rank <= 6; rank++) {
        for (int i = 0; i < t->ncols; i++) {
            if (t->cols[i].kind == COL_DICT && column_rank(t->cols[i].role) == rank) {
                order[ncoded++] = i;
            }
        }
    }

    MetaModel *m = rpz_malloc(sizeof(MetaModel));
    memset(m->history, 0, sizeof(m->history));
    size_t ndirect = (size_t)MAX_COLS * N_CANDIDATES * 32U;
    size_t nhist = (size_t)MAX_COLS * N_CANDIDATES * 256U;
    size_t nhash = (size_t)1 << FLAG_HASH_BITS;
    size_t nlit = (size_t)1 << LITERAL_BITS;
    m->flag_direct = rpz_malloc_array(ndirect, sizeof(CmCounter));
    m->flag_hist = rpz_malloc_array(nhist, sizeof(CmCounter));
    m->flag_hash = rpz_malloc_array(nhash, sizeof(CmCounter));
    m->literal = rpz_malloc_array(nlit, sizeof(CmCounter));
    for (size_t i = 0; i < ndirect; i++) {
        m->flag_direct[i] = CM_COUNTER_INIT;
    }
    for (size_t i = 0; i < nhist; i++) {
        m->flag_hist[i] = CM_COUNTER_INIT;
    }
    for (size_t i = 0; i < nhash; i++) {
        m->flag_hash[i] = CM_COUNTER_INIT;
    }
    for (size_t i = 0; i < nlit; i++) {
        m->literal[i] = CM_COUNTER_INIT;
    }
    cm_mixer_init(&m->flag_mixer, 4, MAX_COLS * N_CANDIDATES, 2);

    int32_t *next_ids[MAX_COLS] = {NULL};
    int32_t highwater[MAX_COLS] = {0};
    for (int k = 0; k < ncoded; k++) {
        next_ids[order[k]] = build_next_ids(&t->cols[order[k]]);
    }
    uint32_t *succ = rpz_calloc((size_t)1 << SUCC_BITS, sizeof(uint32_t));
    int32_t *seed = rpz_malloc_array((size_t)1 << MATCH_BITS, sizeof(int32_t));
    memset(seed, 0xFF, ((size_t)1 << MATCH_BITS) * sizeof(int32_t));

    int comp_col = cif_find_role(t, ROLE_COMP);
    int atom_col = cif_find_role(t, ROLE_ATOM_NAME);
    if (comp_col >= 0 && t->cols[comp_col].kind != COL_DICT) {
        comp_col = -1;
    }
    if (atom_col >= 0 && t->cols[atom_col].kind != COL_DICT) {
        atom_col = -1;
    }
    int comp_pos = ncoded;
    int atom_pos = ncoded;
    for (int k = 0; k < ncoded; k++) {
        if (order[k] == comp_col) {
            comp_pos = k;
        }
        if (order[k] == atom_col) {
            atom_pos = k;
        }
    }

    int32_t match = -1;
    uint64_t row_hash[MATCH_K] = {0};
    int decoding = rc_is_decoder(rc);

    for (size_t row = 0; row < t->nrows; row++) {
        match_row[row] = match;
        unsigned row_misses = 0;
        for (int k = 0; k < ncoded; k++) {
            int col = order[k];
            Column *c = &t->cols[col];
            int32_t *vals = c->values;
            int32_t prev = row > 0 ? vals[row - 1U] : -1;

            /* Residue and atom names known at this point in the row. */
            int32_t comp_tok = -1;
            if (comp_col >= 0) {
                comp_tok = k > comp_pos ? t->cols[comp_col].values[row]
                                        : (row > 0 ? t->cols[comp_col].values[row - 1U] : -1);
            }
            int32_t atom_tok = -1;
            if (atom_col >= 0) {
                atom_tok = k > atom_pos ? t->cols[atom_col].values[row]
                                        : (row > 0 ? t->cols[atom_col].values[row - 1U] : -1);
            }

            uint64_t sh = rpz_hash_mix((uint64_t)(uint32_t)col, (uint64_t)(uint32_t)prev);
            sh = rpz_hash_mix(sh, (uint64_t)(uint32_t)comp_tok);
            sh = rpz_hash_mix(sh, (uint64_t)(uint32_t)atom_tok);
            size_t si = (size_t)(sh >> (64 - SUCC_BITS));

            int32_t cand[N_CANDIDATES];
            cand[0] = (int32_t)succ[si] - 1;
            cand[1] = match >= 0 ? vals[match] : -1;
            cand[2] = prev;
            cand[3] = prev >= 0 ? next_ids[col][prev] : -1;
            cand[4] = (uint32_t)highwater[col] < c->ndict ? highwater[col] : -1;
            if (cand[0] >= (int32_t)c->ndict) {
                cand[0] = -1; /* a table collision may suggest an impossible index */
            }

            uint32_t agree = (uint32_t)(cand[0] == cand[1]) | (uint32_t)(cand[0] == cand[2]) << 1 |
                             (uint32_t)(cand[1] == cand[2]) << 2 |
                             (uint32_t)(row_misses > 0) << 3 | (uint32_t)(match >= 0) << 4;
            uint32_t key = (uint32_t)(rpz_hash_mix((uint64_t)(uint32_t)comp_tok,
                                                   (uint64_t)(uint32_t)atom_tok) >> 40);

            int32_t value = decoding ? -1 : vals[row];
            int found = 0;
            for (int i = 0; i < N_CANDIDATES && !found; i++) {
                if (cand[i] < 0) {
                    continue;
                }
                int dup = 0;
                for (int j = 0; j < i; j++) {
                    dup |= cand[j] == cand[i];
                }
                if (dup) {
                    continue;
                }
                int hit = code_flag(m, rc, !decoding && value == cand[i], col, i, agree, key);
                if (i == 0) {
                    m->history[col] = (uint8_t)((unsigned)m->history[col] << 1 | (unsigned)hit);
                }
                if (hit) {
                    value = cand[i];
                    found = 1;
                }
            }
            if (!found) {
                value = code_literal(m, rc, value, col, c->ndict, prev);
                row_misses++;
            }
            vals[row] = value;
            if (value >= highwater[col]) {
                highwater[col] = value + 1;
            }
            succ[si] = (uint32_t)value + 1U;
        }

        /* Advance the row-level copy expert on (residue, atom) identity.  Chain and
         * numbering columns are excluded so that a copy of a chain still aligns. */
        uint64_t identity = 0;
        if (comp_col >= 0) {
            identity = rpz_hash_mix(identity, (uint64_t)(uint32_t)t->cols[comp_col].values[row]);
        }
        if (atom_col >= 0) {
            identity = rpz_hash_mix(identity, (uint64_t)(uint32_t)t->cols[atom_col].values[row]);
        }
        memmove(row_hash + 1, row_hash, (MATCH_K - 1) * sizeof(uint64_t));
        row_hash[0] = identity;

        int matched = 0;
        if (match >= 0) {
            matched = (comp_col < 0 ||
                       t->cols[comp_col].values[match] == t->cols[comp_col].values[row]) &&
                      (atom_col < 0 ||
                       t->cols[atom_col].values[match] == t->cols[atom_col].values[row]);
        }
        match = matched ? match + 1 : -1;
        uint64_t seed_key = 0;
        for (int i = 0; i < MATCH_K; i++) {
            seed_key = rpz_hash_mix(seed_key, row_hash[i]);
        }
        size_t idx = (size_t)(seed_key >> (64 - MATCH_BITS));
        if (match < 0 && seed[idx] >= 0) {
            match = seed[idx];
        }
        seed[idx] = (int32_t)(row + 1U);
        if (match >= 0 && (size_t)match > row) {
            match = -1;
        }
    }

    free(succ);
    free(seed);
    for (int k = 0; k < ncoded; k++) {
        free(next_ids[order[k]]);
    }
    free(m->flag_direct);
    free(m->flag_hist);
    free(m->flag_hash);
    free(m->literal);
    cm_mixer_free(&m->flag_mixer);
    free(m);
}

/** Magnitude bucket used as a context. */
static uint32_t mag_bucket(int32_t v)
{
    uint32_t u = v < 0 ? 0U - (uint32_t)v : (uint32_t)v;
    unsigned b = rpz_bitlen(u);
    return b > 15U ? 15U : b;
}

void meta_code_bfactors(RcCoder *rc, AtomTable *t, const int32_t *match_row)
{
    int bcol = cif_find_role(t, ROLE_B);
    if (bcol < 0 || t->cols[bcol].kind != COL_FIXED) {
        return;
    }
    int32_t *b = t->cols[bcol].values;
    int atom_col = cif_find_role(t, ROLE_ATOM_NAME);
    const int32_t *atom =
        atom_col >= 0 && t->cols[atom_col].kind == COL_DICT ? t->cols[atom_col].values : NULL;

    static const uint32_t sizes[4] = {4U * 16U, 16U * 16U, 1024U, 4U * 16U};
    IntCoder ic;
    ic_init(&ic, 4, sizes, 4, 255U);

    int decoding = rc_is_decoder(rc);
    int32_t last_e1 = 0;
    int32_t last_e2 = 0;
    /* Exponentially decayed absolute errors of the three competing predictors. */
    uint64_t err_prev = 0;
    uint64_t err_delta = 0;
    uint64_t err_copy = 0;

    for (size_t i = 0; i < t->nrows; i++) {
        int32_t m = match_row[i];
        int32_t p_prev = i > 0 ? b[i - 1U] : 0;
        int have_delta = m >= 1 && i > 0;
        int have_copy = m >= 0;
        int32_t p_delta = have_delta ? p_prev + b[m] - b[m - 1] : p_prev;
        int32_t p_copy = have_copy ? b[m] : p_prev;

        int32_t pred = p_prev;
        uint32_t chosen = 0;
        if (have_delta && err_delta < err_prev && err_delta <= err_copy) {
            pred = p_delta;
            chosen = 1;
        } else if (have_copy && err_copy < err_prev) {
            pred = p_copy;
            chosen = 2;
        }

        uint32_t name = atom != NULL ? (uint32_t)atom[i] & 1023U : 0U;
        uint32_t ctx[4];
        ctx[0] = chosen * 16U + mag_bucket(last_e1);
        ctx[1] = mag_bucket(last_e1) * 16U + mag_bucket(last_e2);
        ctx[2] = name;
        ctx[3] = (uint32_t)have_copy * 16U + (have_delta ? mag_bucket(b[m] - b[m - 1]) : 0U);

        int32_t e = decoding ? 0 : (int32_t)((uint32_t)b[i] - (uint32_t)pred);
        e = ic_code(&ic, rc, e, ctx, chosen);
        int32_t value = (int32_t)((uint32_t)pred + (uint32_t)e);
        b[i] = value;

        last_e2 = last_e1;
        last_e1 = e;
        int64_t d_prev = (int64_t)value - p_prev;
        int64_t d_delta = (int64_t)value - p_delta;
        int64_t d_copy = (int64_t)value - p_copy;
        err_prev = err_prev - (err_prev >> 6) + (uint64_t)(d_prev < 0 ? -d_prev : d_prev);
        err_delta = err_delta - (err_delta >> 6) + (uint64_t)(d_delta < 0 ? -d_delta : d_delta);
        err_copy = err_copy - (err_copy >> 6) + (uint64_t)(d_copy < 0 ? -d_copy : d_copy);
    }
    ic_free(&ic);
}
