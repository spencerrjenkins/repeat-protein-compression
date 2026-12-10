/**
 * @file seqmodel.c
 * @brief Implementation of the repeat-tolerant residue model.
 */
#include "seqmodel.h"

#include <stdlib.h>
#include <string.h>

#include "cm.h"
#include "rangecoder.h"
#include "rpz_common.h"

enum {
    MAX_EXPERTS = 8,       /* simultaneously tracked copy pointers */
    TOP_EXPERTS = 3,       /* experts presented individually to the mixer */
    SEED_EXACT_K = 5,      /* exact k-mer seed length */
    SEED_REDUCED_K = 7,    /* reduced-alphabet k-mer seed length */
    SEED_WAYS = 4,         /* candidate positions kept per seed */
    VERIFY_WINDOW = 24,    /* residues inspected when vetting a seed */
    VERIFY_MIN_MATCH = 7,  /* matches in the window needed to accept a seed */
    DROP_BELOW_HITS = 2,   /* expert dropped below this many hits in 16 */
    TOLERANT_ORDER = 5,
    TOLERANT_MAX_MISSES = 10, /* misses in 16 before the context resynchronises */
    QUALITY_LEVELS = 17,   /* popcount of a 16-bit hit history */
    N_INPUTS_MAX = 18,
    LIMIT_STATIONARY = 1023,
    LIMIT_HIGH_ORDER = 255,
    LIMIT_LOCAL_0 = 30,
    LIMIT_LOCAL_1 = 60
};

SeqConfig seq_config_default(void)
{
    SeqConfig c = {1, 1, 1, 1, 1, 1};
    return c;
}

uint8_t seq_config_pack(const SeqConfig *c)
{
    return (uint8_t)((c->use_high_order != 0) | (c->use_local != 0) << 1 |
                     (c->use_tolerant != 0) << 2 | (c->use_copy != 0) << 3 |
                     (c->use_subst != 0) << 4 | (c->use_reduced != 0) << 5);
}

SeqConfig seq_config_unpack(uint8_t p)
{
    SeqConfig c;
    c.use_high_order = p & 1;
    c.use_local = (p >> 1) & 1;
    c.use_tolerant = (p >> 2) & 1;
    c.use_copy = (p >> 3) & 1;
    c.use_subst = (p >> 4) & 1;
    c.use_reduced = (p >> 5) & 1;
    return c;
}

/** Ten-letter amino acid grouping of Murphy, Wallqvist and Levy (2000). */
static uint8_t reduced_class_of_letter(uint8_t letter)
{
    switch (letter) {
    case 'L': case 'V': case 'I': case 'M': case 'C': return 0;
    case 'A': return 1;
    case 'G': return 2;
    case 'S': case 'T': return 3;
    case 'P': return 4;
    case 'F': case 'Y': case 'W': return 5;
    case 'E': case 'D': case 'N': case 'Q': return 6;
    case 'K': case 'R': return 7;
    case 'H': return 8;
    default: return 9;
    }
}

/** One copy expert: a pointer into the history and its recent success record. */
typedef struct {
    size_t ptr;     /* position predicted to resemble the next symbol */
    uint32_t hist;  /* one bit per recent prediction, newest in bit 0 */
} Expert;

/** A Huffman-shaped binary decomposition of the alphabet. */
typedef struct {
    int16_t child[SEQ_MAX_SYMBOLS][2]; /* >= 0: internal node; < 0: ~symbol */
    uint32_t code[SEQ_MAX_SYMBOLS];    /* path bits, first decision in the MSB */
    uint8_t code_len[SEQ_MAX_SYMBOLS]; /* path length */
} SymbolTree;

/** Build the tree from symbol counts.  Deterministic given identical counts. */
static void tree_build(SymbolTree *t, const uint32_t *counts, int nsym)
{
    uint64_t weight[SEQ_MAX_SYMBOLS];
    int16_t id[SEQ_MAX_SYMBOLS];
    int live = nsym;
    for (int i = 0; i < nsym; i++) {
        weight[i] = (uint64_t)counts[i] + 1U;
        id[i] = (int16_t)~i;
    }
    int next_node = nsym - 2; /* the root ends up at index 0 */
    while (live > 1) {
        int a = 0;
        for (int i = 1; i < live; i++) {
            if (weight[i] < weight[a]) {
                a = i;
            }
        }
        uint64_t wa = weight[a];
        int16_t ia = id[a];
        weight[a] = weight[live - 1];
        id[a] = id[live - 1];
        live--;
        int b = 0;
        for (int i = 1; i < live; i++) {
            if (weight[i] < weight[b]) {
                b = i;
            }
        }
        t->child[next_node][0] = ia;
        t->child[next_node][1] = id[b];
        weight[b] += wa;
        id[b] = (int16_t)next_node;
        next_node--;
    }
    /* Derive the codes with an explicit traversal. */
    struct {
        int16_t node;
        uint32_t code;
        uint8_t len;
    } stack[2 * SEQ_MAX_SYMBOLS];
    int top = 0;
    memset(t->code, 0, sizeof(t->code));
    memset(t->code_len, 0, sizeof(t->code_len));
    if (nsym < 2) {
        return;
    }
    stack[top].node = 0;
    stack[top].code = 0;
    stack[top].len = 0;
    top++;
    while (top > 0) {
        top--;
        int16_t node = stack[top].node;
        uint32_t code = stack[top].code;
        uint8_t len = stack[top].len;
        for (uint32_t bit = 0; bit < 2; bit++) {
            int16_t c = t->child[node][bit];
            uint32_t ncode = (code << 1) | bit;
            if (c < 0) {
                t->code[~c] = ncode;
                t->code_len[~c] = (uint8_t)(len + 1U);
            } else {
                stack[top].node = c;
                stack[top].code = ncode;
                stack[top].len = (uint8_t)(len + 1U);
                top++;
            }
        }
    }
}

/** Complete residue model. */
typedef struct {
    SeqConfig cfg;
    int nsym;
    SymbolTree tree;
    uint8_t reduced[SEQ_MAX_SYMBOLS];

    CmCounter o0[SEQ_MAX_SYMBOLS];
    CmCounter local0[SEQ_MAX_SYMBOLS];
    CmCounter *o1;
    CmCounter *local1;
    CmCounter *o2;
    CmCounter *o3;
    CmCounter *hashed;
    uint64_t hashed_mask;

    uint8_t *tolerant_next;
    uint64_t tolerant_mask;
    uint64_t tolerant_ctx;
    uint32_t tolerant_hist;

    uint32_t *seed_exact;
    uint32_t *seed_reduced;
    uint32_t seed_mask;
    Expert experts[MAX_EXPERTS];
    int nexperts;
    CmCounter copy_ctr[TOP_EXPERTS][QUALITY_LEVELS][2];
    CmCounter *subst_ctr;
    CmCounter *vote_ctr;

    CmMixer mix_expert;
    CmMixer mix_order1;
    CmApm apm1;
    CmApm apm2;
    int ninputs;
} SeqModel;

static void fill_counters(CmCounter *c, size_t n)
{
    for (size_t i = 0; i < n; i++) {
        c[i] = CM_COUNTER_INIT;
    }
}

static CmCounter *alloc_counters(size_t n)
{
    CmCounter *c = rpz_malloc_array(n, sizeof(CmCounter));
    fill_counters(c, n);
    return c;
}

static void model_init(SeqModel *m, const SeqConfig *cfg, int nsym, const uint32_t *counts,
                       const uint8_t *letters, size_t n)
{
    cm_init_tables();
    memset(m, 0, sizeof(*m));
    m->cfg = *cfg;
    m->nsym = nsym;
    tree_build(&m->tree, counts, nsym);
    for (int i = 0; i < nsym; i++) {
        m->reduced[i] = reduced_class_of_letter(letters[i]);
    }

    fill_counters(m->o0, SEQ_MAX_SYMBOLS);
    fill_counters(m->local0, SEQ_MAX_SYMBOLS);
    m->o1 = alloc_counters((size_t)SEQ_MAX_SYMBOLS * SEQ_MAX_SYMBOLS);
    m->local1 = alloc_counters((size_t)SEQ_MAX_SYMBOLS * SEQ_MAX_SYMBOLS);
    m->o2 = alloc_counters((size_t)SEQ_MAX_SYMBOLS * SEQ_MAX_SYMBOLS * SEQ_MAX_SYMBOLS);
    m->o3 = alloc_counters((size_t)1 << 20);

    unsigned bits = 18;
    while (bits < 25 && ((size_t)1 << bits) < n * 16U) {
        bits++;
    }
    m->hashed = alloc_counters((size_t)1 << bits);
    m->hashed_mask = ((uint64_t)1 << bits) - 1U;

    unsigned tbits = bits > 24 ? 24 : bits;
    m->tolerant_next = rpz_malloc((size_t)1 << tbits);
    memset(m->tolerant_next, 0xFF, (size_t)1 << tbits);
    m->tolerant_mask = ((uint64_t)1 << tbits) - 1U;
    m->tolerant_hist = UINT32_MAX;

    unsigned sbits = bits > 22 ? 22 : bits;
    size_t seed_entries = ((size_t)1 << sbits) * SEED_WAYS;
    m->seed_exact = rpz_malloc_array(seed_entries, sizeof(uint32_t));
    m->seed_reduced = rpz_malloc_array(seed_entries, sizeof(uint32_t));
    memset(m->seed_exact, 0xFF, seed_entries * sizeof(uint32_t));
    memset(m->seed_reduced, 0xFF, seed_entries * sizeof(uint32_t));
    m->seed_mask = (uint32_t)(((size_t)1 << sbits) - 1U);

    fill_counters(&m->copy_ctr[0][0][0], (size_t)TOP_EXPERTS * QUALITY_LEVELS * 2U);
    /* Indexed by rank, predicted symbol, quality bucket and tree node. */
    m->subst_ctr = alloc_counters((size_t)TOP_EXPERTS * SEQ_MAX_SYMBOLS * 6U * SEQ_MAX_SYMBOLS);
    m->vote_ctr = alloc_counters((size_t)SEQ_MAX_SYMBOLS * 8U * SEQ_MAX_SYMBOLS);

    /* Input count must stay consistent with model_code_symbol(). */
    int inputs = 5; /* o0, o1, o2, o3, bias */
    if (cfg->use_high_order) {
        inputs += 2;
    }
    if (cfg->use_local) {
        inputs += 2;
    }
    if (cfg->use_tolerant) {
        inputs += 1;
    }
    if (cfg->use_copy) {
        inputs += TOP_EXPERTS;
        if (cfg->use_subst) {
            inputs += TOP_EXPERTS + 1;
        }
    }
    if (inputs > N_INPUTS_MAX) {
        rpz_die("internal error: too many residue model inputs");
    }
    m->ninputs = inputs;
    cm_mixer_init(&m->mix_expert, inputs, SEQ_MAX_SYMBOLS * QUALITY_LEVELS, 3);
    cm_mixer_init(&m->mix_order1, inputs, SEQ_MAX_SYMBOLS * SEQ_MAX_SYMBOLS, 3);
    cm_apm_init(&m->apm1, SEQ_MAX_SYMBOLS * SEQ_MAX_SYMBOLS);
    cm_apm_init(&m->apm2, SEQ_MAX_SYMBOLS * 8);
}

static void model_free(SeqModel *m)
{
    free(m->o1);
    free(m->local1);
    free(m->o2);
    free(m->o3);
    free(m->hashed);
    free(m->tolerant_next);
    free(m->seed_exact);
    free(m->seed_reduced);
    free(m->subst_ctr);
    free(m->vote_ctr);
    cm_mixer_free(&m->mix_expert);
    cm_mixer_free(&m->mix_order1);
    cm_apm_free(&m->apm1);
    cm_apm_free(&m->apm2);
}

static unsigned popcount16(uint32_t hist)
{
    unsigned n = 0;
    for (hist &= 0xFFFFU; hist != 0; hist &= hist - 1U) {
        n++;
    }
    return n;
}

/** Summary of the experts' opinions for the symbol about to be coded. */
typedef struct {
    int top_sym[TOP_EXPERTS];     /* predicted symbol per rank; -1 when absent */
    unsigned top_q[TOP_EXPERTS];  /* hits in the last 16 per rank */
    int vote_sym;                 /* quality-weighted plurality symbol, or -1 */
    unsigned vote_margin;         /* confidence bucket of the plurality, 0-7 */
} ExpertView;

static void experts_view(const SeqModel *m, const uint8_t *syms, ExpertView *v)
{
    for (int i = 0; i < TOP_EXPERTS; i++) {
        v->top_sym[i] = -1;
        v->top_q[i] = 0;
    }
    uint32_t votes[SEQ_MAX_SYMBOLS] = {0};
    uint32_t total = 0;
    for (int e = 0; e < m->nexperts; e++) {
        unsigned q = popcount16(m->experts[e].hist);
        int sym = syms[m->experts[e].ptr];
        /* Insertion into the short list of best experts. */
        for (int r = 0; r < TOP_EXPERTS; r++) {
            if (v->top_sym[r] < 0 || q > v->top_q[r]) {
                for (int s = TOP_EXPERTS - 1; s > r; s--) {
                    v->top_sym[s] = v->top_sym[s - 1];
                    v->top_q[s] = v->top_q[s - 1];
                }
                v->top_sym[r] = sym;
                v->top_q[r] = q;
                break;
            }
        }
        uint32_t w = q * q + 1U;
        votes[sym] += w;
        total += w;
    }
    v->vote_sym = -1;
    v->vote_margin = 0;
    if (total > 0) {
        uint32_t best = 0;
        for (int s = 0; s < m->nsym; s++) {
            if (votes[s] > best) {
                best = votes[s];
                v->vote_sym = s;
            }
        }
        /* Bucket jointly on agreement and on the absolute weight of the vote. */
        unsigned share = (unsigned)(best * 3U / (total + 1U));
        unsigned weight = rpz_bitlen(best) / 3U;
        v->vote_margin = share + 3U * (weight > 1U ? 1U : weight);
    }
}

/** Code one symbol by walking the binary tree. */
static int model_code_symbol(SeqModel *m, RcCoder *rc, const uint8_t *syms, size_t pos, int sym)
{
    const SymbolTree *t = &m->tree;
    int c1 = pos >= 1 ? syms[pos - 1] : 0;
    int c2 = pos >= 2 ? syms[pos - 2] : 0;
    int c3 = pos >= 3 ? syms[pos - 3] : 0;

    uint64_t hist4 = 0;
    uint64_t hist5 = 0;
    if (m->cfg.use_high_order) {
        for (size_t k = 1; k <= 5 && k <= pos; k++) {
            uint64_t s = (uint64_t)syms[pos - k] + 1U;
            if (k <= 4) {
                hist4 = hist4 * 37U + s;
            }
            hist5 = hist5 * 37U + s;
        }
        hist4 = rpz_hash_mix(UINT64_C(0xA4), hist4);
        hist5 = rpz_hash_mix(UINT64_C(0xA5), hist5);
    }

    uint64_t tol_key = 0;
    int tol_pred = -1;
    uint64_t tol_table_ctx = 0;
    if (m->cfg.use_tolerant) {
        tol_key = rpz_hash_mix(UINT64_C(0xA7), m->tolerant_ctx);
        int stored = m->tolerant_next[(tol_key >> 20) & m->tolerant_mask];
        tol_pred = stored != 0xFF ? stored : -1;
        tol_table_ctx = rpz_hash_mix(UINT64_C(0xA8), tol_key);
    }

    ExpertView view;
    memset(&view, 0, sizeof(view));
    view.vote_sym = -1;
    for (int r = 0; r < TOP_EXPERTS; r++) {
        view.top_sym[r] = -1;
    }
    if (m->cfg.use_copy) {
        experts_view(m, syms, &view);
    }

    /* Walk from the root; `node` is an internal node index. */
    int node = 0;
    uint32_t path = 0;
    unsigned depth = 0;
    while (node >= 0) {
        size_t un = (size_t)node;
        CmCounter *c_o0 = &m->o0[un];
        CmCounter *c_o1 = &m->o1[(size_t)c1 * SEQ_MAX_SYMBOLS + un];
        CmCounter *c_o2 = &m->o2[((size_t)c2 * SEQ_MAX_SYMBOLS + (size_t)c1) * SEQ_MAX_SYMBOLS + un];
        size_t o3_index = (((size_t)c3 << 15) | ((size_t)c2 << 10) | ((size_t)c1 << 5) | un) &
                          (((size_t)1 << 20) - 1U);
        CmCounter *c_o3 = &m->o3[o3_index];
        cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_o0)));
        cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_o1)));
        cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_o2)));
        cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_o3)));

        CmCounter *c_h4 = NULL;
        CmCounter *c_h5 = NULL;
        if (m->cfg.use_high_order) {
            c_h4 = &m->hashed[(rpz_hash_mix(hist4, un) >> 24) & m->hashed_mask];
            c_h5 = &m->hashed[(rpz_hash_mix(hist5, un) >> 24) & m->hashed_mask];
            cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_h4)));
            cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_h5)));
        }
        CmCounter *c_l0 = NULL;
        CmCounter *c_l1 = NULL;
        if (m->cfg.use_local) {
            c_l0 = &m->local0[un];
            c_l1 = &m->local1[(size_t)c1 * SEQ_MAX_SYMBOLS + un];
            cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_l0)));
            cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_l1)));
        }
        CmCounter *c_tol = NULL;
        if (m->cfg.use_tolerant) {
            c_tol = &m->hashed[(rpz_hash_mix(tol_table_ctx, un) >> 24) & m->hashed_mask];
            cm_mixer_add(&m->mix_expert, cm_stretch(cm_counter_p12(*c_tol)));
        }

        /* Copy experts: which way each one predicts this branch, if it is still
         * on the path to its predicted symbol. */
        CmCounter *c_copy[TOP_EXPERTS] = {NULL, NULL, NULL};
        CmCounter *c_subst[TOP_EXPERTS] = {NULL, NULL, NULL};
        CmCounter *c_vote = NULL;
        if (m->cfg.use_copy) {
            for (int r = 0; r < TOP_EXPERTS; r++) {
                int stretched = 0;
                int ps = view.top_sym[r];
                if (ps >= 0) {
                    unsigned len = t->code_len[ps];
                    if (depth < len && (t->code[ps] >> (len - depth)) == path) {
                        int expected = (int)((t->code[ps] >> (len - depth - 1U)) & 1U);
                        c_copy[r] = &m->copy_ctr[r][view.top_q[r]][expected];
                        stretched = cm_stretch(cm_counter_p12(*c_copy[r]));
                    }
                }
                cm_mixer_add(&m->mix_expert, stretched);
                if (m->cfg.use_subst) {
                    /* Learned substitution distribution: applies on every node,
                     * including those off the predicted symbol's path. */
                    int st2 = 0;
                    if (ps >= 0) {
                        unsigned qb = view.top_q[r] >= 15 ? 5U : view.top_q[r] / 3U;
                        size_t idx = (((size_t)r * SEQ_MAX_SYMBOLS + (size_t)ps) * 6U + qb) *
                                         SEQ_MAX_SYMBOLS + un;
                        c_subst[r] = &m->subst_ctr[idx];
                        st2 = cm_stretch(cm_counter_p12(*c_subst[r]));
                    }
                    cm_mixer_add(&m->mix_expert, st2);
                }
            }
            if (m->cfg.use_subst) {
                int st3 = 0;
                if (view.vote_sym >= 0) {
                    size_t idx = ((size_t)view.vote_sym * 8U + view.vote_margin) * SEQ_MAX_SYMBOLS +
                                 un;
                    c_vote = &m->vote_ctr[idx];
                    st3 = cm_stretch(cm_counter_p12(*c_vote));
                }
                cm_mixer_add(&m->mix_expert, st3);
            }
        }
        cm_mixer_add(&m->mix_expert, 256);

        /* Both mixers see identical inputs. */
        memcpy(m->mix_order1.inputs, m->mix_expert.inputs, (size_t)m->ninputs * sizeof(int32_t));
        m->mix_order1.n_added = m->mix_expert.n_added;

        int qbest = view.top_sym[0] >= 0 ? (int)view.top_q[0] : 0;
        int st_a = cm_mixer_mix(&m->mix_expert, node * QUALITY_LEVELS + qbest);
        int st_b = cm_mixer_mix(&m->mix_order1, c1 * SEQ_MAX_SYMBOLS + node);
        int st = (st_a + st_b) / 2;
        int p_mix = cm_squash(st);
        int p_a1 = cm_apm_refine(&m->apm1, st, c1 * SEQ_MAX_SYMBOLS + node);
        int vote_ctx = view.vote_sym >= 0 ? (int)view.vote_margin : 0;
        int p_a2 = cm_apm_refine(&m->apm2, st, node * 8 + vote_ctx);
        int p12 = (2 * p_mix + p_a1 + p_a2 + 2) >> 2;
        uint32_t p16 = cm_clamp_p16((uint32_t)p12 << 4);

        int bit = 0;
        if (!rc_is_decoder(rc)) {
            unsigned len = t->code_len[sym];
            bit = (int)((t->code[sym] >> (len - depth - 1U)) & 1U);
        }
        bit = rc_code_bit(rc, bit, p16);

        cm_counter_update(c_o0, bit, LIMIT_STATIONARY);
        cm_counter_update(c_o1, bit, LIMIT_STATIONARY);
        cm_counter_update(c_o2, bit, LIMIT_STATIONARY);
        cm_counter_update(c_o3, bit, LIMIT_HIGH_ORDER);
        if (c_h4 != NULL) {
            cm_counter_update(c_h4, bit, LIMIT_HIGH_ORDER);
            cm_counter_update(c_h5, bit, LIMIT_HIGH_ORDER);
        }
        if (c_l0 != NULL) {
            cm_counter_update(c_l0, bit, LIMIT_LOCAL_0);
            cm_counter_update(c_l1, bit, LIMIT_LOCAL_1);
        }
        if (c_tol != NULL) {
            cm_counter_update(c_tol, bit, LIMIT_HIGH_ORDER);
        }
        for (int r = 0; r < TOP_EXPERTS; r++) {
            if (c_copy[r] != NULL) {
                cm_counter_update(c_copy[r], bit, LIMIT_STATIONARY);
            }
            if (c_subst[r] != NULL) {
                cm_counter_update(c_subst[r], bit, LIMIT_STATIONARY);
            }
        }
        if (c_vote != NULL) {
            cm_counter_update(c_vote, bit, LIMIT_STATIONARY);
        }
        cm_mixer_update(&m->mix_expert, bit);
        cm_mixer_update(&m->mix_order1, bit);
        cm_apm_update(&m->apm1, bit, 7);
        cm_apm_update(&m->apm2, bit, 7);

        path = (path << 1) | (uint32_t)bit;
        depth++;
        node = t->child[node][bit];
    }
    int coded = ~node;

    /* Tolerant context: extend with the prediction when there is one, so the
     * context carries on across a substitution. */
    if (m->cfg.use_tolerant) {
        m->tolerant_next[(tol_key >> 20) & m->tolerant_mask] = (uint8_t)coded;
        int hit = tol_pred == coded;
        m->tolerant_hist = (m->tolerant_hist << 1) | (uint32_t)hit;
        int misses = 16 - (int)popcount16(m->tolerant_hist);
        int next = tol_pred >= 0 ? tol_pred : coded;
        uint64_t order_mask = ((uint64_t)1 << (6 * TOLERANT_ORDER)) - 1U;
        m->tolerant_ctx = ((m->tolerant_ctx << 6) | (uint64_t)next) & order_mask;
        if (misses > TOLERANT_MAX_MISSES) {
            /* Lost synchronisation: rebuild the context from the true history. */
            uint64_t rebuilt = 0;
            size_t have = pos + 1U;
            for (size_t k = TOLERANT_ORDER; k >= 1; k--) {
                int s = k == 1 ? coded : (have >= k ? syms[pos + 1U - k] : 0);
                rebuilt = (rebuilt << 6) | (uint64_t)s;
            }
            m->tolerant_ctx = rebuilt;
            m->tolerant_hist = UINT32_MAX;
        }
    }
    return coded;
}

/** Try to start an expert at candidate position cand (the next-symbol pointer). */
static void experts_try_add(SeqModel *m, const uint8_t *syms, size_t pos, size_t cand)
{
    if (cand >= pos) {
        return;
    }
    for (int e = 0; e < m->nexperts; e++) {
        if (m->experts[e].ptr == cand) {
            return;
        }
    }
    /* Vet the seed by counting agreement looking backward from it, which also
     * initialises the hit history without a burn-in period. */
    uint32_t hist = 0;
    unsigned matches = 0;
    for (unsigned k = 1; k <= VERIFY_WINDOW && k <= cand; k++) {
        uint8_t a = syms[cand - k];
        uint8_t b = syms[pos - k];
        if (a == b) {
            matches++;
            if (k <= 16) {
                hist |= (uint32_t)1 << (k - 1U);
            }
        }
    }
    if (matches < VERIFY_MIN_MATCH) {
        return;
    }
    int slot;
    if (m->nexperts < MAX_EXPERTS) {
        slot = m->nexperts++;
    } else {
        /* Replace the worst expert, but only by a better candidate. */
        slot = 0;
        unsigned worst = 17;
        for (int e = 0; e < m->nexperts; e++) {
            unsigned q = popcount16(m->experts[e].hist);
            if (q < worst) {
                worst = q;
                slot = e;
            }
        }
        if (popcount16(hist) <= worst) {
            return;
        }
    }
    m->experts[slot].ptr = cand;
    m->experts[slot].hist = hist;
}

/** Look up and refresh one seed bucket; the most recent position goes first. */
static void seed_probe(SeqModel *m, uint32_t *table, uint32_t h, const uint8_t *syms, size_t pos)
{
    uint32_t *bucket = &table[(size_t)h * SEED_WAYS];
    for (int w = 0; w < SEED_WAYS; w++) {
        if (bucket[w] != UINT32_MAX) {
            experts_try_add(m, syms, pos, bucket[w]);
        }
    }
    memmove(bucket + 1, bucket, (SEED_WAYS - 1) * sizeof(uint32_t));
    bucket[0] = (uint32_t)pos;
}

/** Advance the copy experts over a coded symbol and seek new ones. */
static void experts_update(SeqModel *m, const uint8_t *syms, size_t pos)
{
    int coded = syms[pos];
    int kept = 0;
    for (int e = 0; e < m->nexperts; e++) {
        Expert x = m->experts[e];
        uint32_t hit = syms[x.ptr] == coded;
        x.hist = (x.hist << 1) | hit;
        x.ptr++;
        if (popcount16(x.hist) >= DROP_BELOW_HITS && x.ptr <= pos) {
            m->experts[kept++] = x;
        }
    }
    m->nexperts = kept;

    size_t next = pos + 1U;
    if (next >= SEED_EXACT_K) {
        uint64_t h = 0;
        for (size_t k = 1; k <= SEED_EXACT_K; k++) {
            h = h * 37U + syms[next - k];
        }
        uint32_t idx = (uint32_t)(rpz_hash_mix(UINT64_C(0xB1), h) >> 32) & m->seed_mask;
        seed_probe(m, m->seed_exact, idx, syms, next);
    }
    if (m->cfg.use_reduced && next >= SEED_REDUCED_K) {
        uint64_t h = 0;
        for (size_t k = 1; k <= SEED_REDUCED_K; k++) {
            h = h * 11U + m->reduced[syms[next - k]];
        }
        uint32_t idx = (uint32_t)(rpz_hash_mix(UINT64_C(0xB2), h) >> 32) & m->seed_mask;
        seed_probe(m, m->seed_reduced, idx, syms, next);
    }
}

int seq_compress(ByteBuf *out, const uint8_t *letters, size_t n, const SeqConfig *cfg)
{
    uint32_t freq[256] = {0};
    for (size_t i = 0; i < n; i++) {
        freq[letters[i]]++;
    }
    int nsym = 0;
    uint8_t alphabet[SEQ_MAX_SYMBOLS];
    uint32_t counts[SEQ_MAX_SYMBOLS];
    int map[256];
    for (int c = 0; c < 256; c++) {
        map[c] = -1;
        if (freq[c] != 0) {
            if (nsym == SEQ_MAX_SYMBOLS) {
                return 0;
            }
            alphabet[nsym] = (uint8_t)c;
            counts[nsym] = freq[c];
            map[c] = nsym++;
        }
    }
    if (n >= UINT32_MAX - 1U) {
        return 0;
    }

    /* Only the magnitude of each count is transmitted: it is enough to shape the
     * tree, and keeps the header small for single-sequence files. */
    bb_put_varint(out, (uint64_t)n);
    bb_put(out, (uint8_t)nsym);
    for (int i = 0; i < nsym; i++) {
        bb_put(out, alphabet[i]);
        counts[i] = UINT32_C(1) << (rpz_bitlen(counts[i]) - 1U);
        bb_put(out, (uint8_t)(rpz_bitlen(counts[i]) - 1U));
    }
    ByteBuf coded;
    bb_init(&coded);
    if (nsym >= 2) {
        uint8_t *syms = rpz_malloc(n + 1U);
        for (size_t i = 0; i < n; i++) {
            syms[i] = (uint8_t)map[letters[i]];
        }
        SeqModel *m = rpz_malloc(sizeof(SeqModel));
        model_init(m, cfg, nsym, counts, alphabet, n);
        RcCoder rc;
        rc_init_encoder(&rc, &coded);
        for (size_t i = 0; i < n; i++) {
            model_code_symbol(m, &rc, syms, i, syms[i]);
            if (cfg->use_copy) {
                experts_update(m, syms, i);
            }
        }
        rc_finish(&rc);
        model_free(m);
        free(m);
        free(syms);
    }
    bb_put_blob(out, coded.data, coded.len);
    bb_free(&coded);
    return 1;
}

uint8_t *seq_decompress(ByteReader *in, size_t *n, const SeqConfig *cfg)
{
    uint64_t len64 = br_get_varint(in);
    int nsym = br_get(in);
    if (len64 >= UINT32_MAX - 1U || nsym > SEQ_MAX_SYMBOLS) {
        rpz_die("corrupt residue stream header");
    }
    size_t len = (size_t)len64;
    uint8_t alphabet[SEQ_MAX_SYMBOLS];
    uint32_t counts[SEQ_MAX_SYMBOLS];
    for (int i = 0; i < nsym; i++) {
        alphabet[i] = br_get(in);
        unsigned log_count = br_get(in);
        if (log_count > 31U) {
            rpz_die("corrupt residue stream counts");
        }
        counts[i] = UINT32_C(1) << log_count;
    }
    size_t coded_len;
    const uint8_t *coded = br_get_blob(in, &coded_len);
    uint8_t *out = rpz_malloc(len + 1U);
    if (nsym < 2) {
        memset(out, nsym == 1 ? alphabet[0] : 0, len);
    } else {
        uint8_t *syms = rpz_malloc(len + 1U);
        SeqModel *m = rpz_malloc(sizeof(SeqModel));
        model_init(m, cfg, nsym, counts, alphabet, len);
        RcCoder rc;
        rc_init_decoder(&rc, coded, coded_len);
        for (size_t i = 0; i < len; i++) {
            int s = model_code_symbol(m, &rc, syms, i, 0);
            syms[i] = (uint8_t)s;
            out[i] = alphabet[s];
            if (cfg->use_copy) {
                experts_update(m, syms, i);
            }
        }
        model_free(m);
        free(m);
        free(syms);
    }
    out[len] = 0;
    *n = len;
    return out;
}
