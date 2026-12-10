/**
 * @file templates.c
 * @brief Implementation of the template searches.
 */
#include "templates.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "geom.h"
#include "localpred.h"
#include "rpz_common.h"

enum {
    SEQ_K = 4,             /* residues in a sequence seed */
    STRUCT_K = 4,          /* torsions in a structural seed */
    BUCKET_WAYS = 16,      /* positions retained per seed */
    SEQ_BUCKETS = 1 << 16,
    STRUCT_BUCKETS = 1 << 12,
    MAX_CANDIDATES = 40,
    PROBE_RESIDUES = 6,    /* length of the quick candidate filter */
    TOP_CANDIDATES = 8,    /* candidates evaluated in full after the filter */
    MAX_GROUP = 512,       /* matches MAX_GROUP_ATOMS in structview.c */
    MAX_FIT_ATOMS = 8192   /* rigid fits subsample backbones longer than this */
};

SearchParams search_params_default(double grid_per_angstrom)
{
    SearchParams p;
    p.rigid_side_bits = 140.0;
    p.local_side_bits = 40.0;
    p.xdrop_bits = 200.0;
    p.grid_per_angstrom = grid_per_angstrom;
    p.delta = 0;
    p.use_structural_seeds = 1;
    p.use_sequence_seeds = 1;
    return p;
}

/** Search-time state shared between the two geometric searches. */
typedef struct {
    const StructView *v;
    const int32_t *x;
    const int32_t *y;
    const int32_t *z;
    const SearchParams *p;
    uint32_t *seq_index;     /* SEQ_BUCKETS * BUCKET_WAYS */
    uint32_t *struct_index;  /* STRUCT_BUCKETS * BUCKET_WAYS */
    int32_t *seq_key;        /* per residue; -1 when undefined */
    int32_t *struct_key;     /* per residue; -1 when undefined */
    size_t inserted;         /* residues below this index are indexed */
    double *fit_target;      /* scratch for superposition */
    double *fit_tmpl;
    size_t fit_cap;
    uint32_t *chain_start;   /* first residue of each chain */
    uint32_t nchains;
    const float *atom_cost;  /* per-atom cost under the control */
    int32_t *map;            /* scratch atom maps */
    int32_t *prev_map;
} SearchState;

static void atom_xyz(const SearchState *s, int32_t atom, double out[3])
{
    out[0] = (double)s->x[atom];
    out[1] = (double)s->y[atom];
    out[2] = (double)s->z[atom];
}

static void search_init(SearchState *s, const StructView *v, const int32_t *x, const int32_t *y,
                        const int32_t *z, const float *atom_cost, const SearchParams *p)
{
    memset(s, 0, sizeof(*s));
    s->v = v;
    s->x = x;
    s->y = y;
    s->z = z;
    s->p = p;
    s->atom_cost = atom_cost;
    s->map = rpz_malloc_array(MAX_GROUP, sizeof(int32_t));
    s->prev_map = rpz_malloc_array(MAX_GROUP, sizeof(int32_t));
    size_t seq_size = (size_t)SEQ_BUCKETS * BUCKET_WAYS * sizeof(uint32_t);
    size_t struct_size = (size_t)STRUCT_BUCKETS * BUCKET_WAYS * sizeof(uint32_t);
    s->seq_index = rpz_malloc(seq_size);
    s->struct_index = rpz_malloc(struct_size);
    memset(s->seq_index, 0xFF, seq_size);
    memset(s->struct_index, 0xFF, struct_size);
    s->seq_key = rpz_malloc_array(v->nres + 1U, sizeof(int32_t));
    s->struct_key = rpz_malloc_array(v->nres + 1U, sizeof(int32_t));
    s->fit_cap = MAX_FIT_ATOMS;
    s->fit_target = rpz_malloc_array(s->fit_cap * 3U, sizeof(double));
    s->fit_tmpl = rpz_malloc_array(s->fit_cap * 3U, sizeof(double));

    size_t chains = v->nres > 0 ? v->res[v->nres - 1U].chain + 1U : 0;
    s->chain_start = rpz_malloc_array(chains + 1U, sizeof(uint32_t));
    s->nchains = (uint32_t)chains;
    for (size_t r = v->nres; r-- > 0;) {
        s->chain_start[v->res[r].chain] = (uint32_t)r;
    }

    /* Seed keys for every residue.  Each key spans a window starting at r. */
    for (size_t r = 0; r < v->nres; r++) {
        s->seq_key[r] = -1;
        s->struct_key[r] = -1;
        if (r + SEQ_K <= v->nres && v->res[r].chain == v->res[r + SEQ_K - 1U].chain) {
            uint64_t h = 0;
            for (size_t k = 0; k < SEQ_K; k++) {
                h = rpz_hash_mix(h, (uint64_t)(uint32_t)v->res[r + k].comp);
            }
            s->seq_key[r] = (int32_t)(h >> 48);
        }
        /* STRUCT_K torsions need STRUCT_K + 3 consecutive alpha carbons. */
        if (r + STRUCT_K + 3U <= v->nres &&
            v->res[r].chain == v->res[r + STRUCT_K + 2U].chain) {
            int key = 0;
            int ok = 1;
            for (size_t k = 0; k < STRUCT_K && ok; k++) {
                int32_t a = v->res[r + k].bb[ATOM_CA];
                int32_t b = v->res[r + k + 1U].bb[ATOM_CA];
                int32_t c = v->res[r + k + 2U].bb[ATOM_CA];
                int32_t d = v->res[r + k + 3U].bb[ATOM_CA];
                if (a < 0 || b < 0 || c < 0 || d < 0) {
                    ok = 0;
                    break;
                }
                double pa[3];
                double pb[3];
                double pc[3];
                double pd[3];
                atom_xyz(s, a, pa);
                atom_xyz(s, b, pb);
                atom_xyz(s, c, pc);
                atom_xyz(s, d, pd);
                key = key * 8 + geom_dihedral_octant(pa, pb, pc, pd);
            }
            if (ok) {
                s->struct_key[r] = key;
            }
        }
    }
}

static void search_free(SearchState *s)
{
    free(s->seq_index);
    free(s->struct_index);
    free(s->seq_key);
    free(s->struct_key);
    free(s->fit_target);
    free(s->fit_tmpl);
    free(s->chain_start);
    free(s->map);
    free(s->prev_map);
}

static void bucket_push(uint32_t *bucket, uint32_t value)
{
    memmove(bucket + 1, bucket, (BUCKET_WAYS - 1) * sizeof(uint32_t));
    bucket[0] = value;
}

/** Make every residue below `limit` available as a template. */
static void index_up_to(SearchState *s, size_t limit)
{
    while (s->inserted < limit) {
        size_t r = s->inserted++;
        if (s->seq_key[r] >= 0) {
            bucket_push(&s->seq_index[(size_t)s->seq_key[r] * BUCKET_WAYS], (uint32_t)r);
        }
        if (s->struct_key[r] >= 0) {
            bucket_push(&s->struct_index[(size_t)s->struct_key[r] * BUCKET_WAYS], (uint32_t)r);
        }
    }
}

/** Add a candidate, ignoring duplicates and overflow. */
static void cand_add(uint32_t *cands, int *n, uint32_t c, size_t r)
{
    if (c >= r || *n >= MAX_CANDIDATES) {
        return;
    }
    for (int i = 0; i < *n; i++) {
        if (cands[i] == c) {
            return;
        }
    }
    cands[(*n)++] = c;
}

/** Collect candidate template starts for target residue r. */
static int gather_candidates(const SearchState *s, size_t r, int64_t last_offset, uint32_t *cands)
{
    const StructView *v = s->v;
    int n = 0;
    /* Continue the offset used most recently: the natural choice inside a chain
     * of tandem repeats, or after a loop interrupts a homologous chain. */
    if (last_offset > 0 && (int64_t)r >= last_offset) {
        cand_add(cands, &n, (uint32_t)((int64_t)r - last_offset), r);
    }
    /* The same position in the previous chain, for homo-oligomers and models. */
    uint32_t chain = v->res[r].chain;
    if (chain > 0) {
        uint32_t here = (uint32_t)r - s->chain_start[chain];
        uint32_t prev = s->chain_start[chain - 1U];
        if (prev + here < s->chain_start[chain]) {
            cand_add(cands, &n, prev + here, r);
        }
    }
    if (s->p->use_sequence_seeds && s->seq_key[r] >= 0) {
        const uint32_t *b = &s->seq_index[(size_t)s->seq_key[r] * BUCKET_WAYS];
        for (int w = 0; w < BUCKET_WAYS && b[w] != UINT32_MAX; w++) {
            cand_add(cands, &n, b[w], r);
        }
    }
    if (s->p->use_structural_seeds && s->struct_key[r] >= 0) {
        const uint32_t *b = &s->struct_index[(size_t)s->struct_key[r] * BUCKET_WAYS];
        for (int w = 0; w < BUCKET_WAYS && b[w] != UINT32_MAX; w++) {
            cand_add(cands, &n, b[w], r);
        }
    }
    return n;
}

/** Longest run from (r, c) staying inside one chain on both sides. */
static size_t max_run(const StructView *v, size_t r, size_t c)
{
    size_t len = 1;
    while (r + len < v->nres && v->res[r + len].chain == v->res[r].chain &&
           v->res[c + len].chain == v->res[c].chain) {
        len++;
    }
    return len;
}

/**
 * Superpose the backbone atoms of a run.  Very long runs are subsampled evenly,
 * which barely changes the fit and caps its cost.
 * @param npairs Receives the number of atom pairs used.
 * @return RMSD in grid steps, or a negative value if there are too few pairs.
 */
static double fit_run(SearchState *s, size_t r, size_t c, size_t len, double q[4], double ct[3],
                      double cm[3], size_t *npairs)
{
    const StructView *v = s->v;
    size_t stride = len * 4U > MAX_FIT_ATOMS ? len * 4U / MAX_FIT_ATOMS + 1U : 1U;
    size_t n = 0;
    for (size_t k = 0; k < len; k += stride) {
        const Residue *a = &v->res[r + k];
        const Residue *b = &v->res[c + k];
        for (int m = 0; m < 4; m++) {
            if (a->bb[m] < 0 || b->bb[m] < 0 || n >= s->fit_cap) {
                continue;
            }
            atom_xyz(s, a->bb[m], &s->fit_target[n * 3U]);
            atom_xyz(s, b->bb[m], &s->fit_tmpl[n * 3U]);
            n++;
        }
    }
    *npairs = n;
    if (n < 3) {
        return -1.0;
    }
    return geom_superpose(s->fit_target, s->fit_tmpl, n, q, ct, cm);
}

/** A rigid transform in the form the decoder will reconstruct it. */
typedef struct {
    Segment seg;
    double m[9];
    double origin[3];
    double shift[3];
} RigidFit;

/**
 * Quantise a fitted transform exactly as stored, expressing it about the first template
 * atom, which the decoder knows before the segment begins.
 */
static void quantise_fit(const SearchState *s, size_t r, size_t c, size_t len, const double q[4],
                         const double ct[3], const double cm[3], RigidFit *f)
{
    const StructView *v = s->v;
    memset(&f->seg, 0, sizeof(f->seg));
    f->seg.start = (uint32_t)r;
    f->seg.length = (uint32_t)len;
    f->seg.tmpl = (uint32_t)c;
    atom_xyz(s, (int32_t)v->res[c].first, f->origin);
    double stored[4];
    double sum = 0.0;
    for (int k = 0; k < 3; k++) {
        f->seg.quat[k] = (int32_t)floor(q[k + 1] * TEMPLATE_QUAT_SCALE + 0.5);
        stored[k + 1] = (double)f->seg.quat[k] / TEMPLATE_QUAT_SCALE;
        sum += stored[k + 1] * stored[k + 1];
    }
    stored[0] = sum < 1.0 ? sqrt(1.0 - sum) : 0.0;
    double norm = sqrt(stored[0] * stored[0] + sum);
    for (int k = 0; k < 4; k++) {
        stored[k] /= norm;
    }
    geom_quat_to_matrix(stored, f->m);
    double d[3] = {cm[0] - f->origin[0], cm[1] - f->origin[1], cm[2] - f->origin[2]};
    for (int k = 0; k < 3; k++) {
        double rotated = f->m[3 * k] * d[0] + f->m[3 * k + 1] * d[1] + f->m[3 * k + 2] * d[2];
        f->seg.shift[k] = (int32_t)floor((ct[k] - rotated - f->origin[k]) * TEMPLATE_SHIFT_SCALE + 0.5);
        f->shift[k] = (double)f->seg.shift[k] / TEMPLATE_SHIFT_SCALE;
    }
}

/** Estimated bits saved by a rigid fit against the control, before side information. */
static double rigid_gain(SearchState *s, const RigidFit *f, size_t r, size_t c, size_t len)
{
    const StructView *v = s->v;
    double gain = 0.0;
    for (size_t k = 0; k < len; k++) {
        const Residue *res = &v->res[r + k];
        sv_map_atoms(v, r + k, c + k, s->map);
        for (uint32_t i = 0; i < res->natoms; i++) {
            if (s->map[i] < 0) {
                continue;
            }
            double t[3];
            double a[3];
            atom_xyz(s, s->map[i], t);
            atom_xyz(s, (int32_t)(res->first + i), a);
            double d[3] = {t[0] - f->origin[0], t[1] - f->origin[1], t[2] - f->origin[2]};
            double cost = 0.0;
            for (int ax = 0; ax < 3; ax++) {
                double pred = f->m[3 * ax] * d[0] + f->m[3 * ax + 1] * d[1] +
                              f->m[3 * ax + 2] * d[2] + f->origin[ax] + f->shift[ax];
                int64_t e = (int64_t)a[ax] - round_to_grid(pred);
                cost += residual_cost_bits(quantise_residual(e, s->p->delta));
            }
            gain += (double)s->atom_cost[res->first + i] - cost;
        }
    }
    return gain;
}

/** Fit a run and evaluate its net gain; fills f. Returns a negative value if unusable. */
static double evaluate_rigid(SearchState *s, size_t r, size_t c, size_t len, RigidFit *f)
{
    double q[4];
    double ct[3];
    double cm[3];
    size_t pairs;
    if (fit_run(s, r, c, len, q, ct, cm, &pairs) < 0.0) {
        return -1.0;
    }
    quantise_fit(s, r, c, len, q, ct, cm, f);
    return rigid_gain(s, f, r, c, len) - s->p->rigid_side_bits;
}

/** A candidate that passed the quick filter. */
typedef struct {
    uint32_t tmpl;
    double probe_rmsd;
    size_t limit;
} RankedCand;

/**
 * Keep the candidates whose first residues superpose well, best first.  The filter
 * bounds the cost of the full evaluation.
 */
static int rank_candidates(SearchState *s, size_t r, const uint32_t *cands, int ncand,
                           RankedCand *out)
{
    int kept = 0;
    for (int i = 0; i < ncand; i++) {
        size_t limit = max_run(s->v, r, cands[i]);
        if (limit < 4) {
            continue;
        }
        double q[4];
        double ct[3];
        double cm[3];
        size_t pairs;
        size_t probe = limit < PROBE_RESIDUES ? limit : PROBE_RESIDUES;
        double rmsd = fit_run(s, r, cands[i], probe, q, ct, cm, &pairs);
        if (rmsd < 0.0 || rmsd > 2.5 * s->p->grid_per_angstrom) {
            continue;
        }
        int at;
        if (kept < TOP_CANDIDATES) {
            at = kept++;
        } else if (rmsd < out[TOP_CANDIDATES - 1].probe_rmsd) {
            at = TOP_CANDIDATES - 1;
        } else {
            continue;
        }
        while (at > 0 && out[at - 1].probe_rmsd > rmsd) {
            out[at] = out[at - 1];
            at--;
        }
        out[at].tmpl = cands[i];
        out[at].probe_rmsd = rmsd;
        out[at].limit = limit;
    }
    return kept;
}

Segment *search_rigid(const StructView *v, const int32_t *x, const int32_t *y, const int32_t *z,
                      const float *atom_cost, const SearchParams *p, size_t *nseg)
{
    SearchState s;
    search_init(&s, v, x, y, z, atom_cost, p);
    size_t cap = 64;
    size_t count = 0;
    Segment *segs = rpz_malloc_array(cap, sizeof(Segment));
    int64_t last_offset = 0;

    size_t r = 0;
    while (r < v->nres) {
        index_up_to(&s, r);
        uint32_t cands[MAX_CANDIDATES];
        int ncand = gather_candidates(&s, r, last_offset, cands);
        RankedCand ranked[TOP_CANDIDATES];
        int nranked = rank_candidates(&s, r, cands, ncand, ranked);

        double best_gain = 0.0;
        RigidFit best;
        memset(&best, 0, sizeof(best));

        for (int i = 0; i < nranked; i++) {
            size_t c = ranked[i].tmpl;
            size_t limit = ranked[i].limit;
            /* Grow geometrically while the measured gain improves, then refine the
             * end point by bisection. */
            RigidFit f;
            size_t lo = 0;
            double lo_gain = 0.0;
            RigidFit lo_fit;
            memset(&lo_fit, 0, sizeof(lo_fit));
            size_t len = limit < PROBE_RESIDUES ? limit : PROBE_RESIDUES;
            size_t hi = 0;
            for (;;) {
                double gain = evaluate_rigid(&s, r, c, len, &f);
                if (gain > lo_gain) {
                    lo_gain = gain;
                    lo = len;
                    lo_fit = f;
                } else if (len >= 24U) {
                    /* Short runs cannot yet repay the side information, so only give
                     * up once a run is long enough to have had the chance. */
                    hi = len;
                    break;
                }
                if (len == limit) {
                    hi = len;
                    break;
                }
                len = len * 2U < limit ? len * 2U : limit;
            }
            for (int step = 0; step < 6 && lo != 0 && hi > lo + 1U; step++) {
                size_t mid = lo + (hi - lo) / 2U;
                double gain = evaluate_rigid(&s, r, c, mid, &f);
                if (gain > lo_gain) {
                    lo_gain = gain;
                    lo = mid;
                    lo_fit = f;
                } else {
                    hi = mid;
                }
            }
            if (lo != 0 && lo_gain > best_gain) {
                best_gain = lo_gain;
                best = lo_fit;
            }
        }

        if (best_gain <= 0.0) {
            r++;
            continue;
        }
        if (count == cap) {
            cap *= 2U;
            segs = rpz_realloc(segs, cap * sizeof(Segment));
        }
        segs[count++] = best.seg;
        last_offset = (int64_t)best.seg.start - (int64_t)best.seg.tmpl;
        r += best.seg.length;
    }
    search_free(&s);
    *nseg = count;
    return segs;
}

/** Estimated bits saved at one residue by local-frame prediction from a template. */
static double local_residue_gain(SearchState *s, size_t r, size_t c)
{
    const StructView *v = s->v;
    const Residue *res = &v->res[r];
    sv_map_atoms(v, r, c, s->map);
    const int32_t *prev = NULL;
    if (r > 0 && c > 0 && v->res[r - 1U].chain == res->chain &&
        v->res[c - 1U].chain == v->res[c].chain) {
        sv_map_atoms(v, r - 1U, c - 1U, s->prev_map);
        prev = s->prev_map;
    }
    CoordAccess access = {v, s->x, s->y, s->z};
    double gain = 0.0;
    for (uint32_t i = 0; i < res->natoms; i++) {
        if (s->map[i] < 0) {
            continue;
        }
        double pred[3];
        if (predict_local(&access, r, i, (uint32_t)s->map[i], s->map, prev, pred) == 0) {
            continue;
        }
        uint32_t a = res->first + i;
        int64_t ex = (int64_t)s->x[a] - round_to_grid(pred[0]);
        int64_t ey = (int64_t)s->y[a] - round_to_grid(pred[1]);
        int64_t ez = (int64_t)s->z[a] - round_to_grid(pred[2]);
        double cost = residual_cost_bits(quantise_residual(ex, s->p->delta)) +
                      residual_cost_bits(quantise_residual(ey, s->p->delta)) +
                      residual_cost_bits(quantise_residual(ez, s->p->delta));
        gain += (double)s->atom_cost[a] - cost;
    }
    return gain;
}

Segment *search_local(const StructView *v, const int32_t *x, const int32_t *y, const int32_t *z,
                      const float *atom_cost, const SearchParams *p, size_t *nseg)
{
    SearchState s;
    search_init(&s, v, x, y, z, atom_cost, p);
    size_t cap = 64;
    size_t count = 0;
    Segment *segs = rpz_malloc_array(cap, sizeof(Segment));
    int64_t last_offset = 0;

    size_t r = 0;
    while (r < v->nres) {
        index_up_to(&s, r);
        uint32_t cands[MAX_CANDIDATES];
        int ncand = gather_candidates(&s, r, last_offset, cands);
        RankedCand ranked[TOP_CANDIDATES];
        int nranked = rank_candidates(&s, r, cands, ncand, ranked);

        double best_gain = 0.0;
        size_t best_len = 0;
        uint32_t best_tmpl = 0;

        for (int i = 0; i < nranked; i++) {
            size_t c = ranked[i].tmpl;
            /* X-drop extension (Altschul et al., 1990): accumulate measured gains, stop
             * once the score falls too far below its best, and keep the best prefix. */
            double score = -p->local_side_bits;
            double top = 0.0;
            size_t top_len = 0;
            for (size_t k = 0; k < ranked[i].limit; k++) {
                score += local_residue_gain(&s, r + k, c + k);
                if (score > top) {
                    top = score;
                    top_len = k + 1U;
                } else if (score < top - p->xdrop_bits || (top_len == 0 && k >= 8U)) {
                    break;
                }
            }
            if (top_len != 0 && top > best_gain) {
                best_gain = top;
                best_len = top_len;
                best_tmpl = (uint32_t)c;
            }
        }

        if (best_len == 0) {
            r++;
            continue;
        }
        Segment seg;
        memset(&seg, 0, sizeof(seg));
        seg.start = (uint32_t)r;
        seg.length = (uint32_t)best_len;
        seg.tmpl = best_tmpl;
        if (count == cap) {
            cap *= 2U;
            segs = rpz_realloc(segs, cap * sizeof(Segment));
        }
        segs[count++] = seg;
        last_offset = (int64_t)r - (int64_t)best_tmpl;
        r += best_len;
    }
    search_free(&s);
    *nseg = count;
    return segs;
}

int32_t *assign_symbolic_templates(const StructView *v)
{
    enum { K = 6, TABLE_BITS = 20, MIN_HITS = 4 };
    int32_t *out = rpz_malloc_array(v->nres + 1U, sizeof(int32_t));
    int32_t *table = rpz_malloc_array((size_t)1 << TABLE_BITS, sizeof(int32_t));
    memset(table, 0xFF, ((size_t)1 << TABLE_BITS) * sizeof(int32_t));

    int64_t ptr = -1;
    uint32_t hits = 0;
    for (size_t r = 0; r < v->nres; r++) {
        /* A pointer may not run across a chain boundary on the target side. */
        if (r > 0 && v->res[r].chain != v->res[r - 1U].chain) {
            ptr = -1;
        }
        out[r] = -1;
        if (ptr >= 0 && (size_t)ptr < r) {
            int hit = v->res[ptr].comp == v->res[r].comp;
            hits = (hits << 1) | (uint32_t)hit;
            unsigned pop = 0;
            for (uint32_t h = hits & 0xFFFFU; h != 0; h &= h - 1U) {
                pop++;
            }
            if (pop >= MIN_HITS) {
                out[r] = (int32_t)ptr;
                ptr++;
            } else {
                ptr = -1;
            }
        }
        /* Seed on the K residue names ending just before r, so that the decoder
         * can compute the same lookup before decoding residue r's coordinates. */
        if (r >= K && v->res[r - K].chain == v->res[r - 1U].chain) {
            uint64_t h = 0;
            for (size_t k = 1; k <= K; k++) {
                h = rpz_hash_mix(h, (uint64_t)(uint32_t)v->res[r - k].comp);
            }
            size_t idx = (size_t)(h >> (64 - TABLE_BITS));
            if (ptr < 0 && table[idx] >= 0 && out[r] < 0) {
                ptr = table[idx];
                hits = 0xFFFFU; /* the seed match itself is the initial evidence */
                out[r] = (int32_t)ptr;
                ptr++;
            }
            table[idx] = (int32_t)r;
        }
    }
    free(table);
    return out;
}
