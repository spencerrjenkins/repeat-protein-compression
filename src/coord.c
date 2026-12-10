/**
 * @file coord.c
 * @brief Implementation of the coordinate predictors and the coding loop.
 */
#include "coord.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "cm.h"
#include "geom.h"
#include "intcoder.h"
#include "localpred.h"
#include "rpz_common.h"

/** The predictor that produced an atom's prediction. */
typedef enum {
    SRC_PREVIOUS = 0,     /* previous atom in the file */
    SRC_COPY_DELTA = 1,   /* previous atom plus the template's displacement */
    SRC_LOCAL_TEMPLATE = 2,
    SRC_RIGID = 3,
    SRC_LOCAL_DICT = 4,
    SRC_TRANSLATE = 5,    /* too few neighbours for a frame */
    SRC_COUNT = 6
} PredSource;

enum {
    MAX_GROUP = 512,      /* matches MAX_GROUP_ATOMS in structview.c */
    DICT_TORSION_BITS = 18,
    DICT_COMP_BITS = 16,
    N_CONTEXTS = 6
};

static void loop_point(const CoordAccess *l, uint32_t atom, double p[3])
{
    p[0] = (double)l->x[atom];
    p[1] = (double)l->y[atom];
    p[2] = (double)l->z[atom];
}

/** Most recent residue with the same type and backbone state. */
typedef struct {
    uint32_t *by_torsion;   /* residue index + 1 */
    uint32_t *by_comp;      /* residue index + 1 */
} ResidueDict;

/** Backbone-state key of the residue preceding r, or 0 if unavailable. */
static uint32_t backbone_state(const CoordAccess *l, size_t r)
{
    const StructView *v = l->v;
    if (r == 0 || v->res[r - 1U].chain != v->res[r].chain) {
        return 0;
    }
    const Residue *p = &v->res[r - 1U];
    if (p->bb[ATOM_N] < 0 || p->bb[ATOM_CA] < 0 || p->bb[ATOM_C] < 0) {
        return 0;
    }
    double n[3];
    double ca[3];
    double c[3];
    loop_point(l, (uint32_t)p->bb[ATOM_N], n);
    loop_point(l, (uint32_t)p->bb[ATOM_CA], ca);
    loop_point(l, (uint32_t)p->bb[ATOM_C], c);
    uint32_t state = 1;
    if (p->bb[ATOM_O] >= 0) {
        /* N-CA-C-O follows the psi torsion, offset by about 180 degrees. */
        double o[3];
        loop_point(l, (uint32_t)p->bb[ATOM_O], o);
        state += (uint32_t)geom_dihedral_octant(n, ca, c, o);
    }
    state *= 8U;
    if (r >= 2 && v->res[r - 2U].chain == v->res[r].chain && v->res[r - 2U].bb[ATOM_C] >= 0) {
        double cm[3];
        loop_point(l, (uint32_t)v->res[r - 2U].bb[ATOM_C], cm);
        state += (uint32_t)geom_dihedral_octant(cm, n, ca, c);
    }
    return state;
}

/** Derive a segment's rotation matrix from its stored quaternion. */
static void segment_matrix(const Segment *s, double m[9])
{
    double q[4];
    double sum = 0.0;
    for (int k = 0; k < 3; k++) {
        q[k + 1] = (double)s->quat[k] / TEMPLATE_QUAT_SCALE;
        sum += q[k + 1] * q[k + 1];
    }
    q[0] = sum < 1.0 ? sqrt(1.0 - sum) : 0.0;
    double norm = sqrt(q[0] * q[0] + sum);
    if (norm <= 0.0) {
        rpz_die("corrupt coordinate stream: zero rotation");
    }
    for (int k = 0; k < 4; k++) {
        q[k] /= norm;
    }
    geom_quat_to_matrix(q, m);
}

void coord_write_segments(ByteBuf *out, const Segment *segs, size_t nseg, CoderKind kind)
{
    bb_put_varint(out, (uint64_t)nseg);
    uint32_t end = 0;
    for (size_t i = 0; i < nseg; i++) {
        const Segment *s = &segs[i];
        bb_put_varint(out, (uint64_t)s->start - end);
        bb_put_varint(out, s->length);
        bb_put_varint(out, (uint64_t)s->start - s->tmpl);
        if (kind == CODER_S2) {
            for (int k = 0; k < 3; k++) {
                bb_put_svarint(out, s->quat[k]);
            }
            for (int k = 0; k < 3; k++) {
                bb_put_svarint(out, s->shift[k]);
            }
        }
        end = s->start + s->length;
    }
}

Segment *coord_read_segments(const uint8_t *data, size_t len, size_t nres, CoderKind kind,
                             size_t *nseg)
{
    ByteReader r;
    br_init(&r, data, len);
    uint64_t n = br_get_varint(&r);
    if (n > nres) {
        rpz_die("corrupt coordinate stream: too many segments");
    }
    Segment *segs = rpz_malloc_array((size_t)n + 1U, sizeof(Segment));
    uint64_t end = 0;
    for (size_t i = 0; i < n; i++) {
        Segment *s = &segs[i];
        memset(s, 0, sizeof(*s));
        uint64_t start = end + br_get_varint(&r);
        uint64_t length = br_get_varint(&r);
        uint64_t back = br_get_varint(&r);
        if (length == 0 || start >= nres || length > nres - start || back == 0 || back > start) {
            rpz_die("corrupt coordinate stream: invalid segment");
        }
        s->start = (uint32_t)start;
        s->length = (uint32_t)length;
        s->tmpl = (uint32_t)(start - back);
        if (kind == CODER_S2) {
            for (int k = 0; k < 3; k++) {
                s->quat[k] = (int32_t)br_get_svarint(&r);
            }
            for (int k = 0; k < 3; k++) {
                s->shift[k] = (int32_t)br_get_svarint(&r);
            }
        }
        end = start + length;
    }
    *nseg = (size_t)n;
    return segs;
}

static uint32_t magnitude_bucket(int64_t e)
{
    uint64_t u = e < 0 ? (uint64_t)(-e) : (uint64_t)e;
    unsigned b = 0;
    while (u != 0) {
        b++;
        u >>= 1;
    }
    return b > 15U ? 15U : b;
}

void coord_code(RcCoder *rc, const StructView *v, CoderKind kind, const Segment *segs, size_t nseg,
                int32_t delta, int32_t *x, int32_t *y, int32_t *z, CoordStats *stats, float *atom_cost)
{
    cm_init_tables();
    int decoding = rc_is_decoder(rc);
    int64_t step = 2 * (int64_t)delta + 1;
    CoordAccess l = {v, x, y, z};
    uint8_t *mag = rpz_calloc(v->natoms + 1U, 1);

    /* Contexts: see the comment at their computation below. */
    static const uint32_t sizes[N_CONTEXTS] = {
        3U * SRC_COUNT * ATOM_CLASSES, 3U * 16U * 16U, 3U * 1024U,
        3U * 16U * SRC_COUNT,          3U * 16U * 16U, 3U * 16U * SRC_COUNT};
    IntCoder ic;
    ic_init(&ic, N_CONTEXTS, sizes, SRC_COUNT, 1023U);

    /* Residue dictionary for the control and for atoms a template cannot supply. */
    ResidueDict dict;
    dict.by_torsion = rpz_calloc((size_t)1 << DICT_TORSION_BITS, sizeof(uint32_t));
    dict.by_comp = rpz_calloc((size_t)1 << DICT_COMP_BITS, sizeof(uint32_t));

    int32_t *symbolic = kind == CODER_S1 ? assign_symbolic_templates(v) : NULL;
    int use_dict = kind == CODER_DICT || kind == CODER_S2 || kind == CODER_S3;

    int32_t *map_t = rpz_malloc_array(MAX_GROUP, sizeof(int32_t));
    int32_t *map_d = rpz_malloc_array(MAX_GROUP, sizeof(int32_t));
    int32_t *prev_t = rpz_malloc_array(MAX_GROUP, sizeof(int32_t));
    int32_t *prev_d = rpz_malloc_array(MAX_GROUP, sizeof(int32_t));

    size_t seg_i = 0;
    double rot[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    double seg_origin[3] = {0.0, 0.0, 0.0};
    double seg_shift[3] = {0.0, 0.0, 0.0};
    size_t seg_loaded = SIZE_MAX;

    /* Running magnitude of recent residuals, in fixed point (four fractional bits). */
    uint32_t running = 8U * 16U;
    uint32_t last_mag = 0;
    /* Exponentially decayed errors of the two predictors competing under S1. */
    uint64_t err_previous = 0;
    uint64_t err_copy = 0;

    for (size_t r = 0; r < v->nres; r++) {
        const Residue *res = &v->res[r];

        /* Template residue for r, if any. */
        int64_t tres = -1;
        if (kind == CODER_S1) {
            tres = symbolic[r];
        } else if (kind == CODER_S2 || kind == CODER_S3) {
            while (seg_i < nseg && r >= (size_t)segs[seg_i].start + segs[seg_i].length) {
                seg_i++;
            }
            if (seg_i < nseg && r >= segs[seg_i].start) {
                tres = (int64_t)segs[seg_i].tmpl + (int64_t)(r - segs[seg_i].start);
                if (stats != NULL) {
                    stats->templated_residues++;
                }
                if (kind == CODER_S2 && seg_loaded != seg_i) {
                    const Segment *s = &segs[seg_i];
                    segment_matrix(s, rot);
                    loop_point(&l, v->res[s->tmpl].first, seg_origin);
                    for (int k = 0; k < 3; k++) {
                        seg_shift[k] = (double)s->shift[k] / TEMPLATE_SHIFT_SCALE;
                    }
                    seg_loaded = seg_i;
                }
            }
        }

        const int32_t *use_prev_t = NULL;
        if (tres >= 0) {
            sv_map_atoms(v, r, (size_t)tres, map_t);
            if (kind == CODER_S3 && r > 0 && tres > 0 && v->res[r - 1U].chain == res->chain &&
                v->res[tres - 1].chain == v->res[tres].chain) {
                sv_map_atoms(v, r - 1U, (size_t)tres - 1U, prev_t);
                use_prev_t = prev_t;
            }
        }

        /* Dictionary lookup: same type and backbone state, else same type. */
        int64_t dres = -1;
        const int32_t *use_prev_d = NULL;
        size_t torsion_slot = 0;
        size_t comp_slot = 0;
        if (use_dict) {
            uint32_t state = backbone_state(&l, r);
            uint64_t ch = rpz_hash_mix(UINT64_C(0xD1), (uint64_t)(uint32_t)res->comp);
            comp_slot = (size_t)(ch >> (64 - DICT_COMP_BITS));
            torsion_slot = (size_t)(rpz_hash_mix(ch, state) >> (64 - DICT_TORSION_BITS));
            uint32_t found = dict.by_torsion[torsion_slot];
            if (found == 0 || v->res[found - 1U].comp != res->comp) {
                found = dict.by_comp[comp_slot];
            }
            if (found != 0 && v->res[found - 1U].comp == res->comp) {
                dres = (int64_t)found - 1;
                sv_map_atoms(v, r, (size_t)dres, map_d);
                if (r > 0 && dres > 0 && v->res[r - 1U].chain == res->chain &&
                    v->res[dres - 1].chain == v->res[dres].chain) {
                    sv_map_atoms(v, r - 1U, (size_t)dres - 1U, prev_d);
                    use_prev_d = prev_d;
                }
            }
        }

        for (uint32_t i = 0; i < res->natoms; i++) {
            uint32_t a = res->first + i;
            double pred[3];
            PredSource src = SRC_PREVIOUS;
            int have = 0;
            int32_t context_atom = -1;

            double prev_point[3] = {0.0, 0.0, 0.0};
            if (a > 0) {
                loop_point(&l, a - 1U, prev_point);
            }

            if (tres >= 0 && map_t[i] >= 0) {
                context_atom = map_t[i];
                double tp[3];
                loop_point(&l, (uint32_t)map_t[i], tp);
                if (kind == CODER_S1) {
                    /* Translation-only copying.  A rotated copy makes it worse than
                     * the plain previous atom, so recent performance arbitrates. */
                    if (i > 0 && map_t[i - 1U] >= 0 && err_copy <= err_previous) {
                        double tq[3];
                        loop_point(&l, (uint32_t)map_t[i - 1U], tq);
                        for (int k = 0; k < 3; k++) {
                            pred[k] = prev_point[k] + tp[k] - tq[k];
                        }
                        src = SRC_COPY_DELTA;
                        have = 1;
                    }
                } else if (kind == CODER_S2) {
                    double d[3] = {tp[0] - seg_origin[0], tp[1] - seg_origin[1],
                                   tp[2] - seg_origin[2]};
                    for (int k = 0; k < 3; k++) {
                        pred[k] = rot[3 * k] * d[0] + rot[3 * k + 1] * d[1] +
                                  rot[3 * k + 2] * d[2] + seg_origin[k] + seg_shift[k];
                    }
                    src = SRC_RIGID;
                    have = 1;
                } else {
                    int got = predict_local(&l, r, i, (uint32_t)map_t[i], map_t, use_prev_t, pred);
                    if (got != 0) {
                        src = got == 2 ? SRC_LOCAL_TEMPLATE : SRC_TRANSLATE;
                        have = 1;
                    }
                }
            }
            if (!have && dres >= 0 && map_d[i] >= 0) {
                context_atom = map_d[i];
                int got = predict_local(&l, r, i, (uint32_t)map_d[i], map_d, use_prev_d, pred);
                if (got != 0) {
                    src = got == 2 ? SRC_LOCAL_DICT : SRC_TRANSLATE;
                    have = 1;
                }
            }
            if (!have) {
                memcpy(pred, prev_point, sizeof(pred));
                src = SRC_PREVIOUS;
            }

            int32_t ipred[3] = {round_to_grid(pred[0]), round_to_grid(pred[1]), round_to_grid(pred[2])};
            int32_t *coords[3] = {x, y, z};

            /* The S1 arbiter needs what both predictors would have said. */
            int32_t copy_alt[3] = {0, 0, 0};
            int have_copy_alt = 0;
            if (kind == CODER_S1 && tres >= 0 && i > 0 && map_t[i] >= 0 && map_t[i - 1U] >= 0) {
                have_copy_alt = 1;
                for (int k = 0; k < 3; k++) {
                    int32_t tv = coords[k][map_t[i]];
                    int32_t tu = coords[k][map_t[i - 1U]];
                    copy_alt[k] = (a > 0 ? coords[k][a - 1U] : 0) + tv - tu;
                }
            }

            uint32_t name = (uint32_t)v->atom_name[a];
            uint32_t aclass = name < v->nnames ? v->name_class[name] : (uint32_t)ATOM_OTHER;
            uint32_t bbucket = 0;
            if (v->bfactor != NULL) {
                int64_t b4 = (int64_t)v->bfactor[a] * 4 / v->bfactor_scale;
                bbucket = magnitude_bucket(b4);
            }
            uint32_t template_mag = context_atom >= 0 ? mag[context_atom] : 0U;
            uint32_t run_bucket = magnitude_bucket((int64_t)(running >> 4));
            uint32_t axis_mag[3] = {0, 0, 0};
            uint32_t atom_max = 0;
            double cost_bits = 0.0;

            for (uint32_t axis = 0; axis < 3; axis++) {
                uint32_t prior = axis == 0 ? last_mag : axis_mag[axis - 1U];
                uint32_t both = axis == 2 ? axis_mag[0] * 16U + axis_mag[1]
                                          : (axis == 1 ? axis_mag[0] * 16U : last_mag);
                uint32_t ctx[N_CONTEXTS];
                /* What predicted this atom, and what kind of atom it is. */
                ctx[0] = (axis * SRC_COUNT + (uint32_t)src) * ATOM_CLASSES + aclass;
                /* Recent residual sizes, tracking local prediction quality. */
                ctx[1] = (axis * 16U + prior) * 16U + run_bucket;
                /* Exact atom identity. */
                ctx[2] = axis * 1024U + (name & 1023U);
                /* Thermal displacement: disordered atoms are less predictable. */
                ctx[3] = (axis * 16U + bbucket) * SRC_COUNT + (uint32_t)src;
                /* Residuals already seen on this atom's other axes. */
                ctx[4] = axis * 256U + both;
                /* How hard the template's own atom was to predict. */
                ctx[5] = (axis * 16U + template_mag) * SRC_COUNT + (uint32_t)src;

                int32_t value = 0;
                int32_t qe = 0;
                if (!decoding) {
                    value = coords[axis][a];
                    qe = quantise_residual((int64_t)value - ipred[axis], delta);
                }
                qe = ic_code(&ic, rc, qe, ctx, (uint32_t)src);
                int64_t rec = (int64_t)ipred[axis] + (int64_t)qe * step;
                if (rec > INT32_MAX || rec < INT32_MIN) {
                    rpz_die("corrupt coordinate stream: value out of range");
                }
                coords[axis][a] = (int32_t)rec;
                if (atom_cost != NULL) {
                    cost_bits += residual_cost_bits(qe);
                }
                uint32_t mb = magnitude_bucket(qe);
                axis_mag[axis] = mb;
                atom_max = mb > atom_max ? mb : atom_max;
            }
            mag[a] = (uint8_t)atom_max;
            if (atom_cost != NULL) {
                atom_cost[a] = (float)cost_bits;
            }
            last_mag = axis_mag[2];
            /* Decay of 1/8 with new samples in the four fractional bits. */
            running = running - (running >> 3) + (atom_max << 1);

            if (kind == CODER_S1) {
                int64_t ep = 0;
                int64_t ec = 0;
                for (int k = 0; k < 3; k++) {
                    int32_t now = coords[k][a];
                    int32_t before = a > 0 ? coords[k][a - 1U] : 0;
                    ep += llabs((long long)now - before);
                    if (have_copy_alt) {
                        ec += llabs((long long)now - copy_alt[k]);
                    }
                }
                if (have_copy_alt) {
                    err_previous = err_previous - (err_previous >> 5) + (uint64_t)ep;
                    err_copy = err_copy - (err_copy >> 5) + (uint64_t)ec;
                }
            }
            if (stats != NULL) {
                stats->atoms_by_source[src]++;
            }
        }

        if (use_dict) {
            dict.by_torsion[torsion_slot] = (uint32_t)r + 1U;
            dict.by_comp[comp_slot] = (uint32_t)r + 1U;
        }
    }

    if (stats != NULL) {
        stats->nsegments = nseg;
    }
    free(map_t);
    free(map_d);
    free(prev_t);
    free(prev_d);
    free(symbolic);
    free(dict.by_torsion);
    free(dict.by_comp);
    free(mag);
    ic_free(&ic);
}
