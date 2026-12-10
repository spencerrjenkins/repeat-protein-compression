/**
 * @file localpred.c
 * @brief Implementation of local-frame prediction and of the rate estimate.
 */
#include "localpred.h"

#include <math.h>

#include "geom.h"

enum { FRAME_CANDIDATES = 6 };

static void loop_point(const CoordAccess *l, uint32_t atom, double p[3])
{
    p[0] = (double)l->x[atom];
    p[1] = (double)l->y[atom];
    p[2] = (double)l->z[atom];
}

int32_t round_to_grid(double v)
{
    double r = floor(v + 0.5);
    if (!(r > -2147483000.0 && r < 2147483000.0)) {
        return 0; /* also catches NaN */
    }
    return (int32_t)r;
}

double residual_cost_bits(int64_t e)
{
    double mag = (double)(e < 0 ? -e : e);
    return 1.0 + log2(1.0 + mag);
}

int32_t quantise_residual(int64_t e, int32_t delta)
{
    if (delta == 0) {
        return (int32_t)e;
    }
    int64_t step = 2 * (int64_t)delta + 1;
    int64_t mag = (e < 0 ? -e : e) + delta;
    int64_t q = mag / step;
    return (int32_t)(e < 0 ? -q : q);
}

/** A neighbouring atom usable as a frame point. */
typedef struct {
    int64_t dist2;      /* squared distance from the template atom, in the template */
    uint32_t target;    /* reconstructed atom in the target */
    uint32_t tmpl;      /* its counterpart in the template */
} FrameCand;

/** Keep the list sorted by distance, discarding whichever entry falls off the end. */
static void frame_cand_insert(FrameCand *list, int *n, FrameCand c)
{
    int i;
    if (*n < FRAME_CANDIDATES) {
        i = (*n)++;
    } else if (c.dist2 < list[FRAME_CANDIDATES - 1].dist2) {
        i = FRAME_CANDIDATES - 1;
    } else {
        return;
    }
    while (i > 0 && list[i - 1].dist2 > c.dist2) {
        list[i] = list[i - 1];
        i--;
    }
    list[i] = c;
}

int predict_local(const CoordAccess *l, size_t r, uint32_t i, uint32_t tatom, const int32_t *map,
                  const int32_t *prev_map, double pred[3])
{
    const StructView *v = l->v;
    const Residue *res = &v->res[r];
    int32_t tx = l->x[tatom];
    int32_t ty = l->y[tatom];
    int32_t tz = l->z[tatom];
    FrameCand cands[FRAME_CANDIDATES];
    int ncand = 0;

    for (uint32_t j = 0; j < i; j++) {
        if (map[j] < 0) {
            continue;
        }
        int64_t dx = (int64_t)l->x[map[j]] - tx;
        int64_t dy = (int64_t)l->y[map[j]] - ty;
        int64_t dz = (int64_t)l->z[map[j]] - tz;
        FrameCand c = {dx * dx + dy * dy + dz * dz, res->first + j, (uint32_t)map[j]};
        frame_cand_insert(cands, &ncand, c);
    }
    if (prev_map != NULL) {
        const Residue *pres = &v->res[r - 1U];
        for (uint32_t j = 0; j < pres->natoms; j++) {
            if (prev_map[j] < 0) {
                continue;
            }
            int64_t dx = (int64_t)l->x[prev_map[j]] - tx;
            int64_t dy = (int64_t)l->y[prev_map[j]] - ty;
            int64_t dz = (int64_t)l->z[prev_map[j]] - tz;
            FrameCand c = {dx * dx + dy * dy + dz * dz, pres->first + j, (uint32_t)prev_map[j]};
            frame_cand_insert(cands, &ncand, c);
        }
    }
    if (ncand == 0) {
        return 0;
    }

    /* Find the first non-degenerate triple, preferring the nearest atoms. */
    double tp[3];
    loop_point(l, tatom, tp);
    for (int b = 1; b < ncand - 1; b++) {
        for (int c = b + 1; c < ncand; c++) {
            double a0[3];
            double b0[3];
            double c0[3];
            double a1[3];
            double b1[3];
            double c1[3];
            loop_point(l, cands[0].tmpl, a0);
            loop_point(l, cands[b].tmpl, b0);
            loop_point(l, cands[c].tmpl, c0);
            LocalFrame ft;
            if (!geom_frame(a0, b0, c0, &ft)) {
                continue;
            }
            loop_point(l, cands[0].target, a1);
            loop_point(l, cands[b].target, b1);
            loop_point(l, cands[c].target, c1);
            LocalFrame fr;
            if (!geom_frame(a1, b1, c1, &fr)) {
                continue;
            }
            double local[3];
            geom_to_local(&ft, tp, local);
            geom_from_local(&fr, local, pred);
            return 2;
        }
    }

    /* Too few independent neighbours: carry the offset from the nearest one. */
    double t0[3];
    double r0[3];
    loop_point(l, cands[0].tmpl, t0);
    loop_point(l, cands[0].target, r0);
    for (int k = 0; k < 3; k++) {
        pred[k] = r0[k] + tp[k] - t0[k];
    }
    return 1;
}

