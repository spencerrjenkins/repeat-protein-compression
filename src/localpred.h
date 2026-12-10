/**
 * @file localpred.h
 * @brief Local-frame atom prediction, shared by the coding loop and by the encoder's
 *        rate estimates, so that search evaluates exactly what the coder will use.
 */
#ifndef RPZ_LOCALPRED_H
#define RPZ_LOCALPRED_H

#include <stddef.h>
#include <stdint.h>

#include "structview.h"

/** Read access to coordinates on the integer grid. */
typedef struct {
    const StructView *v;
    const int32_t *x;
    const int32_t *y;
    const int32_t *z;
} CoordAccess;

/**
 * Predict one atom from a template residue.
 *
 * Reconstructed neighbours are ranked by their distance from the atom in the
 * template, which needs no chemistry tables: the nearest atoms are in practice the
 * bonded ones, whose relative geometry is the most conserved.  The atom's position in
 * the frame of its three nearest usable neighbours is carried over to the target.
 *
 * @param a        Coordinates.
 * @param r        Target residue.
 * @param i        Atom offset in the target residue.
 * @param tatom    The template atom corresponding to this atom.
 * @param map      Atom map of residue r to its template residue.
 * @param prev_map Atom map of residue r - 1 to the preceding template residue, or NULL.
 * @param pred     Receives the prediction.
 * @return 2 when a full frame was built, 1 for a translation, 0 for nothing.
 */
int predict_local(const CoordAccess *a, size_t r, uint32_t i, uint32_t tatom, const int32_t *map,
                  const int32_t *prev_map, double pred[3]);

/**
 * Round a prediction to the grid.  Deterministic, since floor() is exact; values out
 * of range, including NaN, map to zero.
 */
int32_t round_to_grid(double v);

/**
 * Approximate cost in bits of coding residual e, used only to compare alternatives in
 * the encoder.  Follows the shape of the Elias-gamma binarisation of the residual coder.
 */
double residual_cost_bits(int64_t e);

/** Quantise a residual for error bound delta, using step 2 * delta + 1. */
int32_t quantise_residual(int64_t e, int32_t delta);

#endif /* RPZ_LOCALPRED_H */
