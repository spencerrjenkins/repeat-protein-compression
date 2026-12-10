/**
 * @file coord.h
 * @brief Closed-loop predictive coding of atomic coordinates.
 *
 * All strategies share this loop: for each atom, in file order, form a prediction
 * from already reconstructed atoms only, then code the integer residual on the
 * Cartesian grid.  The prediction is computed from reconstructed values, so
 * rounding errors cannot accumulate along the chain, in contrast to open-loop
 * reconstruction from internal coordinates.
 *
 * The strategies differ only in how they predict:
 *
 *  - CODER_DELTA: previous atom.  The MMTF-style reference.
 *  - CODER_DICT:  no repeats.  Local-frame prediction from the most recent residue
 *                 of the same type in a similar backbone state.  This is the
 *                 control for the two geometric strategies.
 *  - CODER_S1:    sequence-derived copy pointers with translation-only prediction,
 *                 chosen against the previous atom by recent performance.  Uses no
 *                 3D geometry, and tests whether sequence copy models transfer to
 *                 coordinates as they stand.
 *  - CODER_S2:    a rigid-body transform per template segment.
 *  - CODER_S3:    template-guided local frames.  Each atom is placed relative to
 *                 its nearest reconstructed neighbours, as its template counterpart
 *                 was relative to theirs.
 *
 * Near-lossless operation: residuals are quantised with step 2*d + 1 grid units,
 * which bounds the error on each axis by d (Weinberger et al., 2000, NEAR-LOCO;
 * Di and Cappello, 2016, SZ).  d = 0 is lossless.
 */
#ifndef RPZ_COORD_H
#define RPZ_COORD_H

#include <stddef.h>
#include <stdint.h>

#include "bytebuf.h"
#include "rangecoder.h"
#include "structview.h"
#include "templates.h"

/** Coordinate coding method. */
typedef enum {
    CODER_DELTA = 0,
    CODER_DICT = 1,
    CODER_S1 = 2,
    CODER_S2 = 3,
    CODER_S3 = 4
} CoderKind;

/** What the encoder observed, for reporting. */
typedef struct {
    size_t atoms_by_source[6];   /**< Atoms per prediction source. */
    size_t nsegments;            /**< Template segments. */
    size_t templated_residues;   /**< Residues covered by a template. */
} CoordStats;

/** Serialise a segment list. */
void coord_write_segments(ByteBuf *out, const Segment *segs, size_t nseg, CoderKind kind);

/** Parse a segment list; rejects lists a valid encoder cannot produce. */
Segment *coord_read_segments(const uint8_t *data, size_t len, size_t nres, CoderKind kind,
                             size_t *nseg);

/**
 * Encode or decode all coordinates; the direction follows the coder.
 *
 * @param rc        Arithmetic coder.
 * @param v         Residue index.
 * @param kind      Prediction method.
 * @param segs      Template segments for CODER_S2 and CODER_S3.
 * @param nseg      Number of segments.
 * @param delta     Per-axis error bound in grid units; 0 is lossless.
 * @param x,y,z     Coordinates: read while encoding and replaced by their
 *                  reconstruction; written while decoding.
 * @param stats     Receives counters; may be NULL.
 * @param atom_cost If not NULL, receives each atom's estimated cost in bits.
 */
void coord_code(RcCoder *rc, const StructView *v, CoderKind kind, const Segment *segs, size_t nseg,
                int32_t delta, int32_t *x, int32_t *y, int32_t *z, CoordStats *stats, float *atom_cost);

#endif /* RPZ_COORD_H */
