/**
 * @file templates.h
 * @brief Encoder-side search for repeat templates.
 *
 * A template assigns a run of residues to an earlier run of the same length.  The
 * decoder only reads the resulting segment list, so search cost falls on the
 * encoder alone and the decoder stays linear in the number of atoms.
 *
 * Candidates come from k-mer indexes over residue names and over a discretised
 * alpha-carbon torsion alphabet.  The second index is the point of the design:
 * diverged repeats conserve shape far better than sequence, so seeding on a
 * structural alphabet can reach units with no shared sequence k-mer (compare the
 * 3Di alphabet of Foldseek; van Kempen et al., 2024).
 */
#ifndef RPZ_TEMPLATES_H
#define RPZ_TEMPLATES_H

#include <stddef.h>
#include <stdint.h>

#include "structview.h"

/** One template assignment. */
typedef struct {
    uint32_t start;    /**< First target residue. */
    uint32_t length;   /**< Residues in the run. */
    uint32_t tmpl;     /**< First template residue; tmpl < start. */
    int32_t quat[3];   /**< Rigid mode: x, y, z of the rotation quaternion. */
    int32_t shift[3];  /**< Rigid mode: translation in SHIFT_FRACTION grid steps. */
} Segment;

/** Rotation quaternion components are stored scaled by this value. */
#define TEMPLATE_QUAT_SCALE 1048576.0
/** Translations are stored in units of 1/16 of a coordinate grid step. */
#define TEMPLATE_SHIFT_SCALE 16.0

/** Tunable parameters of the search. */
typedef struct {
    double rigid_side_bits;     /**< Side information per rigid segment (bits). */
    double local_side_bits;     /**< Side information per local segment (bits). */
    double xdrop_bits;          /**< X-drop threshold for local extension (bits). */
    double grid_per_angstrom;   /**< Coordinate grid steps per angstrom. */
    int32_t delta;              /**< Error bound, in grid units. */
    int use_structural_seeds;   /**< Seed on the torsion alphabet as well. */
    int use_sequence_seeds;     /**< Seed on residue-name k-mers. */
} SearchParams;

/** The configuration fixed on the development set. */
SearchParams search_params_default(double grid_per_angstrom);

/**
 * Search for rigid-body segments (Strategy 2).
 *
 * A segment is accepted only if it pays for itself: the estimated cost of its actual
 * residuals, plus its side information, must be below the cost the same atoms have
 * under the no-repeat control.  Literature estimates suggest that many natural
 * repeat units cannot pass this test, so it must be measured rather than assumed.
 *
 * @param x,y,z     Original coordinates in grid steps.
 * @param atom_cost Per-atom cost under the control, from a dry run of coord_code().
 * @param nseg      Receives the number of segments.
 * @return A malloc'd array sorted by start.
 */
Segment *search_rigid(const StructView *v, const int32_t *x, const int32_t *y, const int32_t *z,
                      const float *atom_cost, const SearchParams *p, size_t *nseg);

/** Search for local-frame segments (Strategy 3), under the same acceptance rule. */
Segment *search_local(const StructView *v, const int32_t *x, const int32_t *y, const int32_t *z,
                      const float *atom_cost, const SearchParams *p, size_t *nseg);

/**
 * Assign templates from residue names alone (Strategy 1), using tolerant copy
 * pointers in the manner of copy experts (Cao et al., 2007).  Needs no coordinates
 * and no side information, as the decoder can repeat the computation.
 * @return A malloc'd array holding, per residue, a template index or -1.
 */
int32_t *assign_symbolic_templates(const StructView *v);

#endif /* RPZ_TEMPLATES_H */
