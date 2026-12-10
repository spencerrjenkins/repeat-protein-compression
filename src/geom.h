/**
 * @file geom.h
 * @brief Geometry for coordinate prediction: optimal superposition and local
 *        frames.
 *
 * Determinism: anything the decoder must reproduce uses only addition,
 * subtraction, multiplication, division and square root, which IEEE 754 requires
 * to be correctly rounded.  Library trigonometric functions carry no such
 * guarantee, and none are used.  Fused multiply-add contraction is disabled by
 * the build (-ffp-contract=off), since it changes results between targets.
 */
#ifndef RPZ_GEOM_H
#define RPZ_GEOM_H

#include <stddef.h>

/**
 * Optimal rigid superposition by the quaternion method (Horn, 1987), equivalent
 * in result to the Kabsch (1976) solution.  Encoder only.
 *
 * Finds the rotation q and centroids minimising the RMSD of
 * R(q) (template - c_template) against (target - c_target).
 *
 * @param target    n points, as x,y,z triples.
 * @param tmpl      n points, as x,y,z triples.
 * @param n         Number of points; must be at least 1.
 * @param q         Receives the unit quaternion (w, x, y, z), w >= 0.
 * @param c_target  Receives the target centroid.
 * @param c_tmpl    Receives the template centroid.
 * @return The RMSD after superposition, in input units.
 */
double geom_superpose(const double *target, const double *tmpl, size_t n, double q[4],
                      double c_target[3], double c_tmpl[3]);

/** Convert a unit quaternion to a rotation matrix (row-major). */
void geom_quat_to_matrix(const double q[4], double m[9]);

/** An orthonormal frame anchored at a point. */
typedef struct {
    double origin[3];
    double axis[3][3];
} LocalFrame;

/**
 * Build a frame from three points: the first axis runs from a to b, and the third
 * is normal to the plane a-b-c.
 * @return 1 on success; 0 if the points are coincident or nearly collinear.
 */
int geom_frame(const double a[3], const double b[3], const double c[3], LocalFrame *f);

/** Express a point in a frame's coordinates. */
void geom_to_local(const LocalFrame *f, const double p[3], double local[3]);

/** Convert frame coordinates back to global coordinates. */
void geom_from_local(const LocalFrame *f, const double local[3], double p[3]);

/**
 * Octant of the dihedral angle a-b-c-d: an integer in [0, 7] from the signs and
 * relative size of its sine and cosine, computed without trigonometry.
 */
int geom_dihedral_octant(const double a[3], const double b[3], const double c[3],
                         const double d[3]);

#endif /* RPZ_GEOM_H */
