/**
 * @file geom.c
 * @brief Implementation of the geometry routines.
 */
#include "geom.h"

#include <math.h>

static void sub3(const double a[3], const double b[3], double r[3])
{
    r[0] = a[0] - b[0];
    r[1] = a[1] - b[1];
    r[2] = a[2] - b[2];
}

static double dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void cross3(const double a[3], const double b[3], double r[3])
{
    r[0] = a[1] * b[2] - a[2] * b[1];
    r[1] = a[2] * b[0] - a[0] * b[2];
    r[2] = a[0] * b[1] - a[1] * b[0];
}

/**
 * Largest eigenvalue and eigenvector of a symmetric 4x4 matrix by cyclic Jacobi
 * rotations.  The matrix is destroyed.
 */
static double jacobi_largest(double a[4][4], double v[4])
{
    double e[4][4] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    for (int sweep = 0; sweep < 32; sweep++) {
        double off = 0.0;
        for (int p = 0; p < 3; p++) {
            for (int r = p + 1; r < 4; r++) {
                off += a[p][r] * a[p][r];
            }
        }
        if (off < 1e-22) {
            break;
        }
        for (int p = 0; p < 3; p++) {
            for (int r = p + 1; r < 4; r++) {
                if (fabs(a[p][r]) < 1e-300) {
                    continue;
                }
                double theta = (a[r][r] - a[p][p]) / (2.0 * a[p][r]);
                double t = (theta >= 0.0 ? 1.0 : -1.0) /
                           (fabs(theta) + sqrt(theta * theta + 1.0));
                double c = 1.0 / sqrt(t * t + 1.0);
                double s = t * c;
                for (int k = 0; k < 4; k++) {
                    double akp = a[k][p];
                    double akr = a[k][r];
                    a[k][p] = c * akp - s * akr;
                    a[k][r] = s * akp + c * akr;
                }
                for (int k = 0; k < 4; k++) {
                    double apk = a[p][k];
                    double ark = a[r][k];
                    a[p][k] = c * apk - s * ark;
                    a[r][k] = s * apk + c * ark;
                }
                for (int k = 0; k < 4; k++) {
                    double ekp = e[k][p];
                    double ekr = e[k][r];
                    e[k][p] = c * ekp - s * ekr;
                    e[k][r] = s * ekp + c * ekr;
                }
            }
        }
    }
    int best = 0;
    for (int i = 1; i < 4; i++) {
        if (a[i][i] > a[best][best]) {
            best = i;
        }
    }
    for (int i = 0; i < 4; i++) {
        v[i] = e[i][best];
    }
    return a[best][best];
}

double geom_superpose(const double *target, const double *tmpl, size_t n, double q[4],
                      double c_target[3], double c_tmpl[3])
{
    double ct[3] = {0.0, 0.0, 0.0};
    double cm[3] = {0.0, 0.0, 0.0};
    for (size_t i = 0; i < n; i++) {
        for (int k = 0; k < 3; k++) {
            ct[k] += target[3 * i + (size_t)k];
            cm[k] += tmpl[3 * i + (size_t)k];
        }
    }
    double dn = (double)n;
    for (int k = 0; k < 3; k++) {
        ct[k] /= dn;
        cm[k] /= dn;
        c_target[k] = ct[k];
        c_tmpl[k] = cm[k];
    }

    /* Correlation matrix of the centred point sets, with e = sum of squares. */
    double s[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    double e = 0.0;
    for (size_t i = 0; i < n; i++) {
        double a[3];
        double b[3];
        for (int k = 0; k < 3; k++) {
            a[k] = tmpl[3 * i + (size_t)k] - cm[k];
            b[k] = target[3 * i + (size_t)k] - ct[k];
        }
        e += dot3(a, a) + dot3(b, b);
        for (int j = 0; j < 3; j++) {
            for (int k = 0; k < 3; k++) {
                s[j][k] += a[j] * b[k];
            }
        }
    }

    /* Horn's symmetric key matrix; its top eigenvector is the best rotation. */
    double h[4][4];
    h[0][0] = s[0][0] + s[1][1] + s[2][2];
    h[0][1] = h[1][0] = s[1][2] - s[2][1];
    h[0][2] = h[2][0] = s[2][0] - s[0][2];
    h[0][3] = h[3][0] = s[0][1] - s[1][0];
    h[1][1] = s[0][0] - s[1][1] - s[2][2];
    h[1][2] = h[2][1] = s[0][1] + s[1][0];
    h[1][3] = h[3][1] = s[0][2] + s[2][0];
    h[2][2] = -s[0][0] + s[1][1] - s[2][2];
    h[2][3] = h[3][2] = s[1][2] + s[2][1];
    h[3][3] = -s[0][0] - s[1][1] + s[2][2];

    double lambda = jacobi_largest(h, q);
    double norm = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    double sign = q[0] < 0.0 ? -1.0 : 1.0;
    for (int k = 0; k < 4; k++) {
        q[k] = sign * q[k] / norm;
    }
    double residual = e - 2.0 * lambda;
    return residual > 0.0 ? sqrt(residual / dn) : 0.0;
}

void geom_quat_to_matrix(const double q[4], double m[9])
{
    double w = q[0];
    double x = q[1];
    double y = q[2];
    double z = q[3];
    m[0] = w * w + x * x - y * y - z * z;
    m[1] = 2.0 * (x * y - w * z);
    m[2] = 2.0 * (x * z + w * y);
    m[3] = 2.0 * (x * y + w * z);
    m[4] = w * w - x * x + y * y - z * z;
    m[5] = 2.0 * (y * z - w * x);
    m[6] = 2.0 * (x * z - w * y);
    m[7] = 2.0 * (y * z + w * x);
    m[8] = w * w - x * x - y * y + z * z;
}

int geom_frame(const double a[3], const double b[3], const double c[3], LocalFrame *f)
{
    double u[3];
    double w[3];
    double n[3];
    sub3(b, a, u);
    sub3(c, a, w);
    double lu = dot3(u, u);
    double lw = dot3(w, w);
    if (lu <= 0.0 || lw <= 0.0) {
        return 0;
    }
    cross3(u, w, n);
    double ln = dot3(n, n);
    /* Reject bases whose sine of the included angle is below about 0.1. */
    if (ln <= 0.01 * lu * lw) {
        return 0;
    }
    double su = sqrt(lu);
    double sn = sqrt(ln);
    double e1[3] = {u[0] / su, u[1] / su, u[2] / su};
    double e3[3] = {n[0] / sn, n[1] / sn, n[2] / sn};
    double e2[3];
    cross3(e3, e1, e2);
    for (int k = 0; k < 3; k++) {
        f->origin[k] = a[k];
        f->axis[0][k] = e1[k];
        f->axis[1][k] = e2[k];
        f->axis[2][k] = e3[k];
    }
    return 1;
}

void geom_to_local(const LocalFrame *f, const double p[3], double local[3])
{
    double d[3];
    sub3(p, f->origin, d);
    local[0] = dot3(f->axis[0], d);
    local[1] = dot3(f->axis[1], d);
    local[2] = dot3(f->axis[2], d);
}

void geom_from_local(const LocalFrame *f, const double local[3], double p[3])
{
    for (int k = 0; k < 3; k++) {
        p[k] = f->origin[k] + local[0] * f->axis[0][k] + local[1] * f->axis[1][k] +
               local[2] * f->axis[2][k];
    }
}

int geom_dihedral_octant(const double a[3], const double b[3], const double c[3],
                         const double d[3])
{
    double b1[3];
    double b2[3];
    double b3[3];
    double n1[3];
    double n2[3];
    double m[3];
    sub3(b, a, b1);
    sub3(c, b, b2);
    sub3(d, c, b3);
    cross3(b1, b2, n1);
    cross3(b2, b3, n2);
    cross3(n1, b2, m);
    double l2 = sqrt(dot3(b2, b2));
    double cosine = dot3(n1, n2) * l2;
    double sine = dot3(m, n2);
    int oct = (sine < 0.0 ? 4 : 0) + (cosine < 0.0 ? 2 : 0) + (fabs(sine) > fabs(cosine) ? 1 : 0);
    return oct;
}
