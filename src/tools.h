// SPDX-FileCopyrightText: 2024 Andreas Buchheit <buchheit@num.uni-sb.de>
// SPDX-FileCopyrightText: 2024-2026 Jonathan K. Hartlaub <contact@jkhartlaub.com>
// SPDX-FileCopyrightText: 2024 Ruben Gutendorf
// <ruben.gutendorf@uni-saarland.de>
//
// SPDX-License-Identifier: AGPL-3.0-only

/**
 * @file tools.h
 * @brief  Minimal linear algebra for matrix vector and multi-index operations.
 */

#ifndef EPSTEIN_TOOLS
#define EPSTEIN_TOOLS
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>

/*!
 * @brief Epsilon to catch exact cancellation to zero in inner sum of the singular
 * sum in real space for the set Zeta derivatives.
 */
#define EPS_CANCELLATION 4e-16

/*!
 * @brief Epsilon to catch exact cancellation to zero in sums accumulated in
 * double-double arithmetic, where the residual at a structural zero is of order
 * eps^2 relative to the largest summand instead of eps.
 */
#define EPS_CANCELLATION_DD 8e-31

/**
 * @brief Checks whether t is an integer up to the rounding of its evaluation.
 *
 * @param[in] t: value to check.
 * @param[in] scale: magnitude of the terms t was evaluated from.
 * @return true if t is within 8 ulp of scale of the nearest integer.
 */
static inline bool is_near_int(double t, double scale) {
    return fabs(t - nearbyint(t)) <= 8. * DBL_EPSILON * scale;
}

/**
 * @brief Greatest common divisor of two nonnegative integers.
 *
 * @param[in] a: first integer.
 * @param[in] b: second integer.
 * @return gcd(a, b), gcd(0, 0) = 0.
 */
static inline long long gcd_ll(long long a, long long b) {
    while (b != 0) {
        long long t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/**
 * @brief Compute the integer power of a double by squaring.
 * Uses switch for small exponents to avoid loop overhead.
 * @param[in] base: the base value.
 * @param[in] exp: non-negative integer exponent.
 * @return base ** exp.
 */
static inline double real_int_pow(double base, unsigned int exp) {
    double b2;
    switch (exp) {
    case 0:
        return 1.0;
    case 1:
        return base;
    case 2:
        return base * base;
    case 3:
        return base * base * base;
    case 4:
        b2 = base * base;
        return b2 * b2;
    case 5:
        b2 = base * base;
        return b2 * b2 * base;
    case 6:
        b2 = base * base;
        return b2 * b2 * b2;
    case 7:
        b2 = base * base;
        return b2 * b2 * b2 * base;
    case 8:
        b2 = base * base;
        b2 = b2 * b2;
        return b2 * b2;
    default:
        break;
    }
    double res = 1.0;
    while (1) {
        if (exp & 1) {
            res *= base;
        }
        exp >>= 1;
        if (!exp) {
            break;
        }
        base *= base;
    }
    return res;
}

/**
 * @brief Compute integer powers of the inverse imaginary unit, I^(-exp).
 * Uses I^4 = 1, so only exp % 4 matters.
 * @param[in] exp: non-negative integer exponent.
 * @return I ** (-exp).
 */
static inline double complex inverse_imaginary_int_pow(unsigned int exp) {
    static const double complex powers[4] = {1.0, -I, -1.0, I};
    return powers[exp & 3];
}

/**
 * @brief Compute integer powers of -1.
 * Uses the fact that (-1)^exp alternates between 1 and -1.
 * @param[in] exp: non-negative integer exponent.
 * @return (-1) ** exp.
 */
static inline double negative_one_pow(unsigned int exp) {
    if (exp & 1) {
        return -1.;
    }
    return 1.;
}

/**
 * @brief Compute absolute value of multi-index, that is the sum of its components.
 * @param[in] dim: dimension of alpha end vec.
 * @param[in] alpha: multi-index.
 * @return absolute values of alpha.
 * @return absolute values of alpha.
 */
unsigned int mult_abs(unsigned int dim, const unsigned int *alpha);

/**
 * @brief Compute the binomial coefficient bionm(n,k).
 * @param[in] n: non-negative integer greater or equal k.
 * @param[in] k: non-negative integer smaller or equal n.
 * @return binom(n)(k).
 */
unsigned long long binom(unsigned long long n, unsigned long long k);

/**
 * @brief Kahan compensated summation step for complex sums.
 * @param[in,out] sum: running compensated sum.
 * @param[in,out] epsilon: running compensation term.
 * @param[in] x: summand to add.
 */
static inline void kahan_add_c(double complex *restrict sum,
                               double complex *restrict epsilon, double complex x) {
    double complex y = x - *epsilon;
    double complex t = *sum + y;
    *epsilon = (t - *sum) - y;
    *sum = t;
}

/**
 * @brief Kahan compensated summation step for real sums.
 * @param[in,out] sum: running compensated sum.
 * @param[in,out] epsilon: running compensation term.
 * @param[in] x: summand to add.
 */
static inline void kahan_add_r(double *restrict sum, double *restrict epsilon,
                               double x) {
    double y = x - *epsilon;
    double t = *sum + y;
    *epsilon = (t - *sum) - y;
    *sum = t;
}

/**
 * @brief Error-free sum of two doubles (Knuth two-sum).
 * @param[in] a: first summand.
 * @param[in] b: second summand.
 * @param[out] err: rounding error, a + b = fl(a + b) + *err exactly.
 * @return fl(a + b).
 */
static inline double two_sum(double a, double b, double *err) {
    double s = a + b;
    double bb = s - a;
    *err = (a - (s - bb)) + (b - bb);
    return s;
}

/**
 * @brief Error-free product of two doubles (fma two-product).
 * @param[in] a: first factor.
 * @param[in] b: second factor.
 * @param[out] err: rounding error, a * b = fl(a * b) + *err exactly.
 * @return fl(a * b).
 */
static inline double two_prod(double a, double b, double *err) {
    double p = a * b;
    *err = fma(a, b, -p);
    return p;
}

/**
 * @brief euclidean dot product.
 * @param[in] dim: dimension of the input vectors
 * @param[in] v1: first vector.
 * @param[in] v2: second vector.
 * @return dot product of v1 and v2.
 */
static inline double dot(unsigned int dim, const double *v1, const double *v2) {
    double r = 0;
    for (int i = 0; i < dim; i++) {
        r += v1[i] * v2[i];
    }
    return r;
}

/**
 * @brief Checks whether v + w or v - w lies in the ball of squared radius radiusSq.
 * @param[in] dim: dimension of the vectors.
 * @param[in] v: vector.
 * @param[in] w: shift vector.
 * @param[in] radiusSq: squared radius of the ball.
 * @return true if min(|v + w|^2, |v - w|^2) <= radiusSq.
 */
static inline bool pair_in_ball(unsigned int dim, const double *v, const double *w,
                                double radiusSq) {
    double plusSq = 0.;
    double minusSq = 0.;
    for (unsigned int i = 0; i < dim; i++) {
        double plus = v[i] + w[i];
        double minus = v[i] - w[i];
        plusSq += plus * plus;
        minusSq += minus * minus;
    }
    return plusSq <= radiusSq || minusSq <= radiusSq;
}

/**
 * @brief matrix - (integer) vector multiplication.
 * @param[in] dim: dimension of the square matrix and the integer vector.
 * @param[in] m: square matrix.
 * @param[in] v: integer vector.
 * @param[out] res: solution vector of the vector matrix multiplication.
 * @param[in] diag: true, if the matrix is diagonal.
 */
static inline void matrix_intVector(unsigned int dim, const double *m, const int *v,
                                    double *res, bool diag) {
    if (diag) {
        for (int i = 0; i < dim; i++) {
            res[i] = m[(i * dim) + i] * v[i];
        }
    } else {
        for (int i = 0; i < dim; i++) {
            res[i] = 0;
            for (int j = 0; j < dim; j++) {
                res[i] += m[(i * dim) + j] * v[j];
            }
        }
    }
}

/**
 * @brief Square matrix transpose.
 * @param[in] dim: dimension of the square matrix.
 * @param[in,out] m: square matrix.
 */
void transpose(unsigned int dim, double *m);

/**
 * @brief Check if two vectors are equal.
 * @param[in] dim: dimension of the vectors.
 * @param[in] v1: first vector.
 * @param[in] v2: second vector.
 * @return true if the vectors are equal, false if the vectors are not equal.
 */
bool equals(unsigned int dim, const double *v1, const double *v2);

/**
 * @brief Invert matrix.
 * @pre dim > 0
 * @param[in] dim: dimension of the vectors.
 * @param[in, out] m: matrix to invert. overwritten bei LU-decomposition.
 * @param[out] p: permutation vector.
 * @param[out] r: where inverse matrix is stored.
 */
void invert(unsigned int dim, double *m, int *p, double *r);

/**
 * @brief Compute infinity norm (maximum sum row norm).
 * @param[in] dim: dimension of the vectors.
 * @param[in] m: matrix to compute infinity norm of.
 */
double inf_norm(unsigned int dim, const double *m);

/**
 * @brief calculate projection of vector to elementary lattice cell.
 * The projection is evaluated with error-free products and sums, so it keeps
 * full relative accuracy when v lies close to a lattice point.
 * @param[in] dim: dimension of the input vectors
 * @param[in] m: matrix that transforms the lattice in the function.
 * @param[in] m_invt: inverse transpose of m.
 * @param[in] v: vector for which the projection to the elementary lattice cell
 * is needed.
 * @return projection of v to the elementary lattice cell.
 */
double *vectorProj(unsigned int dim, const double *m, const double *m_invt,
                   const double *v);

/**
 * @brief calculate projection of vector to the reciprocal elementary lattice cell.
 * Unlike vectorProj(dim, m_invt, m, v), the fractional coordinates m^T v - n are
 * evaluated with error-free products and sums before multiplying with the
 * rounded m_invt, so the projection keeps relative accuracy of about
 * u * cond(m) when v lies close to a reciprocal lattice point.
 * @param[in] dim: dimension of the input vectors
 * @param[in] m: matrix that transforms the lattice in the function.
 * @param[in] m_invt: inverse transpose of m, generating the reciprocal lattice.
 * @param[in] v: vector for which the projection to the reciprocal elementary
 * lattice cell is needed.
 * @return projection of v to the reciprocal elementary lattice cell.
 */
double *vectorProjReci(unsigned int dim, const double *m, const double *m_invt,
                       const double *v);
#endif
