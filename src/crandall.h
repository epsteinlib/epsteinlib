// SPDX-FileCopyrightText: 2024 Andreas Buchheit <buchheit@num.uni-sb.de>
// SPDX-FileCopyrightText: 2024 Jonathan K. Hartlaub <contact@jkhartlaub.com>
// SPDX-FileCopyrightText: 2024 Ruben Gutendorf
// <ruben.gutendorf@uni-saarland.de>
//
// SPDX-License-Identifier: AGPL-3.0-only

/**
 * @file crandall.h
 * @brief Calculates the summand function G and related functions
 * in Crandall's formula.
 */

#include <complex.h>

#ifndef EPSTEIN_CRANDALL
#define EPSTEIN_CRANDALL

/**
 * @brief Calculates bounds on when to use asymptotic expansion of the
 * upper incomplete gamma function, depending on the value of nu.
 * @param[in] nu: exponent of the regularized Epstein zeta function.
 * @return minimum value of z, when to use the fast asymptotic expansion in the
 * calculation of the incomplete upper gamma function upperGamma(nu, z).
 */
double assignzArgBound(double nu);

/**
 * @brief Inflates a truncation radius so that it also absorbs the harmonic
 * polynomial of degree m multiplying the Gaussian decay of a summand.
 * @param[in] r0: radius calibrated for the isotropic summand.
 * @param[in] dim: dimension of the lattice.
 * @param[in] m: degree of the harmonic polynomial.
 * @return inflated radius, never smaller than r0.
 */
double inflate_radius(double r0, unsigned int dim, double m);

/**
 * @brief Bound on pi z^2 above which crandall_g uses its asymptotic expansion,
 * for a summand of the harmonic method, inflated for the harmonic polynomial
 * of degree |alpha| - 2k above ALPHA_ABS_HIGH_ORDER.
 * @param[in] nu: order of the Crandall function in the summand.
 * @param[in] dim: dimension of the lattice.
 * @param[in] alphaAbs: total |alpha| of the multi-index.
 * @param[in] k: specifies the degree |alpha| - 2k of the harmonic polynomial.
 * @return minimum value of pi z^2 for the asymptotic expansion in crandall_g.
 */
double assignzArgBoundHarmonic(double nu, unsigned int dim, unsigned int alphaAbs,
                               unsigned int k);

/**
 * @brief Calculates the upper Crandall function.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] nu: exponent of the regularized Epstein zeta function.
 * @param[in] z: input vector of the function.
 * @param[in] prefactor: prefactor of the vector, e. g. lambda or 1/lambda in
 *      Crandall's formula
 * @param[in] zArgBound: minimum value of pi * z**2, when to use the fast asymptotic
 * expansion in the calculation of the Crandall function.
 * @return upperGamma(nu / 2,pi prefactor * z**2) / (pi * prefactor z**2)^(nu / 2) if
 * |z| > 0 and - 2 / nu otherwise.
 */
double complex crandall_g(unsigned int dim, double nu, const double *z,
                          double prefactor, double zArgBound);

/**
 * @brief Calculates the regularization of the zero summand in the second
 * sum in Crandall's formula in the special case of
 * nu = dim + 2k for some natural number k.
 * @param[in] s: dimension minus exponent of the regularized Epstein zeta function.
 * @param[in] arg: input of the function
 * @param[in] k: k = - s / 2 = (nu - d) / 2 as an integer
 * @param[in] lambda: scaling parameter of crandalls formula
 * @return arg ** (- s / 2) * (gamma(s / 2, arg) + ((-1)^k / k! ) * (log(arg) -
 * log(lambda ** 2))
 */
double complex crandall_gReg_nuequalsdim(double s, double arg, double k,
                                         double lambda);

/**
 * @brief Calculates the regularization of the zero summand in the second
 * sum in Crandall's formula.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] s: dimension minus exponent of the regularized Epstein zeta function,
 * that is d - nu.
 * @param[in] z: input vector of the function.
 * @param[in] prefactor: prefactor of the vector, e. g. lambda.
 * @return - gamma(s/2) * gammaStar(s/2, pi * prefactor * z**2),
 * where gammaStar is the twice regularized lower incomplete gamma function if s is
 * not equal to - 2k and (pi * prefactor * y ** 2) ** (- s / 2)
 * (gamma(s / 2, pi * prefactor * z ** 2) + ((-1)^k / k! ) * (log(pi * y ** 2) -
 * log(prefactor ** 2))) if s is  equal to - 2k for non negative natural number k.
 */
double complex crandall_gReg(unsigned int dim, double s, const double *z,
                             double prefactor);

/**
 * @brief Calculates the regularization of the zero summand in the second
 * sum in Crandall's formula for the harmonic method.
 * @param[in] k: specifies degree |alpha| - 2k.
 * @param[in] n: |alpha|.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] s: dimension minus exponent of the regularized Epstein zeta function,
 * that is d - nu.
 * @param[in] z: input vector of the function.
 * @param[in] prefactor: prefactor of the vector, e. g. lambda.
 * @return - gamma(s/2) * gammaStar(s/2, pi * prefactor * z**2),
 * where gammaStar is the twice regularized lower incomplete gamma function if s is
 * and the special definition if s is  equal to - 2k for non negative natural number
 * k <= l.
 */
double crandall_gReg_harmonic(int k, int n, unsigned int dim, double s,
                              const double *z, double prefactor);

/**
 * @brief Calculates the lower Crandall function.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] nu: exponent of the regularized Epstein zeta function.
 * @param[in] z: input vector of the function.
 * @param[in] prefactor: prefactor of the vector, e. g. lambda or 1/lambda in
 *      Crandall's formula
 * @return lowerGamma(nu / 2,pi prefactor * z**2) / (pi * prefactor z**2)^(nu / 2) if
 * |z| > 0 and 2 / nu otherwise.
 */
double complex crandall_g_lower(unsigned int dim, double nu, const double *z,
                                double prefactor);

/** @brief Calculates the derivatives of Y_k(z) / n! = (pi * z**2)**k / n! where n <=
 * k.
 * @param[in] k: integer power.
 * @param[in] dim: dimension of z.
 * @param[in] z: vector of the polynomial.
 * @param[in] alpha: multi-index for the derivative.
 * @param[in] alphaAbs: |alpha|.
 * @param[in] n: factorial divisor smaller than k.
 * @return partial derivative of Y_k(z) / n!.
 */
double polynomial_y_der(unsigned int k, unsigned int dim, const double *z,
                        const unsigned int *alpha, unsigned int alphaAbs,
                        unsigned int n);

/**
 * @brief Calculates the regularization of the zero summand in the second
 * sum in Crandall's formula in the special case of
 * nu = dim + 2k for some natural number k.
 * @param[in] s: dimension minus exponent of the regularized Epstein zeta function.
 * @param[in] arg: input of the function.
 * @param[in] k: k = - s / 2 = (nu - d) / 2 as an integer.
 * @param[in] lambda: scaling parameter of crandalls formula.
 * @return arg ** (- s / 2) * (gamma(s / 2, arg) + ((-1)^k / k! ) * (log(arg) -
 * log(lambda ** 2)).
 */
double complex crandall_gReg_nuequalsdimplus2k(double s, double arg, double k,
                                               double lambda);

#endif
