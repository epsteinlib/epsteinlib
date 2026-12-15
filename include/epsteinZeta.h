// SPDX-FileCopyrightText: 2024 Jonathan K. Hartlaub <contact@jkhartlaub.com>
// SPDX-FileCopyrightText: 2024 Andreas Buchheit <buchheit@num.uni-sb.de>
// SPDX-FileCopyrightText: 2024 Ruben Gutendorf
// <ruben.gutendorf@uni-saarland.de>
//
// SPDX-License-Identifier: AGPL-3.0-only

/**
 * @file epsteinZeta.h
 * @brief Calculates the (regularized) Epstein zeta function.
 * Main header file to include when using epsteinZeta library.
 * @author Andreas Buchheit, Jonathan K. Hartlaub and Ruben Gutendorf.
 * @see Crandall, R., Unified algorithms for polylogarithm, L-series, and zeta
 * variants. Algorithmic Reflections: Selected Works. PSIpress (2012).
 * @author Andreas Buchheit, Jonathan K. Hartlaub and Ruben Gutendorf.
 * @date 06/13/2024
 */

#include <complex.h>

#ifndef EPSTEIN_H
#define EPSTEIN_H

/**
 * @brief calculates the Epstein zeta function.
 * @param[in] nu: exponent for the Epstein zeta function.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] a: matrix that transforms the lattice.
 * @param[in] x: shift vector.
 * @param[in] y: wavevector.
 * @return function value of the Epstein zeta function.
 */
double complex epsteinZeta(double nu, unsigned int dim, const double *a,
                           const double *x, const double *y);

/**
 * @brief calculates the regularized Epstein zeta function.
 * @param[in] nu: exponent for the Epstein zeta function.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] a: matrix that transforms the lattice.
 * @param[in] x: shift vector.
 * @param[in] y: wavevector.
 * @return function value of the regularized Epstein zeta function.
 */
double complex epsteinZetaReg(double nu, unsigned int dim, const double *a,
                              const double *x, const double *y);

/**
 * @brief calculates the anisotropic Epstein zeta function.
 * @param[in] nu: exponent for the Epstein zeta function.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] a: matrix that transforms the lattice.
 * @param[in] x: shift vector.
 * @param[in] y: wavevector.
 * @param[in] alpha: multiindex for the anisotropy.
 * @return function value of the anisotropic Epstein zeta function.
 */
double complex epsteinZetaAniso(double nu, unsigned int dim, const double *a,
                                const double *x, const double *y,
                                const unsigned int *alpha);

/**
 * @brief calculates the regularized anisotropic Epstein zeta function.
 * @param[in] nu: exponent for the Epstein zeta function.
 * @param[in] dim: dimension of the input vectors.
 * @param[in] a: matrix that transforms the lattice.
 * @param[in] x: shift vector.
 * @param[in] y: wavevector.
 * @param[in] alpha: multiindex for the anisotropy.
 * @return function value of the regularized anisotropic Epstein zeta function.
 */
double complex epsteinZetaAnisoReg(double nu, unsigned int dim, const double *a,
                                   const double *x, const double *y,
                                   const unsigned int *alpha);

#ifndef EPSTEIN_CRANDALL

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
#endif
#endif
