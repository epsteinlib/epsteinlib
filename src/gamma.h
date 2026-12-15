// SPDX-FileCopyrightText: 2024 Andreas Buchheit <buchheit@num.uni-sb.de>
// SPDX-FileCopyrightText: 2024 Jonathan K. Hartlaub <contact@jkhartlaub.com>
// SPDX-FileCopyrightText: 2024 Ruben Gutendorf
// <ruben.gutendorf@uni-saarland.de>
//
// SPDX-License-Identifier: AGPL-3.0-only

/**
 * @file gamma.h
 * @brief Gamma functions.
 *
 * Calculates the gamma function, the incomplete upper gamma function and the
regularized lower incomplete gamma function for evaluations of Crandall's
formula.
 * @see Walter Gautschi. “A Computational Procedure for
Incomplete Gamma Func-257 tions”. In: ACM Trans. Math. Softw. 5 (1979), pp.
466–481
 */

#ifndef GAMMA_H
#define GAMMA_H
/**
 * @brief calculate the upper incomplete gamma function as in Gautschi, with the
 * method chosen by egf_domain.
 * @param[in] a: exponent of the upper incomplete gamma function.
 * @param[in] x: lower integral boundary of the upper incomplete gamma function.
 * @return function value of the upper incomplete gamma function.
 */
double egf_ugamma(double a, double x);

/**
 * @brief calculate x**(-a) upperGamma(a, x) as in Gautschi, without forming the
 * two factors separately, which overflow for small x and negative a.
 * @param[in] a: exponent of the upper incomplete gamma function.
 * @param[in] x: lower integral boundary of the upper incomplete gamma function.
 * @return function value of x**(-a) upperGamma(a, x).
 */
double egf_ugammaScaled(double a, double x);
/**
 * @brief calculate the twice regularized lower incomplete gamma function
 * gammaStar(a, x) = x**(-a) lowerGamma(a, x) / gamma(a) as in Gautschi.
 * @param[in] a: exponent of the lower incomplete gamma function.
 * @param[in] x: upper integral boundary of the lower incomplete gamma function.
 * @return function value of gammaStar.
 */
double egf_gammaStar(double a, double x);
#endif
