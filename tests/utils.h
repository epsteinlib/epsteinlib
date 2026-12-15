// SPDX-FileCopyrightText: 2024 Jonathan K. Hartlaub <contact@jkhartlaub.com>
// SPDX-FileCopyrightText: 2024 Ruben Gutendorf
// <ruben.gutendorf@uni-saarland.de>
//
// SPDX-License-Identifier: AGPL-3.0-only

#include <complex.h>
#include <stdio.h>

#ifndef UTILS_H
#define UTILS_H

/*!
 * @brief Maximum number of failures reported per test, to keep logs readable.
 */
enum { MAX_REPORTS = 10 };

/*!
 * @brief threshold so loud banner notifies of improved error if reported error is
 * smaller than REP_IMPR_THRES * tol
 */
#define REP_IMPR_THRES 1E-1

/**
 * @brief Compute integer powers of the imaginary unit I.
 * Uses the fact that I^4 = 1, so only exp % 4 matters.
 * @param[in] exp: non-negative integer exponent.
 * @return I ** exp.
 */
static inline double complex imaginary_int_pow(unsigned int exp) {
    static const double complex powers[4] = {1.0, I, -1.0, -I};
    return powers[exp & 3];
}

/**
 * @brief Loud banner for a known-bad test whose error has dropped far below
 * its baseline tolerance.
 * @param[in] name: test name shown in the banner.
 * @param[in] errMax: largest relative error observed in the test.
 * @param[in] threshold: value below which the improvement counts as landed.
 * @return void
 */
void reportImprovedUnitTest(const char *name, double errMax, double threshold);

/*!
 * @brief absolute difference between to complex numbers.
 * @param[in] ref: reference value.
 * @param[in] comp: compparison value.
 * @return sqrt(rev - comp)
 */
double errAbs(double complex ref, double complex comp);

/*!
 * @brief relative difference between to complex numbers.
 * @param[in] ref: reference value.
 * @param[in] comp: compparison value.
 * @return errAbs / norm(ref)
 */
double errRel(double complex ref, double complex comp);

/**
 * @brief prints double vector to terminal, is used in unitTest.
 * @param[in] name: name of the vector as a string.
 * @param[in] vec: vector.
 * @param[in] dim: size of the vector.
 */
void printVectorUnitTest(const char *name, const double *vec, unsigned int dim);

/**
 * @brief prints unsigned integer vector to terminal, is used in unitTest.
 * @param[in] name: name of the vector as a string.
 * @param[in] vec: vector.
 * @param[in] dim: size of the vector.
 */
void printMultiindexUnitTest(const char *name, const unsigned int *vec,
                             unsigned int dim);

/**
 * @brief prints square matrix to terminal, is used in unitTest.
 * @param[in] name: name of the matrix as a string.
 * @param[in] mat: matrix.
 * @param[in] dim: size of the matrix.
 */
void printMatrixUnitTest(const char *name, const double *mat, unsigned int dim);

/**
 * @brief Compute the factorial of a multi-index.
 * @param[in] dim: dimension of alpha.
 * @param[in] alpha: multi-index.
 * @return factorial of alpha.
 */
unsigned int mult_fac(unsigned int dim, const unsigned int *alpha);

/**
 * @brief Compute a vector to the power of a multi-index.
 * @param[in] dim: dimension of alpha and vec.
 * @param[in] alpha: multi-index.
 * @param[in] vec: base vector.
 * @return vec ** alpha.
 */
double mult_pow(unsigned int dim, const unsigned int *alpha, const double *vec);

/** @brief Runs a test function and prints its runtime.
 *
 * @param[in] test_fn: pointer to test function returning number of failures.
 * @return number of failures reported by the test.
 */
int run_timed_test(int (*test_fn)(void));

/**
 * @brief Sorts an array of doubles in ascending order using bubble sort.
 * @param[in,out] arr: The array to be sorted.
 * @param[in] size: The size of the array.
 */
void sort(double *arr, int size);

/**
 * @brief Opens a file.
 * @param path Path to the file.
 * @param mode 'r' to read or 'w' to write.
 * @return FILE* Pointer to the opened file.
 * @note Exits the program if the file cannot be opened.
 */
FILE *open_file(char *path, char *mode);
/**
 * @brief Compute infinity norm (maximum sum row norm).
 * @param[in] dim: dimension of the vectors.
 * @param[in] m: matrix to compute infinity norm of.
 */
double inf_norm(unsigned int dim, const double *m);

#endif
