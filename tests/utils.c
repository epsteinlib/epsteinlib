// SPDX-FileCopyrightText: 2024 Jonathan K. Hartlaub <contact@jkhartlaub.com>
//
// SPDX-License-Identifier: AGPL-3.0-only

#include "utils.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <time.h>

#define EPSILON_REF (double)pow(10, -62)

#ifndef MAX_PATH_LENGTH
#define MAX_PATH_LENGTH 1024
#endif

#ifndef BASE_PATH
#define BASE_PATH "csv"
#endif

/**
 * @brief Loud banner for a known-bad test whose error has dropped far below
 * its baseline tolerance.
 * @param[in] name: test name shown in the banner.
 * @param[in] errMax: largest relative error observed in the test.
 * @param[in] threshold: value below which the improvement counts as landed.
 * @return void
 */
void reportImprovedUnitTest(const char *name, double errMax, double threshold) {
    if (errMax >= threshold) {
        return;
    }
    (void)fprintf(
        stderr,
        "\n"
        "\t#####################################################################\n"
        "\t#####################################################################\n"
        "\t###                                                               ###\n"
        "\t###         ERROR SIGNIFICANTLY IMPROVED  --  FIX LANDED          ###\n"
        "\t###              >>>  TIGHTEN THE TOLERANCE  <<<                  ###\n"
        "\t###                                                               ###\n"
        "\t###   test         : %-44.44s ###\n"
        "\t###   observed max : %-44.6E ###\n"
        "\t###   threshold    : %-44.6E ###\n"
        "\t###                                                               ###\n"
        "\t#####################################################################\n"
        "\t#####################################################################"
        "\n\n",
        name, errMax, threshold);
}

/*!
 * @brief absolute difference between to complex numbers.
 * @param[in] ref: reference value.
 * @param[in] comp: compparison value.
 * @return sqrt(rev - comp)
 */
double errAbs(double complex ref, double complex comp) {
    double complex diff = ref - comp;
    double norm = (creal(diff) * creal(diff)) + (cimag(diff) * cimag(diff));
    return sqrt(norm);
}

/*!
 * @brief relative difference between to complex numbers.
 * @param[in] ref: reference value.
 * @param[in] comp: compparison value.
 * @return errAbs / norm(ref)
 */
double errRel(double complex ref, double complex comp) {
    double absRef = sqrt((creal(ref) * creal(ref)) + (cimag(ref) * cimag(ref)));
    if (absRef < EPSILON_REF) {
        return errAbs(ref, comp);
    }
    return errAbs(ref, comp) / absRef;
}

/**
 * @brief prints double vector to terminal, is used in unitTest.
 * @param[in] name: name of the vector as a string.
 * @param[in] vec: vector.
 * @param[in] dim: size of the vector.
 */
void printVectorUnitTest(const char *name, const double *vec, unsigned int dim) {
    printf("%s[", name);
    for (int i = 0; i < dim; ++i) {
        printf("%.16lf", vec[i]);
        if (i != dim - 1) {
            printf(", ");
        }
    }
    printf("]\n");
}

/**
 * @brief prints unsigned integer vector to terminal, is used in unitTest.
 * @param[in] name: name of the vector as a string.
 * @param[in] vec: vector.
 * @param[in] dim: size of the vector.
 */
void printMultiindexUnitTest(const char *name, const unsigned int *vec,
                             unsigned int dim) {
    printf("%s[", name);
    for (int i = 0; i < dim; ++i) {
        printf("%u", vec[i]);
        if (i != dim - 1) {
            printf(", ");
        }
    }
    printf("]\n");
}

/**
 * @brief prints square matrix to terminal, is used in unitTest.
 * @param[in] name: name of the matrix as a string.
 * @param[in] mat: matrix.
 * @param[in] dim: size of the matrix.
 */
void printMatrixUnitTest(const char *name, const double *mat, unsigned int dim) {
    printf("%s", name);
    double matrixEntry;
    for (int i = 0; i < dim; ++i) {
        printf("\t\t [");
        for (int j = 0; j < dim; ++j) {
            matrixEntry = mat[(i * dim) + j];
            if (pow(matrixEntry, 2) < 100) {
                printf("%.16f", matrixEntry);
            } else {
                printf("%.2e", matrixEntry * pow(10, 9));
            }
            if (j != dim - 1) {
                printf(", ");
            }
        }
        printf("]\n");
    }
}

/**
 * @brief Compute the factorial of a multi-index.
 * @param[in] dim: dimension of alpha.
 * @param[in] alpha: multi-index.
 * @return factorial of alpha.
 */
unsigned int mult_fac(unsigned int dim, const unsigned int *alpha) {
    unsigned int res = 1;
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < alpha[i]; j++) {
            res *= j + 1;
        }
    }
    return res;
}

/**
 * @brief Compute a vector to the power of a multi-index.
 * @param[in] dim: dimension of alpha and vec.
 * @param[in] alpha: multi-index.
 * @param[in] vec: base vector.
 * @return vec ** alpha.
 */
double mult_pow(unsigned int dim, const unsigned int *alpha, const double *vec) {
    double res = 1;
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < alpha[i]; j++) {
            res *= vec[i];
        }
    }
    return res;
}

/** @brief Runs a test function and prints its runtime.
 *
 * @param[in] test_fn: pointer to test function returning number of failures.
 * @return number of failures reported by the test.
 */
int run_timed_test(int (*test_fn)(void)) {
    clock_t t0 = clock();
    int failed = test_fn();
    clock_t t1 = clock();
    double dt = (double)(t1 - t0) / CLOCKS_PER_SEC;
    printf("\t\t\t\t\t\t\t\t\t    [ Time  →  sec: %.6f     ]\n", dt);
    return failed;
}

/**
 * @brief Sorts an array of doubles in ascending order using bubble sort.
 * @param[in,out] arr: The array to be sorted.
 * @param[in] size: The size of the array.
 */
void sort(double *arr, int size) {
    for (int i = 0; i < size - 1; i++) {
        for (int j = 0; j < size - i - 1; j++) {
            if (*(arr + j) > *(arr + j + 1)) {
                double temp = *(arr + j);
                *(arr + j) = *(arr + j + 1);
                *(arr + j + 1) = temp;
            }
        }
    }
}

/**
 * @brief Opens a file.
 * @param path Path to the file.
 * @param mode 'r' to read or 'w' to write.
 * @return FILE* Pointer to the opened file.
 * @note Exits the program if the file cannot be opened.
 */
FILE *open_file(char *path, char *mode) {
    FILE *file = fopen(path, mode);
    if (!file) {
        perror(path);
    }
    return file;
}

/**
 * @brief Compute infinity norm (maximum sum row norm).
 * @param[in] dim: dimension of the vectors.
 * @param[in] m: matrix to compute infinity norm of.
 */
double inf_norm(unsigned int dim, const double *m) {
    double r = 0;
    for (int j = 0; j < dim; j++) {
        r += fabs(m[j]);
    }
    for (int i = 1; i < dim; i++) {
        double w = 0;
        for (int j = 0; j < dim; j++) {
            w += fabs(m[(i * dim) + j]);
        }
        if (w > r) {
            r = w;
        }
    }
    return r;
}
