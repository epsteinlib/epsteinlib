// SPDX-FileCopyrightText: 2025 Jonathan K. Hartlaub <contact@jkhartlaub.com>
//
// SPDX-License-Identifier: AGPL-3.0-only

#include "epsteinZeta.h"
#include "utils.h"
#include "wrappers.h"
#include <complex.h>
#include <errno.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef MAX_PATH_LENGTH
#define MAX_PATH_LENGTH 1024
#endif

#ifndef BASE_PATH
#define BASE_PATH "csv"
#endif

/*!
 * @brief Benchmarks 1D setZetaDer function by comparing to high-precision values
 * from mathematica analytic implementation.
 *
 * @return number of failed tests.
 * */
static int test_epsteinZetaRegDer_1D(void) {
    printf("%s ", __func__);
    char path[MAX_PATH_LENGTH];
    int result = snprintf(path, sizeof(path), "%s/setZetaDer_1D_ref.csv", // NOLINT
                          BASE_PATH);
    if (result < 0 || result >= sizeof(path)) {
        return fprintf(stderr, "Error creating file path\n");
    }
    FILE *data = fopen(path, "r");
    if (data == NULL) {
        return fprintf(stderr, "Error opening file: %s\n", path);
    }

    double nu;
    double errorAbs;
    double errorRel;
    double errorMaxAbsRel;
    double complex num;
    double complex ref;
    int scanResult;
    char line[256];

    int testsPassed = 0;
    int totalTests = 0;
    unsigned int dim = 1;
    double tol = pow(10, -12);

    double errMin = NAN;
    double errMax = NAN;
    double errSum = 0.;

    double *nuRef = malloc(sizeof(double));
    double *a = malloc((unsigned long)dim * (unsigned long)dim * sizeof(double));
    double *x = malloc(dim * sizeof(double));
    double *y = malloc(dim * sizeof(double));
    unsigned int *alpha = malloc(dim * sizeof(unsigned int));
    double *refRead = malloc(2 * sizeof(double));

    printf("\n\t ... ");
    printf("processing %s ", path);
    while (fgets(line, sizeof(line), data) != NULL) {
        // Scan: nu, a, x, y, alpha, {Re[result], Im[result]}
        scanResult = sscanf( // NOLINT
            line, "%lf,%lf,%lf,%lf,%u,%lf,%lf", nuRef, a, x, y, alpha, refRead,
            refRead + 1);

        if (scanResult != 7) {
            printf("\n\t ");
            printf("Error reading line: %s", line);
            printf("\t ");
            printf("Scanned %d values instead of 7", scanResult);
            continue;
        }

        nu = nuRef[0];

        num = setZetaDer(nu, dim, a, x, y, alpha);
        ref = refRead[0] + refRead[1] * I;

        errorAbs = errAbs(ref, num);
        errorRel = errRel(ref, num);

        errorMaxAbsRel = (errorAbs < errorRel) ? errorAbs : errorRel;

        errMin = (errMin < errorMaxAbsRel) ? errMin : errorMaxAbsRel;
        errMax = (errMax > errorMaxAbsRel) ? errMax : errorMaxAbsRel;
        errSum += errorMaxAbsRel;

        if (errorMaxAbsRel < tol) {
            testsPassed++;
        } else {
            printf("\n\n");
            printf("Warning! ");
            printf("setZetaDer: ");
            printf(" %0*.16lf %+.16lf I (this implementation) \n\t\t!= "
                   "%.16lf "
                   "%+.16lf I (reference implementation)\n",
                   4, creal(num), cimag(num), creal(ref), cimag(ref));
            printf("Min(Emax, Erel):      %E !< %E  (tolerance)\n", errorMaxAbsRel,
                   tol);
            printf("\n");
            printf("nu:\t\t %.16lf\n", nu);
            printMatrixUnitTest("a:", a, dim);
            printVectorUnitTest("x:\t\t", x, dim);
            printVectorUnitTest("y:\t\t", y, dim);
            printMultiindexUnitTest("alpha:\t\t", alpha, dim);
            printf("\n");
        }
        totalTests++;
    }

    free(nuRef);
    free(a);
    free(x);
    free(y);
    free(alpha);
    free(refRead);

    if (fclose(data) != 0) {
        return fprintf(stderr, "Error closing file: %d", errno);
    }

    printf("\n\t ... ");
    printf("%d out of %d tests passed with tolerance %E.", testsPassed, totalTests,
           tol);
    printf("\t    ");
    printf("[ Error →  min: %E | max: %E | avg: %E ]", errMin, errMax,
           errSum / totalTests);
    printf("\n");

    reportImprovedUnitTest(__func__, errMax, tol * REP_IMPR_THRES);

    return totalTests - testsPassed;
}

/*!
 * @brief Benchmarks 2D epsteinZetaRegDer function by comparing to high-precision
 * values from mathematica prototype over a range of random parameters.
 *
 * @return number of failed tests.
 * */
static int test_epsteinZetaRegDer_prototype(void) {
    printf("%s ", __func__);
    char path[MAX_PATH_LENGTH];
    int result = snprintf(path, sizeof(path),
                          "%s/epsteinZetaRegDer_prototype_ref.csv", // NOLINT
                          BASE_PATH);
    if (result < 0 || result >= sizeof(path)) {
        return fprintf(stderr, "Error creating file path\n");
    }
    FILE *data = fopen(path, "r");
    if (data == NULL) {
        return fprintf(stderr, "Error opening file: %s\n", path);
    }

    double nu;
    double errorAbs;
    double errorRel;
    double errorMaxAbsRel;
    double complex num;
    double complex ref;
    int scanResult;
    char line[256];

    int testsPassed = 0;
    int totalTests = 0;
    unsigned int dim = 2;
    double tol = 4 * pow(10, -12);

    double errMin = NAN;
    double errMax = NAN;
    double errSum = 0.;

    double *nuRef = malloc(sizeof(double));
    double *a = malloc((unsigned long)dim * (unsigned long)dim * sizeof(double));
    double *x = malloc(dim * sizeof(double));
    double *y = malloc(dim * sizeof(double));
    unsigned int *alpha = malloc(dim * sizeof(unsigned int));
    double *refRead = malloc(2 * sizeof(double));

    printf("\n\t ... ");
    printf("processing %s ", path);
    while (fgets(line, sizeof(line), data) != NULL) {
        // Scan: nu, {a11, a12, a21, a22}, {x1, x2}, {y1, y2}, {alpha1, alpha2},
        // {Re[result], Im[result]}
        scanResult = sscanf( // NOLINT
            line, "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%u,%u,%lf,%lf", nuRef, a,
            a + 1, a + 2, a + 3, x, x + 1, y, y + 1, alpha, alpha + 1, refRead,
            refRead + 1);

        if (scanResult != 13) {
            printf("\n\t ");
            printf("Error reading line: %s", line);
            printf("\t ");
            printf("Scanned %d values instead of 13", scanResult);
            continue;
        }

        nu = nuRef[0];

        num = epsteinZetaRegDer(nu, dim, a, x, y, alpha);
        ref = refRead[0] + refRead[1] * I;

        errorAbs = errAbs(ref, num);
        errorRel = errRel(ref, num);

        errorMaxAbsRel = (errorAbs < errorRel) ? errorAbs : errorRel;

        errMin = (errMin < errorMaxAbsRel) ? errMin : errorMaxAbsRel;
        errMax = (errMax > errorMaxAbsRel) ? errMax : errorMaxAbsRel;
        errSum += errorMaxAbsRel;

        if (errorMaxAbsRel < tol) {
            testsPassed++;
        } else {
            printf("\n\n");
            printf("Warning! ");
            printf("epsteinZetaRegDer: ");
            printf(" %0*.16lf %+.16lf I (this implementation)\n\t\t\t   ≠ "
                   "%.16lf "
                   "%+.16lf I (reference implementation)\n",
                   4, creal(num), cimag(num), creal(ref), cimag(ref));
            printf("Min(Emax, Erel):\t     %E !< %E  (tolerance)\n", errorMaxAbsRel,
                   tol);
            printf("\n");
            printf("nu:\t\t %.16lf\n", nu);
            printMatrixUnitTest("a:", a, dim);
            printVectorUnitTest("x:\t\t", x, dim);
            printVectorUnitTest("y:\t\t", y, dim);
            printMultiindexUnitTest("alpha:\t\t", alpha, dim);
            printf("\n");
        }
        totalTests++;
    }

    free(nuRef);
    free(a);
    free(x);
    free(y);
    free(alpha);
    free(refRead);

    if (fclose(data) != 0) {
        return fprintf(stderr, "Error closing file: %d", errno);
    }

    printf("\n\t ... ");
    printf("%d out of %d tests passed with tolerance %E.", testsPassed, totalTests,
           tol);
    printf("\t    ");
    printf("[ Error →  min: %E | max: %E | avg: %E ]", errMin, errMax,
           errSum / totalTests);
    printf("\n");

    reportImprovedUnitTest(__func__, errMax, tol * REP_IMPR_THRES);

    return totalTests - testsPassed;
}

/*!
 * @brief Benchmarks 2D epsteinZetaRegDer function for nu = dim + 2k by comparing to
 * high-precision values from mathematica prototype over a range of random
 * parameters.
 *
 * @return number of failed tests.
 * */
static int test_epsteinZetaRegDer_d2k_prototype(void) {
    printf("%s ", __func__);
    char path[MAX_PATH_LENGTH];
    int result = snprintf(path, sizeof(path),
                          "%s/epsteinZetaRegDer_d2k_prototype_ref.csv", // NOLINT
                          BASE_PATH);
    if (result < 0 || result >= sizeof(path)) {
        return fprintf(stderr, "Error creating file path\n");
    }
    FILE *data = fopen(path, "r");
    if (data == NULL) {
        return fprintf(stderr, "Error opening file: %s\n", path);
    }

    double nu;
    double errorAbs;
    double errorRel;
    double errorMaxAbsRel;
    double complex num;
    double complex ref;
    int scanResult;
    char line[256];

    int testsPassed = 0;
    int totalTests = 0;
    unsigned int dim = 2;
    double tol = 5 * pow(10, -14);

    double errMin = NAN;
    double errMax = NAN;
    double errSum = 0.;

    double *nuRef = malloc(sizeof(double));
    double *a = malloc((unsigned long)dim * (unsigned long)dim * sizeof(double));
    double *x = malloc(dim * sizeof(double));
    double *y = malloc(dim * sizeof(double));
    unsigned int *alpha = malloc(dim * sizeof(unsigned int));
    double *refRead = malloc(2 * sizeof(double));

    printf("\n\t ... ");
    printf("processing %s ", path);
    while (fgets(line, sizeof(line), data) != NULL) {
        // Scan: nu, {a11, a12, a21, a22}, {x1, x2}, {y1, y2}, {alpha1, alpha2},
        // {Re[result], Im[result]}
        scanResult = sscanf( // NOLINT
            line, "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%u,%u,%lf,%lf", nuRef, a,
            a + 1, a + 2, a + 3, x, x + 1, y, y + 1, alpha, alpha + 1, refRead,
            refRead + 1);

        if (scanResult != 13) {
            printf("\n\t ");
            printf("Error reading line: %s", line);
            printf("\t ");
            printf("Scanned %d values instead of 13", scanResult);
            continue;
        }

        nu = nuRef[0];

        num = epsteinZetaRegDer(nu, dim, a, x, y, alpha);
        ref = refRead[0] + refRead[1] * I;

        errorAbs = errAbs(ref, num);
        errorRel = errRel(ref, num);

        errorMaxAbsRel = (errorAbs < errorRel) ? errorAbs : errorRel;

        errMin = (errMin < errorMaxAbsRel) ? errMin : errorMaxAbsRel;
        errMax = (errMax > errorMaxAbsRel) ? errMax : errorMaxAbsRel;
        errSum += errorMaxAbsRel;

        if (errorMaxAbsRel < tol) {
            testsPassed++;
        } else {
            printf("\n\n");
            printf("Warning! ");
            printf("epsteinZetaRegDer: ");
            printf(" %0*.16lf %+.16lf I (this implementation)\n\t\t\t   ≠ "
                   "%.16lf "
                   "%+.16lf I (reference implementation)\n",
                   4, creal(num), cimag(num), creal(ref), cimag(ref));
            printf("Min(Emax, Erel):\t     %E !< %E  (tolerance)\n", errorMaxAbsRel,
                   tol);
            printf("\n");
            printf("nu:\t\t %.16lf\n", nu);
            printMatrixUnitTest("a:", a, dim);
            printVectorUnitTest("x:\t\t", x, dim);
            printVectorUnitTest("y:\t\t", y, dim);
            printMultiindexUnitTest("alpha:\t\t", alpha, dim);
            printf("\n");
        }
        totalTests++;
    }

    free(nuRef);
    free(a);
    free(x);
    free(y);
    free(alpha);
    free(refRead);

    if (fclose(data) != 0) {
        return fprintf(stderr, "Error closing file: %d", errno);
    }

    printf("\n\t ... ");
    printf("%d out of %d tests passed with tolerance %E.", testsPassed, totalTests,
           tol);
    printf("\t    ");
    printf("[ Error →  min: %E | max: %E | avg: %E ]", errMin, errMax,
           errSum / totalTests);
    printf("\n");

    reportImprovedUnitTest(__func__, errMax, tol * REP_IMPR_THRES);

    return totalTests - testsPassed;
}

/*!
 * @brief Benchmarks 3D epsteinZetaRegDer function by comparing to high-precision
 * values from mathematica prototype over a range of random parameters along the Bain
 * path.
 *
 * @return number of failed tests.
 * */
static int test_epsteinZetaRegDer_bain_prototype(void) {
    printf("%s ", __func__);
    char path[MAX_PATH_LENGTH];
    int result = snprintf(path, sizeof(path),
                          "%s/epsteinZetaRegDer_bain_prototype_ref.csv", // NOLINT
                          BASE_PATH);
    if (result < 0 || result >= sizeof(path)) {
        return fprintf(stderr, "Error creating file path\n");
    }
    FILE *data = fopen(path, "r");
    if (data == NULL) {
        return fprintf(stderr, "Error opening file: %s\n", path);
    }

    double nu;
    double errorAbs;
    double errorRel;
    double errorMaxAbsRel;
    double complex num;
    double complex ref;
    int scanResult;
    char line[2048];

    int testsPassed = 0;
    int totalTests = 0;
    unsigned int dim = 3;
    double tol = 5 * pow(10, -13);

    double errMin = NAN;
    double errMax = NAN;
    double errSum = 0.;

    double *nuRef = malloc(sizeof(double));
    double *a = malloc((unsigned long)dim * (unsigned long)dim * sizeof(double));
    double *x = malloc(dim * sizeof(double));
    double *y = malloc(dim * sizeof(double));
    unsigned int *alpha = malloc(dim * sizeof(unsigned int));
    double *refRead = malloc(2 * sizeof(double));

    printf("\n\t ... ");
    printf("processing %s ", path);
    while (fgets(line, sizeof(line), data) != NULL) {
        // Scan: nu, A (for Bain lattice matrix), {x1, x2, x3},
        // {y1, y2, y3}, {alpha1, alpha2, alpha3}, {Re[result], Im[result]}
        scanResult = sscanf( // NOLINT
            line,
            "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%u,%u,%"
            "u,%lf,%lf",
            nuRef, a, a + 1, a + 2, a + 3, a + 4, a + 5, a + 6, a + 7, a + 8, x,
            x + 1, x + 2, y, y + 1, y + 2, alpha, alpha + 1, alpha + 2, refRead,
            refRead + 1);

        if (scanResult != 21) {
            printf("\n\t ");
            printf("Error reading line: %s", line);
            printf("\t ");
            printf("Scanned %d values instead of 21", scanResult);
            continue;
        }

        nu = nuRef[0];

        num = epsteinZetaRegDer(nu, dim, a, x, y, alpha);
        ref = refRead[0] + refRead[1] * I;

        errorAbs = errAbs(ref, num);
        errorRel = errRel(ref, num);

        errorMaxAbsRel = (errorAbs < errorRel) ? errorAbs : errorRel;

        errMin = (errMin < errorMaxAbsRel) ? errMin : errorMaxAbsRel;
        errMax = (errMax > errorMaxAbsRel) ? errMax : errorMaxAbsRel;
        errSum += errorMaxAbsRel;

        if (errorMaxAbsRel < tol) {
            testsPassed++;
        } else {
            printf("\n\n");
            printf("Warning! ");
            printf("epsteinZetaRegDer: ");
            printf(" %0*.16lf %+.16lf I (this implementation)\n\t\t\t   ≠ "
                   "%.16lf "
                   "%+.16lf I (reference implementation)\n",
                   4, creal(num), cimag(num), creal(ref), cimag(ref));
            printf("Min(Emax, Erel):\t     %E !< %E  (tolerance)\n", errorMaxAbsRel,
                   tol);
            printf("\n");
            printf("nu:\t\t %.16lf\n", nu);
            printMatrixUnitTest("a:", a, dim);
            printVectorUnitTest("x:\t\t", x, dim);
            printVectorUnitTest("y:\t\t", y, dim);
            printMultiindexUnitTest("alpha:\t\t", alpha, dim);
            printf("\n");
        }
        totalTests++;
    }

    free(nuRef);
    free(a);
    free(x);
    free(y);
    free(alpha);
    free(refRead);

    if (fclose(data) != 0) {
        return fprintf(stderr, "Error closing file: %d", errno);
    }

    printf("\n\t ... ");
    printf("%d out of %d tests passed with tolerance %E.", testsPassed, totalTests,
           tol);
    printf("\t    ");
    printf("[ Error →  min: %E | max: %E | avg: %E ]", errMin, errMax,
           errSum / totalTests);
    printf("\n");

    reportImprovedUnitTest(__func__, errMax, tol * REP_IMPR_THRES);

    return totalTests - testsPassed;
}

/*!
 * @brief Benchmarks 2D Epstein zeta reg derivatives by computing its taylor series.
 *
 * @return number of failed tests.
 */
static int test_epsteinZetaRegDer_taylor(void) { // NOLINT
    printf("%s ", __func__);
    double errorAbs;
    double errorRel;
    double errorMaxAbsRel;
    double complex valRef;
    double complex valTaylor;

    double tol = pow(10, -15);
    unsigned int dim = 2;
    unsigned int order = 12;

    double errMin = NAN;
    double errMax = NAN;
    double errSum = 0.;

    double nu = 0.5;
    double m[] = {1., 0.3, 0.3, 1.}; // Non-diagonal matrix with det not 1
    double yDiff[] = {0.01, 0.005};
    unsigned int alpha0[] = {0, 0};
    double *x = malloc(dim * sizeof(double));
    double *y0 = malloc(dim * sizeof(double));
    double *yPlus = malloc(dim * sizeof(double));

    int testsPassed = 0;
    int totalTests = 0;

    bool done;
    unsigned int *alpha = malloc(dim * sizeof(unsigned int));

    printf("\n\t ... ");
    printf("generating test values");
    for (int i = 0; i < 10; i++) {

        nu = -12.5 + 3.333 * (i + 1);

        x[0] = 0.003 * i;
        x[1] = -0.002 * i;

        y0[0] = 0.001 * i;
        y0[1] = 0.0002 * i;

        for (int i = 0; i < dim; i++) {
            yPlus[i] = y0[i] + yDiff[i];
        }

        valRef = epsteinZetaRegDer(nu, dim, m, x, yPlus, alpha0);

        // build taylor series around z
        valTaylor = 0;

        // Initialize multi-index
        for (int i = 0; i < dim; i++) {
            alpha[i] = 0;
        }

        // Iterate over every multi-index alpha so that every alpha[] < order
        while (true) {

            valTaylor += mult_pow(dim, alpha, yDiff) / (double)mult_fac(dim, alpha) *
                         epsteinZetaRegDer(nu, dim, m, x, y0, alpha);

            done = true;
            for (unsigned int idx = 0; idx < dim; idx++) {
                if (alpha[idx] + 1 <= order) {
                    alpha[idx]++;
                    done = false;
                    break;
                }
                alpha[idx] = 0;
            }
            if (done) {
                break;
            }
        }

        errorAbs = errAbs(valRef, valTaylor);
        errorRel = errRel(valRef, valTaylor);
        errorMaxAbsRel = (errorAbs < errorRel) ? errorAbs : errorRel;

        errMin = (errMin < errorMaxAbsRel) ? errMin : errorMaxAbsRel;
        errMax = (errMax > errorMaxAbsRel) ? errMax : errorMaxAbsRel;
        errSum += errorMaxAbsRel;

        if (errorMaxAbsRel < tol) {
            testsPassed++;
        } else {
            printf("\n");
            printf("Warning! ");
            printf("epsteinZetaRegDer: ");
            printf(" %0*.16lf %+.16lf I (as a taylor series) \n\t\t!= "
                   "%.16lf "
                   "%+.16lf I (reference implementation)\n",
                   4, creal(valTaylor), cimag(valTaylor), creal(valRef),
                   cimag(valRef));
            printf("Min(Emax, Erel):      %E !< %E  (tolerance)\n", errorMaxAbsRel,
                   tol);
            printf("\n");
            printf("nu:\t\t %.16lf\n", nu);
            printVectorUnitTest("x:\t\t", x, dim);
            printVectorUnitTest("y0:\t\t", y0, dim);
            printVectorUnitTest("yPlus:\t\t", yPlus, dim);
            printVectorUnitTest("yDiff:\t\t", yDiff, dim);
        }
        totalTests++;
    }

    free(x);
    free(y0);
    free(yPlus);
    free(alpha);

    printf("\n\t ... ");
    printf("%d out of %d tests passed with tolerance %E.", testsPassed, totalTests,
           tol);
    printf("\t    ");
    printf("[ Error →  min: %E | max: %E | avg: %E ]", errMin, errMax,
           errSum / totalTests);
    printf("\n");

    reportImprovedUnitTest(__func__, errMax, tol * REP_IMPR_THRES);

    return totalTests - testsPassed;
}

/*!
 * @brief Main function to run all set zeta derivatives function tests.
 *
 * @return number of failed tests.
 */

int main(void) {
    int failed = 0;

    failed += run_timed_test(test_epsteinZetaRegDer_1D);
    failed += run_timed_test(test_epsteinZetaRegDer_d2k_prototype);
    failed += run_timed_test(test_epsteinZetaRegDer_prototype);
    failed += run_timed_test(test_epsteinZetaRegDer_bain_prototype);
    failed += run_timed_test(test_epsteinZetaRegDer_taylor);

    return failed;
}
