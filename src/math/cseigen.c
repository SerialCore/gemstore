/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * Complex-symmetric eigenproblem for complex scaling, plus the real-overlap
 * reduction. A = A^T is diagonalized by LAPACK ZGEEV (general complex QR).
 * This is not the Hermitian solver in ceigen.c, and it is not ZHEEV.
 * Eigenvectors are stored one per row, as in eigen_standard.
 * They are sorted by increasing real part, then increasing imaginary part.
 */

#include <gemstore/math/cseigen.h>

#include <lapack.h>

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

static double complex **csym_alloc(int row, int col)
{
    double complex **a = (double complex **)malloc((size_t)row * sizeof(double complex *));
    int i;

    for (i = 0; i < row; i++) {
        a[i] = (double complex *)calloc((size_t)col, sizeof(double complex));
    }
    return a;
}

static void csym_free(double complex **a, int n)
{
    int i;

    for (i = 0; i < n; i++) {
        free(a[i]);
    }
    free(a);
}

static double **csym_alloc_real(int n)
{
    double **a = (double **)malloc((size_t)n * sizeof(double *));
    int i;

    for (i = 0; i < n; i++) {
        a[i] = (double *)calloc((size_t)n, sizeof(double));
    }
    return a;
}

static void csym_free_real(double **a, int n)
{
    int i;

    for (i = 0; i < n; i++) {
        free(a[i]);
    }
    free(a);
}

static void csym_symmetrize(double complex **a, int n)
{
    int i, j;

    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            double complex s = 0.5 * (a[i][j] + a[j][i]);
            a[i][j] = s;
            a[j][i] = s;
        }
    }
}

/* Lower Cholesky B = L L^T. L is zero above the diagonal. Same recurrence
 * as eigen_general, which stores that factor in G. */
static void csym_cholesky(double **b, double **L, int n)
{
    int i, j, k;

    for (j = 0; j < n; j++) {
        double s = 0.0;
        double ds;

        for (k = 0; k <= j - 1; k++) {
            s += L[j][k] * L[j][k];
        }
        ds = b[j][j] - s;
        if (ds <= 0.0) {
            printf("error_cholesky\n");
            exit(1);
        }
        L[j][j] = sqrt(ds);
        for (i = j + 1; i < n; i++) {
            s = 0.0;
            for (k = 0; k <= j - 1; k++) {
                s += L[i][k] * L[j][k];
            }
            L[i][j] = (b[i][j] - s) / L[j][j];
        }
    }
}

/* IG = L^{-1}. This is the triangular solve used by eigen_general. */
static void csym_invert_lower(double **L, double **IG, int n)
{
    int ii, i, j;

    for (ii = 0; ii < n; ii++) {
        for (i = 0; i < n; i++) {
            IG[i][ii] = 0.0;
        }
        IG[ii][ii] = 1.0;
        for (i = 0; i < n; i++) {
            for (j = i + 1; j < n; j++) {
                IG[j][ii] -= L[j][i] / L[i][i] * IG[i][ii];
            }
        }
        for (i = ii; i < n; i++) {
            IG[i][ii] /= L[i][i];
        }
    }
}

static int csym_earlier(double complex a, double complex b)
{
    double ra = creal(a);
    double rb = creal(b);

    if (ra < rb) return 1;
    if (ra > rb) return 0;
    return cimag(a) < cimag(b);
}

/* v may be NULL. Rows of v follow d when they are present. */
static void csym_sort(double complex *d, double complex **v, int n)
{
    int i, j;

    for (i = 0; i < n; i++) {
        int best = i;

        for (j = i + 1; j < n; j++) {
            if (csym_earlier(d[j], d[best])) best = j;
        }
        if (best != i) {
            double complex ed = d[i];

            d[i] = d[best];
            d[best] = ed;
            if (v != NULL) {
                double complex *row = v[i];
                v[i] = v[best];
                v[best] = row;
            }
        }
    }
}

/* Pack the upper triangle of a row-major matrix into LAPACK column-major
 * order, replacing each pair by (A_ij + A_ji) / 2. */
static void csym_pack(const double complex **a, lapack_complex_double *A, int n)
{
    int i, j;

    for (j = 0; j < n; j++) {
        for (i = 0; i <= j; i++) {
            double complex s = 0.5 * (a[i][j] + a[j][i]);

            A[i + (size_t)j * n] = s;
            A[j + (size_t)i * n] = s;
        }
    }
}

void eigen_standard_csym(double complex **a, int n, double complex *d,
    double complex **vt, int lt)
{
    lapack_int N, ldvl, lwork, info;
    lapack_complex_double *A, *W, *VR, *work, wkopt, vlone;
    double *rwork;
    double complex **V;
    char jobvl, jobvr;
    int i, k;

    if (n < 1 || d == NULL || a == NULL) {
        fprintf(stderr, "Error: complex-symmetric eigen needs n >= 1.\n");
        exit(1);
    }
    if (vt == NULL || lt <= 0) {
        lt = 0;
        vt = NULL;
    }
    if (lt > n) lt = n;

    if (n == 1) {
        d[0] = a[0][0];
        if (lt > 0) vt[0][0] = 1.0;
        return;
    }

    N = (lapack_int)n;
    ldvl = 1;
    jobvl = 'N';
    jobvr = (lt > 0) ? 'V' : 'N';
    A = (lapack_complex_double *)malloc((size_t)n * (size_t)n * sizeof(*A));
    W = (lapack_complex_double *)malloc((size_t)n * sizeof(*W));
    VR = NULL;
    if (lt > 0) {
        VR = (lapack_complex_double *)malloc((size_t)n * (size_t)n * sizeof(*VR));
    }
    rwork = (double *)malloc(2 * (size_t)n * sizeof(*rwork));
    if (A == NULL || W == NULL || rwork == NULL || (lt > 0 && VR == NULL)) {
        fprintf(stderr, "Error: complex-symmetric eigen cannot allocate workspace.\n");
        exit(1);
    }

    csym_pack((const double complex **)a, A, n);
    lwork = -1;
    vlone = 0.0;
    LAPACK_zgeev(&jobvl, &jobvr, &N, A, &N, W, &vlone, &ldvl,
        (lt > 0) ? VR : &vlone, &N, &wkopt, &lwork, rwork, &info);
    if (info != 0) {
        fprintf(stderr, "Error: LAPACK zgeev workspace query failed (info=%d).\n", (int)info);
        exit(1);
    }
    lwork = (lapack_int)creal(wkopt);
    if (lwork < 2 * N) lwork = 2 * N;
    work = (lapack_complex_double *)malloc((size_t)lwork * sizeof(*work));
    if (work == NULL) {
        fprintf(stderr, "Error: complex-symmetric eigen cannot allocate workspace.\n");
        exit(1);
    }

    /* The query is specified not to factor A. Repack anyway. */
    csym_pack((const double complex **)a, A, n);
    LAPACK_zgeev(&jobvl, &jobvr, &N, A, &N, W, &vlone, &ldvl,
        (lt > 0) ? VR : &vlone, &N, work, &lwork, rwork, &info);
    if (info != 0) {
        fprintf(stderr, "Error: LAPACK zgeev failed (info=%d).\n", (int)info);
        exit(1);
    }

    for (i = 0; i < n; i++) d[i] = W[i];
    V = NULL;
    if (lt > 0) {
        V = csym_alloc(n, n);
        for (k = 0; k < n; k++) {
            double complex bilin = 0.0;
            double complex scale;

            for (i = 0; i < n; i++) {
                double complex z = VR[i + (size_t)k * n];
                bilin += z * z;
            }
            if (cabs(bilin) > 1e-18) {
                scale = 1.0 / csqrt(bilin);
                for (i = 0; i < n; i++) VR[i + (size_t)k * n] *= scale;
            }
            for (i = 0; i < n; i++) V[k][i] = VR[i + (size_t)k * n];
        }
    }
    csym_sort(d, V, n);
    if (V != NULL) {
        for (i = 0; i < lt; i++) {
            int j;

            for (j = 0; j < n; j++) vt[i][j] = V[i][j];
        }
        csym_free(V, n);
    }

    free(work);
    free(rwork);
    free(VR);
    free(W);
    free(A);
}

void eigen_general_csym(double complex **a, double **b, int n,
    double complex *d, double complex **vt, int lt)
{
    double **B, **L, **IG;
    double complex **A, **TA, **S, **z;
    int i, j, k, l;

    if (n < 1 || a == NULL || b == NULL || d == NULL) {
        fprintf(stderr, "Error: complex-symmetric eigen needs n >= 1.\n");
        exit(1);
    }
    if (vt == NULL || lt <= 0) {
        lt = 0;
        vt = NULL;
    }
    if (lt > n) lt = n;

    B = csym_alloc_real(n);
    L = csym_alloc_real(n);
    IG = csym_alloc_real(n);
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) B[i][j] = b[i][j];
    }
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            double s = 0.5 * (B[i][j] + B[j][i]);
            B[i][j] = s;
            B[j][i] = s;
        }
    }
    csym_cholesky(B, L, n);
    csym_invert_lower(L, IG, n);

    /* S = IG * A * IG^T. Full products, not the triangular short sums. */
    A = csym_alloc(n, n);
    TA = csym_alloc(n, n);
    S = csym_alloc(n, n);
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) A[i][j] = a[i][j];
    }
    csym_symmetrize(A, n);
    for (i = 0; i < n; i++) {
        for (k = 0; k < n; k++) {
            double complex s = 0.0;
            for (l = 0; l < n; l++) s += IG[i][l] * A[l][k];
            TA[i][k] = s;
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double complex s = 0.0;
            for (k = 0; k < n; k++) s += TA[i][k] * IG[j][k];
            S[i][j] = s;
        }
    }

    z = NULL;
    if (lt > 0) z = csym_alloc(lt, n);
    eigen_standard_csym(S, n, d, z, lt);

    /* x = IG^T z. Row z[state][k] gives x_j = sum_k z_k IG[k][j]. */
    if (lt > 0) {
        for (i = 0; i < lt; i++) {
            for (j = 0; j < n; j++) {
                double complex s = 0.0;
                for (k = 0; k < n; k++) s += z[i][k] * IG[k][j];
                vt[i][j] = s;
            }
        }
        csym_free(z, lt);
    }

    csym_free(S, n);
    csym_free(TA, n);
    csym_free(A, n);
    csym_free_real(IG, n);
    csym_free_real(L, n);
    csym_free_real(B, n);
}
