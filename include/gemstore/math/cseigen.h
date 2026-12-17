/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef GEMSTORE_MATH_CSEIGEN
#define GEMSTORE_MATH_CSEIGEN

#include <complex.h>

/* Complex-symmetric standard problem A x = λ x, A = A^T (no conjugate).
 * Solved by LAPACK ZGEEV. ZHEEV is Hermitian and must not be used here.
 * ZGEEV normalizes ||x||_2 = 1. Each vector is then rescaled so x^T x = 1.
 * Eigenvalues are sorted by real part, then by imaginary part.
 * vt holds the first lt eigenvectors, one per row. lt <= 0 skips them.
 * The solver copies A. ceigen.c is the separate Hermitian path. */
void eigen_standard_csym(double complex **a, int n, double complex *d,
    double complex **vt, int lt);

/* Generalized problem A x = λ B x.
 * A is complex symmetric. B is real symmetric positive definite.
 * B = L L^T, S = L^{-1} A L^{-T}, then x = L^{-T} z with S z = λ z.
 * Same layout as eigen_general: eigenvalues in d, eigenvectors in rows of vt. */
void eigen_general_csym(double complex **a, double **b, int n,
    double complex *d, double complex **vt, int lt);

#endif
