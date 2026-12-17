/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef GEMSTORE_PRINT
#define GEMSTORE_PRINT

#include <gemstore/input.h>
#include <gemstore/model/qmcmodel.h>
#include <gemstore/math/matrix.h>
#include <gemstore/math/cmatrix.h>
#include <gemstore/model/bagmodel.h>
#include <gemstore/model/cdecay.h>

/* Print the GEMSTORE logo */
void print_logo();

/* Print the help message */
void print_help();

/* Print copyright and license information */
void print_copyright();

/* Print structured input parameters in professional form */
void print_input_parameters(const argsInput_t *input);

/* Print meson spectra. len is eigenvalue->len. nshow <= 0 prints every state.
 * The printed norm is c^T N c against overlap. */
void print_meson_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap, 
    const array_t *rms12, int nshow);

/* Two-body molecule spectra. threshold is m1+m2; Ebind = Mass - threshold.
 * len is eigenvalue->len. nshow <= 0 prints every state. */
void print_mol2_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap,
    const array_t *rms12, double threshold, int nshow);

/* Print baryon spectra with overlap-metric normalization and pair RMS.
 * len is eigenvalue->len. nshow <= 0 prints every state. */
void print_baryon_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap,
    const array_t *rms12, const array_t *rms13, const array_t *rms23, int nshow);

/* Three-body molecule spectra. threshold is m1+m2+m3; Ebind = Mass - threshold.
 * len is eigenvalue->len. nshow <= 0 prints every state. */
void print_mol3_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap,
    const array_t *rms12, const array_t *rms13, const array_t *rms23, double threshold, int nshow);

/* Complex-scaled molecule. len is eigenvalue->len. nshow <= 0 prints every state.
 * Width on the screen is -2 Im(mass) in MeV. overlap may be NULL. */
void print_csm_spectra(const char *title, double theta,
    const carray_t *eigenvalue, const cmatrix_t *eigenvector, const matrix_t *overlap,
    double threshold, int nshow);

/* Print one variational bag result per color-spin state. order is NULL without CMI. */
void print_bag_spectra(const bag_mit_t *state, int nstate, const char *order);

/* Print the QMC mean field and the nucleon-matter thermodynamics. */
void print_qmc_matter(const qmc_matter_t *matter);

/* S-wave scattering length and effective range. a0 and r0 are in fm. */
void print_ere(double mu_gev, double a0_fm, double r0_fm);

/* QPC3P0 partial waves and the width in MeV. */
void print_qpc(const qpc_result_t *result);

#endif
