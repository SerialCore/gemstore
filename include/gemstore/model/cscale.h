/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef GEMSTORE_MODEL_CSCALE
#define GEMSTORE_MODEL_CSCALE

#include <gemstore/input.h>
#include <gemstore/math/cmatrix.h>
#include <gemstore/math/matrix.h>

#include <complex.h>

/* Real GEM basis, complex-scaled Hamiltonian
 *   H = Σ m_i + exp(-2 i θ) T + V(r exp(i θ)).
 * input->theta is degrees. entry sends a nonzero angle to compute_spectra_csm.
 * 0 stays on the real mol2 and mol3 drivers.
 * HALQCD is not continued off the real axis. The solver is cseigen.c. */

/* One radial sample. piece is 0 central, 1 spin-spin, 2 tensor.
 * inner is obe_pot_ctx_t, ykw_pot_ctx_t, or eft_pot_ctx_t. */
typedef struct csm_rad {
    double theta;
    model_type_t model;
    int piece;
    const void *inner;
} csm_rad_t;

/* eval[state], evec[state][basis]. Rows are the eigenvectors. */
typedef struct csm_spectrum {
    carray_t eval;
    cmatrix_t evec;
} csm_spectrum_t;

/* Nonzero basis.theta. A zero angle is not checked and stays on the real path. */
void csm_check(const argsInput_t *input);

/* V(r exp(i θ)), already multiplied by the spin matrix element in dyn. */
complex csm_radial(double r, void *ctx);

/* Two-body solve on the full GEM basis. cmol2 filled the matrices.
 * mass and kin are real. vc, vss, and vt are V(r exp(i θ)).
 * vss and vt may be NULL. H = mass + exp(-2 i θ) kin + vc + vss + vt.
 * Overlap stays real. Eigenvectors are rows of spec->evec. */
void mol2_csm_diagonalize(const argsInput_t *input,
    const matrix_t *mass, const matrix_t *kin,
    const cmatrix_t *vc, const cmatrix_t *vss, const cmatrix_t *vt,
    const matrix_t *overlap, csm_spectrum_t *spec);

/* Three-body reduced problem. vt is nkeep × nbas from matrix_orthogonal.
 * spec->evec is expanded back to the full basis (nkeep × nbas). */
void mol3_csm_diagonalize(const argsInput_t *input, const matrix_t *vt,
    const matrix_t *N, const matrix_t T[3],
    const cmatrix_t CVc[3], const cmatrix_t CVss[3], const cmatrix_t CVt[3],
    csm_spectrum_t *spec);

#endif
