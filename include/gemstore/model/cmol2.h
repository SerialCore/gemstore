/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef GEMSTORE_MODEL_CMOL2
#define GEMSTORE_MODEL_CMOL2

#include <gemstore/input.h>
#include <gemstore/math/matrix.h>
#include <gemstore/model/cscale.h>
#include <gemstore/param/argset.h>

/* Two spin-3/2 legs have S = 0,1,2,3 and two partial waves, at most 8. */
#define MOL2_CHMAX 8

/* S–D mixing with every total spin that couples to J.
 * Identical legs (same type and mass, any common t) keep only the
 * Fermi/Bose-allowed (L, S, I). I is the system isospin. Returns the
 * number of channels. L[] and S[] may be NULL. */
int mol2_build_channels(const argsInput_t *input, int *L, double *S, int maxch);
int mol2_channel_count(const argsInput_t *input);

/* Two-body molecular GEM, MODEL_OBESTAT.
 * Block basis: nch partial waves times nmax Gaussians. Tensor S12 mixes
 * the S and D blocks (Liu ²S_{1/2}–⁴D_{1/2} or ⁴S–²D–⁴D at J=3/2).
 * H = T + Vc + Vss + Vt, T = m1+m2+p²/2μ, solved as H c = E N c.
 * e_out / v_out must hold nch*nmax. Eigenvalues are the molecule mass. */
void mol2_obestat_GEM(const argsInput_t *args_input, const argsOBEModel_t *args_model, argsOBEModelDy_t *args_dynmc, 
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out);

/* Two-body GEM with MODEL_YUKAWA. Same partial-wave blocks as OBESTAT.
 * V = Vc + Vss (σ1·σ2) on Dirac legs; Vt = 0, so the S and D blocks stay diagonal.
 * Eigenvalues are the molecule mass. */
void mol2_yukawa_GEM(const argsInput_t *args_input, const argsYKWModel_t *args_model, argsYKWModelDy_t *args_dynmc,
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out);

/* Two-body GEM with MODEL_EFTCONT. Central contact only, so partial waves
 * do not mix. Eigenvalues are the molecule mass. */
void mol2_eftcont_GEM(const argsInput_t *args_input, const argsEFTModel_t *args_model, argsEFTModelDy_t *args_dynmc,
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out);

/* Two-body GEM with MODEL_HALQCD. V = V0 + Vσ σ1·σ2 + VT S12.
 * Tensor S12 mixes S and D. Eigenvalues are the molecule mass. */
void mol2_halqcd_GEM(const argsInput_t *args_input, const argsHALModel_t *args_model, argsHALModelDy_t *args_dynmc,
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out);

/* Complex-scaled two-body GEM. Channels, geometric Gaussians, and the S–D
 * blocks match the real drivers. mass and kin stay real. vc, vss, and vt
 * are V(r exp(i θ)). mol2_csm_diagonalize multiplies kin by exp(-2 i θ).
 * n_out receives the real overlap when it is not NULL. */
void mol2_csm_GEM(const argsInput_t *input, csm_spectrum_t *spec, matrix_t *n_out);

#endif
