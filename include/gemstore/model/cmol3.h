/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef GEMSTORE_MODEL_CMOL3
#define GEMSTORE_MODEL_CMOL3

#include <gemstore/input.h>
#include <gemstore/math/matrix.h>
#include <gemstore/model/cscale.h>

/* Three-body molecular GEM, SYSTEM_MOLECUL3 + MODEL_HYBRID.
 * Each pair is OBESTAT, YUKAWA, EFTCONT, or HALQCD (or another radial kernel
 * registered in mol3_load_pairs). Jacobi charts c=1,2,3 with physical masses and
 * hadron spins 0, 1/2, 1, and 3/2 (SPIN32).
 * H = Σ m_i + Σ p_i²/(2m_i) + Σ_pairs (Vc + Vss s_i·s_j + Vt S12), Vls=0.
 * system.I is required: pair tij is a basis QN recoupled to total I.
 * OBE cc and eta are required in each pair's OBESTAT param file.
 * Pair ⟨τ·τ⟩ is set by recoupling to I. t1,t2,t3 are required.
 * π/ρ use c_i c_j Ti·Tj with c=2 on a doublet (τ) and c=1 on integer isospin.
 * Identical legs: same type and mass. DIRAC and SPIN32 are fermions, VECTOR and
 * PSEUDOSCALAR are bosons. A Jacobi ρ-pair that is identical is kept
 * only when (−1)^{lρ+(2s−sij)+(2t−tij)} equals −1 (fermion) or +1
 * (boson). Three identical legs: one S3 component, rearrangement sum of
 * charts c=1,2,3 at the same (l, sij, tij). One identical pair: that
 * ρ-chart, plus |c_a⟩+εP|c_a⟩ on the other two charts (ε=−1 fermion,
 * +1 boson; P exchanges the pair, ρ→−ρ). Distinguishable legs:
 * independent charts.
 * Overcomplete N is pruned, then H' u = E u. Eigenvalues are the mass.
 * input->theta == 0 ignores csm and keeps this real path.
 * input->theta != 0 fills csm and does not write RMS. e_out may be NULL. */
void mol3_hybrid_GEM(const argsInput_t *args_input,
    array_t *e_out, matrix_t *v_out, matrix_t *n_out,
    array_t *rms12, array_t *rms13, array_t *rms23,
    csm_spectrum_t *csm);

#endif
