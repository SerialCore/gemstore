/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * Complex scaling on matrices built by cmol2 and cmol3. Channels, spin,
 * isospin, the GEM basis, and the overlap stay real.
 *   H(θ) = Σ m_i + exp(-2 i θ) T + V(r exp(i θ)).
 * Masses are not scaled. Both Jacobi momenta share one angle.
 * θ on input is degrees. θ = 0 never enters this file: compute.c keeps
 * eigen_general and eigen_standard. H is complex symmetric, solved in cseigen.c.
 */

#include <gemstore/model/cscale.h>
#include <gemstore/model/obemodel.h>
#include <gemstore/model/ykwmodel.h>
#include <gemstore/model/eftmodel.h>

#include <gemstore/basis/orbit.h>
#include <gemstore/math/cseigen.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>

void csm_check(const argsInput_t *input)
{
    int eft = 0;
    int p;

    if (input == NULL) return;
    if (!isfinite(input->theta) || fabs(input->theta) >= 90.0) {
        fprintf(stderr, "Error: complex scaling needs |theta| < 90 deg.\n");
        exit(1);
    }
    if (input->task != TASK_SPECTRA
        || (input->system != SYSTEM_MOLECUL2 && input->system != SYSTEM_MOLECUL3)) {
        fprintf(stderr, "Error: complex scaling is available for MOLECUL2 and MOLECUL3 spectra.\n");
        exit(1);
    }

    if (input->system == SYSTEM_MOLECUL2) {
        if (input->model == MODEL_HALQCD) {
            fprintf(stderr, "Error: complex scaling does not accept HALQCD. The table is known only on the real axis.\n");
            exit(1);
        }
        if (input->model == MODEL_EFTCONT) eft = 1;
        else if (input->model != MODEL_OBESTAT && input->model != MODEL_YUKAWA) {
            fprintf(stderr, "Error: complex scaling supports OBESTAT, YUKAWA, and EFTCONT.\n");
            exit(1);
        }
    }
    else {
        if (input->model != MODEL_HYBRID) {
            fprintf(stderr, "Error: MOLECUL3 complex scaling needs HYBRID pair models.\n");
            exit(1);
        }
        for (p = 0; p < MOL3_PAIR_N; p++) {
            model_type_t kind = input->mol3_pairs[p].model;
            if (kind == MODEL_HALQCD) {
                fprintf(stderr, "Error: complex scaling does not accept HALQCD on pair %d. The table is known only on the real axis.\n", p + 1);
                exit(1);
            }
            if (kind == MODEL_EFTCONT) eft = 1;
            else if (kind != MODEL_OBESTAT && kind != MODEL_YUKAWA) {
                fprintf(stderr, "Error: complex scaling supports OBESTAT, YUKAWA, and EFTCONT.\n");
                exit(1);
            }
        }
    }

    if (eft && fabs(input->theta) >= 45.0) {
        fprintf(stderr, "Error: EFT contact complex scaling needs |theta| < 45 deg.\n");
        exit(1);
    }
}

static complex csm_obe(double r, const csm_rad_t *rad)
{
    const obe_pot_ctx_t *ctx = (const obe_pot_ctx_t *)rad->inner;
    complex z = r * cexp(I * rad->theta);
    complex vc, vss, vt, out;
    double op = 1.0;

    obe_radial_c(ctx->model, z, &vc, &vss, &vt);
    if (rad->piece == 0) out = vc;
    else if (rad->piece == 1) out = vss;
    else out = vt;

    if (ctx->dyn != NULL) {
        if (rad->piece == 0) op = ctx->dyn->OCent;
        else if (rad->piece == 1) op = ctx->dyn->OSdS;
        else op = ctx->dyn->OTens;
    }
    return op * out;
}

/* Clamp r before forming z, as YKWVc does, then continue (V/r) exp(-μ r). */
static complex csm_yukawa(double r, const csm_rad_t *rad)
{
    const ykw_pot_ctx_t *ctx = (const ykw_pot_ctx_t *)rad->inner;
    const argsYKWModel_t *model = ctx->model;
    complex z, rfm, acc;
    double op = 1.0;
    int i;

    if (r < 1e-8) r = 1e-8;
    z = r * cexp(I * rad->theta);
    rfm = z / GEMSTORE_FM;
    acc = 0.0;
    for (i = 0; i < model->nterm; i++) {
        const argsYKWTerm_t *t = &model->term[i];
        complex y;

        if (t->mu < 0.0) continue;
        y = 1.0e-3 * t->V * cexp(-t->mu * rfm) / rfm;
        if (rad->piece == 0) acc += (t->wigner + 0.5 * t->bartlett) * y;
        else if (rad->piece == 1) acc += 0.5 * t->bartlett * y;
    }
    if (ctx->dyn != NULL) {
        op = (rad->piece == 0) ? ctx->dyn->OCent : ctx->dyn->OSdS;
    }
    return op * acc;
}

/* exp(-(r/Rc)^2) continues as exp(-(r/Rc)^2 exp(2 i θ)). */
static complex csm_eft(double r, const csm_rad_t *rad)
{
    const eft_pot_ctx_t *ctx = (const eft_pot_ctx_t *)rad->inner;
    double rc = ctx->model->Rc;
    double rfm, x;
    double op = 1.0;

    if (rc <= 0.0 || rad->piece != 0) return 0.0;
    if (ctx->dyn != NULL) op = ctx->dyn->OCent;
    rfm = r / GEMSTORE_FM;
    x = rfm / rc;
    return op * (-1.0e-3 * ctx->model->Ca * cexp(-(x * x) * cexp(2.0 * I * rad->theta)));
}

complex csm_radial(double r, void *ctx)
{
    const csm_rad_t *rad = (const csm_rad_t *)ctx;

    if (rad == NULL) return 0.0;
    if (rad->model == MODEL_OBESTAT) return csm_obe(r, rad);
    if (rad->model == MODEL_YUKAWA) return csm_yukawa(r, rad);
    if (rad->model == MODEL_EFTCONT) return csm_eft(r, rad);
    if (rad->model == MODEL_HALQCD) {
        fprintf(stderr, "Error: complex scaling does not accept HALQCD. The table is known only on the real axis.\n");
        exit(1);
    }
    fprintf(stderr, "Error: complex scaling supports OBESTAT, YUKAWA, and EFTCONT.\n");
    exit(1);
}

void mol2_csm_diagonalize(const argsInput_t *input,
    const matrix_t *mass, const matrix_t *kin,
    const cmatrix_t *vc, const cmatrix_t *vss, const cmatrix_t *vt,
    const matrix_t *overlap, csm_spectrum_t *spec)
{
    int n, i, j;
    complex phase;
    cmatrix_t H;

    if (input == NULL || mass == NULL || kin == NULL || vc == NULL
        || overlap == NULL || spec == NULL
        || mass->value == NULL || kin->value == NULL || vc->value == NULL
        || overlap->value == NULL) {
        fprintf(stderr, "Error: mol2_csm_diagonalize needs the operator matrices and a spectrum.\n");
        exit(1);
    }
    csm_check(input);
    if (input->theta == 0.0) {
        fprintf(stderr, "Error: mol2_csm_diagonalize is the scaled path. theta == 0 stays on the real driver.\n");
        exit(1);
    }

    n = overlap->row;
    phase = cexp(-2.0 * I * input->theta * M_PI / 180.0);
    H = cmatrix_init(n, n);
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            complex h = mass->value[i][j];

            h += phase * kin->value[i][j];
            h += vc->value[i][j];
            if (vss != NULL && vss->value != NULL) h += vss->value[i][j];
            if (vt != NULL && vt->value != NULL) h += vt->value[i][j];
            H.value[i][j] = h;
        }
    }
    cmatrix_symmetrize(&H);

    spec->eval = carray_init(n);
    spec->evec = cmatrix_init(n, n);
    eigen_general_csym((complex **)H.value, overlap->value, n,
        (complex *)spec->eval.value,
        (complex **)spec->evec.value, n);
    cmatrix_free(&H);
}

/* H += phase * (vt M vt^T). One of realM, cM is set. vt is nkeep × nbas. */
static void csm_reduce_add(cmatrix_t *H, const matrix_t *vt, complex phase,
    const matrix_t *realM, const cmatrix_t *cM)
{
    int nkeep = vt->row;
    int nbas = vt->col;
    int i, j, k, l;
    cmatrix_t tmp = cmatrix_init(nbas, nkeep);

    for (k = 0; k < nbas; k++) {
        for (j = 0; j < nkeep; j++) {
            complex s = 0.0;
            for (l = 0; l < nbas; l++) {
                complex mkl = (realM != NULL)
                    ? realM->value[k][l] : cM->value[k][l];
                s += mkl * vt->value[j][l];
            }
            tmp.value[k][j] = s;
        }
    }
    for (i = 0; i < nkeep; i++) {
        for (j = 0; j < nkeep; j++) {
            complex s = 0.0;
            for (k = 0; k < nbas; k++) s += vt->value[i][k] * tmp.value[k][j];
            H->value[i][j] += phase * s;
        }
    }
    cmatrix_free(&tmp);
}

void mol3_csm_diagonalize(const argsInput_t *input, const matrix_t *vt,
    const matrix_t *N, const matrix_t T[3],
    const cmatrix_t CVc[3], const cmatrix_t CVss[3], const cmatrix_t CVt[3],
    csm_spectrum_t *spec)
{
    int nkeep, nbas, n, i, k, p;
    double mtot;
    complex phase;
    cmatrix_t H, u;

    if (input == NULL || vt == NULL || N == NULL || spec == NULL) {
        fprintf(stderr, "Error: mol3_csm_diagonalize needs the reduced basis and a spectrum.\n");
        exit(1);
    }
    csm_check(input);
    if (input->theta == 0.0) {
        fprintf(stderr, "Error: mol3_csm_diagonalize is the scaled path. theta == 0 stays on the real driver.\n");
        exit(1);
    }

    nkeep = vt->row;
    nbas = vt->col;
    mtot = input->m1 + input->m2 + input->m3;
    phase = cexp(-2.0 * I * input->theta * M_PI / 180.0);

    H = cmatrix_init(nkeep, nkeep);
    csm_reduce_add(&H, vt, mtot, N, NULL);
    for (p = 0; p < 3; p++) {
        csm_reduce_add(&H, vt, phase, &T[p], NULL);
        csm_reduce_add(&H, vt, 1.0, NULL, &CVc[p]);
        csm_reduce_add(&H, vt, 1.0, NULL, &CVss[p]);
        csm_reduce_add(&H, vt, 1.0, NULL, &CVt[p]);
    }
    cmatrix_symmetrize(&H);

    spec->eval = carray_init(nkeep);
    u = cmatrix_init(nkeep, nkeep);
    eigen_standard_csym((complex **)H.value, nkeep,
        (complex *)spec->eval.value,
        (complex **)u.value, nkeep);

    /* Full-basis coefficient c = u_row * vt, so c^T N c uses the original overlap. */
    spec->evec = cmatrix_init(nkeep, nbas);
    for (n = 0; n < nkeep; n++) {
        for (i = 0; i < nbas; i++) {
            complex s = 0.0;
            for (k = 0; k < nkeep; k++) s += u.value[n][k] * vt->value[k][i];
            spec->evec.value[n][i] = s;
        }
    }

    cmatrix_free(&u);
    cmatrix_free(&H);
}
