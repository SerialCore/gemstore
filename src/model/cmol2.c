/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * Two-body molecule GEM. Radial path as meson_nrmodel_GEM: getnu,
 * GRnlr / GRnlp, integral_nlr_hamilton / integral_nlp_hamilton, H c = E N c.
 * Partial waves are S–D mixing with every total spin that couples to J.
 * Tensor S12 mixes those blocks (Liu ²S–⁴D at J=1/2, ⁴S–²D–⁴D at J=3/2).
 */

#include <gemstore/model/cmol2.h>
#include <gemstore/model/obemodel.h>
#include <gemstore/model/ykwmodel.h>
#include <gemstore/model/eftmodel.h>
#include <gemstore/model/halmodel.h>

#include <gemstore/basis/orbit.h>
#include <gemstore/math/soc.h>
#include <gemstore/math/eigen.h>
#include <gemstore/math/matrix.h>
#include <gemstore/math/cmatrix.h>
#include <gemstore/math/integral.h>
#include <gemstore/math/cintegral.h>
#include <gemstore/input.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>

static int mol2_triangle(double a, double b, double c)
{
    return (a + b + 1e-10 >= c) && (a + c + 1e-10 >= b) && (b + c + 1e-10 >= a);
}

static void mol2_term_name(int L, double S, char *out, int n)
{
    const char *lett = "SPDFGHI";
    int mult = (int)(2.0 * S + 1.0 + 1e-8);
    char ell = (L >= 0 && L <= 6) ? lett[L] : '?';
    snprintf(out, (size_t)n, "%d%c", mult, ell);
}

/* (−1)^{ℓ+(2s−S)+(2t−T)} = −1 fermion, +1 boson. */
static int mol2_pair_sym_ok(int ell, double s, double t, double S, double T, int fermion)
{
    int two_s = (int)(2.0 * s + 0.5);
    int two_t = (int)(2.0 * t + 0.5);
    int iS = (int)(S + 0.5);
    int iT = (int)(T + 0.5);
    int expo = ell + (two_s - iS) + (two_t - iT);
    int odd = (expo % 2 != 0);
    return fermion ? odd : !odd;
}

int mol2_build_channels(const argsInput_t *input, int *Lout, double *Sout, int maxch)
{
    double s1, s2, J, S, totI;
    int L0, L, n = 0;
    int ident, fermion;

    if (input == NULL || maxch < 1) {
        return 0;
    }

    s1 = obe_leg_spin(input->type1);
    s2 = obe_leg_spin(input->type2);
    J = input->J;
    L0 = (int)(input->L + 1e-8);
    if (L0 < 0) {
        L0 = 0;
    }

    ident = (input->type1 == input->type2 && fabs(input->m1 - input->m2) < 1e-9);
    fermion = obe_leg_baryon(input->type1);
    totI = input->iso_I;
    if (ident && fabs(input->iso_t1 - input->iso_t2) > 1e-8) {
        fprintf(stderr, "Error: identical legs need equal isospin, t1=%.4g t2=%.4g.\n",
            input->iso_t1, input->iso_t2);
        exit(1);
    }
    if (ident && !mol2_triangle(input->iso_t1, input->iso_t2, totI)) {
        fprintf(stderr, "Error: identical legs have I=%.4g outside t=%.4g.\n",
            totI, input->iso_t1);
        exit(1);
    }

    for (L = L0; L <= L0 + 2; L += 2) {
        for (S = fabs(s1 - s2); S <= s1 + s2 + 1e-10; S += 1.0) {
            if (!mol2_triangle(S, (double)L, J)) {
                continue;
            }
            /* (−1)^{L+(2s−S)+(2t−I)} for any common t, including Σc (t=1). */
            if (ident && !mol2_pair_sym_ok(L, s1, input->iso_t1, S, totI, fermion)) {
                continue;
            }
            if (Lout) Lout[n] = L;
            if (Sout) Sout[n] = S;
            n++;
            if (n >= maxch) {
                return n;
            }
        }
    }
    return n;
}

int mol2_channel_count(const argsInput_t *input)
{
    return mol2_build_channels(input, NULL, NULL, MOL2_CHMAX);
}

static void mol2_radius_RMS(const argsOrbit_t *basis, int nch, int nmax, const matrix_t *Nfi,
    matrix_t *v_out, array_t *rms_out)
{
    int n, a, i, j, ntot;
    matrix_t mR2;

    if (rms_out == NULL || v_out == NULL || Nfi == NULL) {
        return;
    }

    ntot = nch * nmax;
    mR2 = matrix_init(ntot, ntot);
    for (a = 0; a < nch; a++) {
        for (i = 0; i < nmax; i++) {
            for (j = 0; j < nmax; j++) {
                int ia = a * nmax + i;
                int ja = a * nmax + j;
                double factor = 1.0 / sqrt(basis[ia].scale + basis[ja].scale);
                mR2.value[ia][ja] = integral_nlr_radius(GRnlr, factor, &basis[ia], &basis[ja]);
            }
        }
    }

    *rms_out = array_init(v_out->row);
    for (n = 0; n < v_out->row; n++) {
        double nrm = matrix_expect(v_out, n, Nfi);
        double r2 = matrix_expect(v_out, n, &mR2);
        if (nrm > 1e-16 && r2 > 0.0) {
            rms_out->value[n] = sqrt(r2 / nrm) / GEMSTORE_FM;
        }
        else {
            rms_out->value[n] = 0.0;
        }
    }
    matrix_free(&mR2);
}

void mol2_obestat_GEM(const argsInput_t *args_input, const argsOBEModel_t *args_model, argsOBEModelDy_t *args_dynmc, 
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out)
{
    int nmax = args_input->nmax;
    double rmax = args_input->rmax;
    double rmin = args_input->rmin;
    double J = args_input->J;
    double s1 = obe_leg_spin(args_model->type1);
    double s2 = obe_leg_spin(args_model->type2);
    double kss = obe_leg_ss_scale(args_model->type1) * obe_leg_ss_scale(args_model->type2);
    int Lch[MOL2_CHMAX];
    double Sch[MOL2_CHMAX];
    int nch, ntot, a, b, i, j;
    argsOrbit_t *basis;
    matrix_t Hfi, Nfi;
    obe_pot_ctx_t ctx;
    char name[8];

    nch = mol2_build_channels(args_input, Lch, Sch, MOL2_CHMAX);
    if (nch < 1) {
        fprintf(stderr, "Error: no molecular partial waves couple to J=%.1f at L=%.0f",
            J, args_input->L);
        if (args_input->type1 == args_input->type2
            && fabs(args_input->m1 - args_input->m2) < 1e-9) {
            fprintf(stderr, " (identical-leg Fermi/Bose emptied the list)");
        }
        fprintf(stderr, ".\n");
        exit(1);
    }
    ntot = nch * nmax;
    if (e_out == NULL || e_out->value == NULL || e_out->len < ntot) {
        fprintf(stderr, "Error: mol2_obestat_GEM needs e_out of length %d.\n", ntot);
        exit(1);
    }
    if (v_out != NULL && (v_out->row < ntot || v_out->col < ntot)) {
        fprintf(stderr, "Error: mol2_obestat_GEM needs v_out of size %d.\n", ntot);
        exit(1);
    }

    printf("  Molecular channels (J=%.1f):", J);
    for (a = 0; a < nch; a++) {
        mol2_term_name(Lch[a], Sch[a], name, (int)sizeof(name));
        printf("  %s", name);
    }
    printf("   (%d x %d GEM)\n", nch, nmax);
    if (args_input->type1 == args_input->type2
        && fabs(args_input->m1 - args_input->m2) < 1e-9) {
        printf("  identical %s: (−1)^{L+(2s−S)+(2t−I)}=%s\n",
            obe_leg_baryon(args_input->type1) ? "fermions" : "bosons",
            obe_leg_baryon(args_input->type1) ? "−1" : "+1");
    }

    basis = (argsOrbit_t *)malloc((size_t)ntot * sizeof(argsOrbit_t));
    for (a = 0; a < nch; a++) {
        for (i = 0; i < nmax; i++) {
            int ia = a * nmax + i;
            basis[ia].n = i + 1;
            basis[ia].l = Lch[a];
            basis[ia].scale = getnu(i + 1, nmax, rmax, rmin);
        }
    }

    Hfi = matrix_init(ntot, ntot);
    Nfi = matrix_init(ntot, ntot);

    args_dynmc->mi = args_input->m1;
    args_dynmc->mj = args_input->m2;
    args_dynmc->OLSi = 0.0;
    args_dynmc->OLSj = 0.0;
    ctx.model = args_model;
    ctx.dyn = args_dynmc;

    for (a = 0; a < nch; a++) {
        for (b = 0; b < nch; b++) {
            int same = (Lch[a] == Lch[b] && fabs(Sch[a] - Sch[b]) < 1e-10);
            args_dynmc->OCent = operator_center_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);
            args_dynmc->OSdS = kss * operator_sdots_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);
            args_dynmc->OTens = kss * operator_tensor_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);

            for (i = 0; i < nmax; i++) {
                for (j = 0; j < nmax; j++) {
                    int ia = a * nmax + i;
                    int jb = b * nmax + j;
                    double factor_r = 1.0 / sqrt(basis[ia].scale + basis[jb].scale);
                    double factor_p = sqrt(4.0 * basis[ia].scale * basis[jb].scale
                        / (basis[ia].scale + basis[jb].scale));
                    double h = 0.0;
                    double ov = 0.0;

                    if (same) {
                        h += integral_nlp_hamilton(GRnlp, OBEVt, factor_p, &basis[ia], &basis[jb], &ctx);
                        h += integral_nlr_hamilton(GRnlr, OBEVc, factor_r, &basis[ia], &basis[jb], &ctx);
                        h += integral_nlr_hamilton(GRnlr, OBEVss, factor_r, &basis[ia], &basis[jb], &ctx);
                        ov = integral_nlr_overlap(GRnlr, factor_r, &basis[ia], &basis[jb]);
                    }
                    if (fabs(args_dynmc->OTens) > 1e-14) {
                        h += integral_nlr_hamilton(GRnlr, OBEVtens, factor_r, &basis[ia], &basis[jb], &ctx);
                    }
                    Hfi.value[ia][jb] = h;
                    Nfi.value[ia][jb] = ov;
                }
            }
        }
    }

    matrix_symmetrize(&Hfi);
    matrix_symmetrize(&Nfi);

    eigen_general(Hfi.value, Nfi.value, ntot, e_out->value, (v_out == NULL) ? NULL : v_out->value, ntot);
    e_out->len = ntot;

    if (n_out != NULL) {
        *n_out = matrix_init(Nfi.row, Nfi.col);
        matrix_copy(&Nfi, n_out);
    }
    mol2_radius_RMS(basis, nch, nmax, &Nfi, v_out, rms_out);

    free(basis);
    matrix_free(&Hfi);
    matrix_free(&Nfi);
}

void mol2_yukawa_GEM(const argsInput_t *args_input, const argsYKWModel_t *args_model, argsYKWModelDy_t *args_dynmc,
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out)
{
    int nmax = args_input->nmax;
    double rmax = args_input->rmax;
    double rmin = args_input->rmin;
    double J = args_input->J;
    double s1 = obe_leg_spin(args_input->type1);
    double s2 = obe_leg_spin(args_input->type2);
    double kss = obe_leg_ss_scale(args_input->type1) * obe_leg_ss_scale(args_input->type2);
    int Lch[MOL2_CHMAX];
    double Sch[MOL2_CHMAX];
    int nch, ntot, a, b, i, j;
    argsOrbit_t *basis;
    matrix_t Hfi, Nfi;
    ykw_pot_ctx_t ctx;
    char name[8];

    nch = mol2_build_channels(args_input, Lch, Sch, MOL2_CHMAX);
    if (nch < 1) {
        fprintf(stderr, "Error: no molecular partial waves couple to J=%.1f at L=%.0f",
            J, args_input->L);
        if (args_input->type1 == args_input->type2
            && fabs(args_input->m1 - args_input->m2) < 1e-9) {
            fprintf(stderr, " (identical-leg Fermi/Bose emptied the list)");
        }
        fprintf(stderr, ".\n");
        exit(1);
    }
    ntot = nch * nmax;
    if (e_out == NULL || e_out->value == NULL || e_out->len < ntot) {
        fprintf(stderr, "Error: mol2_yukawa_GEM needs e_out of length %d.\n", ntot);
        exit(1);
    }
    if (v_out != NULL && (v_out->row < ntot || v_out->col < ntot)) {
        fprintf(stderr, "Error: mol2_yukawa_GEM needs v_out of size %d.\n", ntot);
        exit(1);
    }

    printf("  Molecular channels (J=%.1f):", J);
    for (a = 0; a < nch; a++) {
        mol2_term_name(Lch[a], Sch[a], name, (int)sizeof(name));
        printf("  %s", name);
    }
    printf("   (%d x %d GEM, YUKAWA)\n", nch, nmax);

    basis = (argsOrbit_t *)malloc((size_t)ntot * sizeof(argsOrbit_t));
    for (a = 0; a < nch; a++) {
        for (i = 0; i < nmax; i++) {
            int ia = a * nmax + i;
            basis[ia].n = i + 1;
            basis[ia].l = Lch[a];
            basis[ia].scale = getnu(i + 1, nmax, rmax, rmin);
        }
    }

    Hfi = matrix_init(ntot, ntot);
    Nfi = matrix_init(ntot, ntot);

    args_dynmc->mi = args_input->m1;
    args_dynmc->mj = args_input->m2;
    ctx.model = args_model;
    ctx.dyn = args_dynmc;

    for (a = 0; a < nch; a++) {
        for (b = 0; b < nch; b++) {
            int same = (Lch[a] == Lch[b] && fabs(Sch[a] - Sch[b]) < 1e-10);
            args_dynmc->OCent = operator_center_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);
            args_dynmc->OSdS = kss * operator_sdots_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);

            for (i = 0; i < nmax; i++) {
                for (j = 0; j < nmax; j++) {
                    int ia = a * nmax + i;
                    int jb = b * nmax + j;
                    double factor_r = 1.0 / sqrt(basis[ia].scale + basis[jb].scale);
                    double factor_p = sqrt(4.0 * basis[ia].scale * basis[jb].scale
                        / (basis[ia].scale + basis[jb].scale));
                    double h = 0.0;
                    double ov = 0.0;

                    if (same) {
                        h += integral_nlp_hamilton(GRnlp, YKWVt, factor_p, &basis[ia], &basis[jb], &ctx);
                        h += integral_nlr_hamilton(GRnlr, YKWVc, factor_r, &basis[ia], &basis[jb], &ctx);
                        h += integral_nlr_hamilton(GRnlr, YKWVss, factor_r, &basis[ia], &basis[jb], &ctx);
                        ov = integral_nlr_overlap(GRnlr, factor_r, &basis[ia], &basis[jb]);
                    }
                    Hfi.value[ia][jb] = h;
                    Nfi.value[ia][jb] = ov;
                }
            }
        }
    }

    matrix_symmetrize(&Hfi);
    matrix_symmetrize(&Nfi);

    eigen_general(Hfi.value, Nfi.value, ntot, e_out->value, (v_out == NULL) ? NULL : v_out->value, ntot);
    e_out->len = ntot;

    if (n_out != NULL) {
        *n_out = matrix_init(Nfi.row, Nfi.col);
        matrix_copy(&Nfi, n_out);
    }
    mol2_radius_RMS(basis, nch, nmax, &Nfi, v_out, rms_out);

    free(basis);
    matrix_free(&Hfi);
    matrix_free(&Nfi);
}

void mol2_eftcont_GEM(const argsInput_t *args_input, const argsEFTModel_t *args_model, argsEFTModelDy_t *args_dynmc,
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out)
{
    int nmax = args_input->nmax;
    double rmax = args_input->rmax;
    double rmin = args_input->rmin;
    double J = args_input->J;
    double s1 = obe_leg_spin(args_input->type1);
    double s2 = obe_leg_spin(args_input->type2);
    int Lch[MOL2_CHMAX];
    double Sch[MOL2_CHMAX];
    int nch, ntot, a, b, i, j;
    argsOrbit_t *basis;
    matrix_t Hfi, Nfi;
    eft_pot_ctx_t ctx;
    char name[8];

    nch = mol2_build_channels(args_input, Lch, Sch, MOL2_CHMAX);
    if (nch < 1) {
        fprintf(stderr, "Error: no molecular partial waves couple to J=%.1f at L=%.0f",
            J, args_input->L);
        if (args_input->type1 == args_input->type2
            && fabs(args_input->m1 - args_input->m2) < 1e-9) {
            fprintf(stderr, " (identical-leg Fermi/Bose emptied the list)");
        }
        fprintf(stderr, ".\n");
        exit(1);
    }
    ntot = nch * nmax;
    if (e_out == NULL || e_out->value == NULL || e_out->len < ntot) {
        fprintf(stderr, "Error: mol2_eftcont_GEM needs e_out of length %d.\n", ntot);
        exit(1);
    }
    if (v_out != NULL && (v_out->row < ntot || v_out->col < ntot)) {
        fprintf(stderr, "Error: mol2_eftcont_GEM needs v_out of size %d.\n", ntot);
        exit(1);
    }

    printf("  Molecular channels (J=%.1f):", J);
    for (a = 0; a < nch; a++) {
        mol2_term_name(Lch[a], Sch[a], name, (int)sizeof(name));
        printf("  %s", name);
    }
    printf("   (%d x %d GEM, EFTCONT)\n", nch, nmax);

    basis = (argsOrbit_t *)malloc((size_t)ntot * sizeof(argsOrbit_t));
    for (a = 0; a < nch; a++) {
        for (i = 0; i < nmax; i++) {
            int ia = a * nmax + i;
            basis[ia].n = i + 1;
            basis[ia].l = Lch[a];
            basis[ia].scale = getnu(i + 1, nmax, rmax, rmin);
        }
    }

    Hfi = matrix_init(ntot, ntot);
    Nfi = matrix_init(ntot, ntot);

    args_dynmc->mi = args_input->m1;
    args_dynmc->mj = args_input->m2;
    ctx.model = args_model;
    ctx.dyn = args_dynmc;

    for (a = 0; a < nch; a++) {
        for (b = 0; b < nch; b++) {
            int same = (Lch[a] == Lch[b] && fabs(Sch[a] - Sch[b]) < 1e-10);
            args_dynmc->OCent = operator_center_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);

            for (i = 0; i < nmax; i++) {
                for (j = 0; j < nmax; j++) {
                    int ia = a * nmax + i;
                    int jb = b * nmax + j;
                    double factor_r = 1.0 / sqrt(basis[ia].scale + basis[jb].scale);
                    double factor_p = sqrt(4.0 * basis[ia].scale * basis[jb].scale
                        / (basis[ia].scale + basis[jb].scale));
                    double h = 0.0;
                    double ov = 0.0;

                    if (same) {
                        h += integral_nlp_hamilton(GRnlp, EFTVt, factor_p, &basis[ia], &basis[jb], &ctx);
                        h += integral_nlr_hamilton(GRnlr, EFTVc, factor_r, &basis[ia], &basis[jb], &ctx);
                        ov = integral_nlr_overlap(GRnlr, factor_r, &basis[ia], &basis[jb]);
                    }
                    Hfi.value[ia][jb] = h;
                    Nfi.value[ia][jb] = ov;
                }
            }
        }
    }

    matrix_symmetrize(&Hfi);
    matrix_symmetrize(&Nfi);

    eigen_general(Hfi.value, Nfi.value, ntot, e_out->value, (v_out == NULL) ? NULL : v_out->value, ntot);
    e_out->len = ntot;

    if (n_out != NULL) {
        *n_out = matrix_init(Nfi.row, Nfi.col);
        matrix_copy(&Nfi, n_out);
    }
    mol2_radius_RMS(basis, nch, nmax, &Nfi, v_out, rms_out);

    free(basis);
    matrix_free(&Hfi);
    matrix_free(&Nfi);
}

void mol2_halqcd_GEM(const argsInput_t *args_input, const argsHALModel_t *args_model, argsHALModelDy_t *args_dynmc,
    array_t *e_out, matrix_t *v_out, matrix_t *n_out, array_t *rms_out)
{
    int nmax = args_input->nmax;
    double rmax = args_input->rmax;
    double rmin = args_input->rmin;
    double J = args_input->J;
    double s1 = obe_leg_spin(args_input->type1);
    double s2 = obe_leg_spin(args_input->type2);
    double kss = obe_leg_ss_scale(args_input->type1) * obe_leg_ss_scale(args_input->type2);
    int Lch[MOL2_CHMAX];
    double Sch[MOL2_CHMAX];
    int nch, ntot, a, b, i, j;
    argsOrbit_t *basis;
    matrix_t Hfi, Nfi;
    hal_pot_ctx_t ctx;
    char name[8];

    nch = mol2_build_channels(args_input, Lch, Sch, MOL2_CHMAX);
    if (nch < 1) {
        fprintf(stderr, "Error: no molecular partial waves couple to J=%.1f at L=%.0f",
            J, args_input->L);
        if (args_input->type1 == args_input->type2
            && fabs(args_input->m1 - args_input->m2) < 1e-9) {
            fprintf(stderr, " (identical-leg Fermi/Bose emptied the list)");
        }
        fprintf(stderr, ".\n");
        exit(1);
    }
    ntot = nch * nmax;
    if (e_out == NULL || e_out->value == NULL || e_out->len < ntot) {
        fprintf(stderr, "Error: mol2_halqcd_GEM needs e_out of length %d.\n", ntot);
        exit(1);
    }
    if (v_out != NULL && (v_out->row < ntot || v_out->col < ntot)) {
        fprintf(stderr, "Error: mol2_halqcd_GEM needs v_out of size %d.\n", ntot);
        exit(1);
    }

    printf("  Molecular channels (J=%.1f):", J);
    for (a = 0; a < nch; a++) {
        mol2_term_name(Lch[a], Sch[a], name, (int)sizeof(name));
        printf("  %s", name);
    }
    printf("   (%d x %d GEM, HALQCD)\n", nch, nmax);

    basis = (argsOrbit_t *)malloc((size_t)ntot * sizeof(argsOrbit_t));
    for (a = 0; a < nch; a++) {
        for (i = 0; i < nmax; i++) {
            int ia = a * nmax + i;
            basis[ia].n = i + 1;
            basis[ia].l = Lch[a];
            basis[ia].scale = getnu(i + 1, nmax, rmax, rmin);
        }
    }

    Hfi = matrix_init(ntot, ntot);
    Nfi = matrix_init(ntot, ntot);

    args_dynmc->mi = args_input->m1;
    args_dynmc->mj = args_input->m2;
    ctx.model = args_model;
    ctx.dyn = args_dynmc;

    for (a = 0; a < nch; a++) {
        for (b = 0; b < nch; b++) {
            int same = (Lch[a] == Lch[b] && fabs(Sch[a] - Sch[b]) < 1e-10);
            args_dynmc->OCent = operator_center_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);
            args_dynmc->OSdS = kss * operator_sdots_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);
            args_dynmc->OTens = kss * operator_tensor_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);

            for (i = 0; i < nmax; i++) {
                for (j = 0; j < nmax; j++) {
                    int ia = a * nmax + i;
                    int jb = b * nmax + j;
                    double factor_r = 1.0 / sqrt(basis[ia].scale + basis[jb].scale);
                    double factor_p = sqrt(4.0 * basis[ia].scale * basis[jb].scale
                        / (basis[ia].scale + basis[jb].scale));
                    double h = 0.0;
                    double ov = 0.0;

                    if (same) {
                        h += integral_nlp_hamilton(GRnlp, HALKin, factor_p, &basis[ia], &basis[jb], &ctx);
                        h += integral_nlr_hamilton(GRnlr, HALVc, factor_r, &basis[ia], &basis[jb], &ctx);
                        h += integral_nlr_hamilton(GRnlr, HALVss, factor_r, &basis[ia], &basis[jb], &ctx);
                        ov = integral_nlr_overlap(GRnlr, factor_r, &basis[ia], &basis[jb]);
                    }
                    if (fabs(args_dynmc->OTens) > 1e-14) {
                        h += integral_nlr_hamilton(GRnlr, HALVten, factor_r, &basis[ia], &basis[jb], &ctx);
                    }
                    Hfi.value[ia][jb] = h;
                    Nfi.value[ia][jb] = ov;
                }
            }
        }
    }

    matrix_symmetrize(&Hfi);
    matrix_symmetrize(&Nfi);

    eigen_general(Hfi.value, Nfi.value, ntot, e_out->value, (v_out == NULL) ? NULL : v_out->value, ntot);
    e_out->len = ntot;

    if (n_out != NULL) {
        *n_out = matrix_init(Nfi.row, Nfi.col);
        matrix_copy(&Nfi, n_out);
    }
    mol2_radius_RMS(basis, nch, nmax, &Nfi, v_out, rms_out);

    free(basis);
    matrix_free(&Hfi);
    matrix_free(&Nfi);
}

/*=======================Complex Scaling=======================*/

/* piece 0 is the rest mass. piece 1 is p²/(2μ). OCent is read at call
 * time, because the channel loop overwrites it. */
typedef struct mol2_csm_kin {
    double mi;
    double mj;
    const double *cent;
    int piece;
} mol2_csm_kin_t;

static double mol2_csm_kin(double p, void *ctx)
{
    const mol2_csm_kin_t *k = (const mol2_csm_kin_t *)ctx;
    double cent = (k->cent != NULL) ? *k->cent : 1.0;
    double mu;

    if (k->piece == 0) return cent * (k->mi + k->mj);
    if (k->mi <= 0.0 || k->mj <= 0.0) return 0.0;
    mu = k->mi * k->mj / (k->mi + k->mj);
    return cent * p * p / (2.0 * mu);
}

void mol2_csm_GEM(const argsInput_t *input, csm_spectrum_t *spec, matrix_t *n_out)
{
    int nmax, nch, ntot, a, b, i, j;
    int has_vss, has_vt;
    int Lch[MOL2_CHMAX];
    double Sch[MOL2_CHMAX];
    double J, s1, s2, kss, theta;
    double *cent = NULL;
    argsOrbit_t *basis;
    matrix_t mass, kin, overlap;
    cmatrix_t vc, vss, vt;
    mol2_csm_kin_t kinctx;
    csm_rad_t rad_c, rad_s, rad_t;
    argsOBEModel_t obe;
    argsOBEModelDy_t obe_dyn = {0};
    obe_pot_ctx_t obe_ctx;
    argsYKWModel_t ykw;
    argsYKWModelDy_t ykw_dyn = {0};
    ykw_pot_ctx_t ykw_ctx;
    argsEFTModel_t eft;
    argsEFTModelDy_t eft_dyn = {0};
    eft_pot_ctx_t eft_ctx;
    const void *inner = NULL;
    char name[8];

    if (input == NULL || spec == NULL) {
        fprintf(stderr, "Error: mol2_csm_GEM needs a spectrum.\n");
        exit(1);
    }
    csm_check(input);
    if (input->theta == 0.0) {
        fprintf(stderr, "Error: mol2_csm_GEM is the scaled path. theta == 0 stays on the real driver.\n");
        exit(1);
    }

    nmax = input->nmax;
    J = input->J;
    s1 = obe_leg_spin(input->type1);
    s2 = obe_leg_spin(input->type2);
    kss = obe_leg_ss_scale(input->type1) * obe_leg_ss_scale(input->type2);
    theta = input->theta * M_PI / 180.0;
    has_vss = (input->model != MODEL_EFTCONT);
    has_vt = (input->model == MODEL_OBESTAT);

    nch = mol2_build_channels(input, Lch, Sch, MOL2_CHMAX);
    if (nch < 1) {
        fprintf(stderr, "Error: no molecular partial waves couple to J=%.1f at L=%.0f",
            J, input->L);
        if (input->type1 == input->type2 && fabs(input->m1 - input->m2) < 1e-9) {
            fprintf(stderr, " (identical-leg Fermi/Bose emptied the list)");
        }
        fprintf(stderr, ".\n");
        exit(1);
    }
    ntot = nch * nmax;

    if (input->model == MODEL_OBESTAT) {
        obe = argsOBEModel_from(input, 0);
        obe_dyn.mi = input->m1;
        obe_dyn.mj = input->m2;
        obe_ctx.model = &obe;
        obe_ctx.dyn = &obe_dyn;
        inner = &obe_ctx;
        cent = &obe_dyn.OCent;
    }
    else if (input->model == MODEL_YUKAWA) {
        ykw = argsYKWModel_from(input, 0);
        ykw_dyn.mi = input->m1;
        ykw_dyn.mj = input->m2;
        ykw_ctx.model = &ykw;
        ykw_ctx.dyn = &ykw_dyn;
        inner = &ykw_ctx;
        cent = &ykw_dyn.OCent;
    }
    else if (input->model == MODEL_EFTCONT) {
        eft = argsEFTModel_from(input, 0);
        eft_dyn.mi = input->m1;
        eft_dyn.mj = input->m2;
        eft_ctx.model = &eft;
        eft_ctx.dyn = &eft_dyn;
        inner = &eft_ctx;
        cent = &eft_dyn.OCent;
    }

    printf("  Complex scaling theta: %.6f deg\n", input->theta);
    printf("  Molecular channels (J=%.1f):", J);
    for (a = 0; a < nch; a++) {
        mol2_term_name(Lch[a], Sch[a], name, (int)sizeof(name));
        printf("  %s", name);
    }
    printf("   (%d x %d GEM, complex scaling)\n", nch, nmax);
    if (input->type1 == input->type2 && fabs(input->m1 - input->m2) < 1e-9) {
        printf("  identical %s: (−1)^{L+(2s−S)+(2t−I)}=%s\n",
            obe_leg_baryon(input->type1) ? "fermions" : "bosons",
            obe_leg_baryon(input->type1) ? "−1" : "+1");
    }

    basis = (argsOrbit_t *)malloc((size_t)ntot * sizeof(argsOrbit_t));
    for (a = 0; a < nch; a++) {
        for (i = 0; i < nmax; i++) {
            int ia = a * nmax + i;
            basis[ia].n = i + 1;
            basis[ia].l = Lch[a];
            basis[ia].scale = getnu(i + 1, nmax, input->rmax, input->rmin);
        }
    }

    mass = matrix_init(ntot, ntot);
    kin = matrix_init(ntot, ntot);
    overlap = matrix_init(ntot, ntot);
    vc = cmatrix_init(ntot, ntot);
    vss = cmatrix_init(ntot, ntot);
    vt = cmatrix_init(ntot, ntot);
    kinctx.mi = input->m1;
    kinctx.mj = input->m2;
    kinctx.cent = cent;
    rad_c.theta = theta;
    rad_c.model = input->model;
    rad_c.piece = 0;
    rad_c.inner = inner;
    rad_s = rad_c;
    rad_s.piece = 1;
    rad_t = rad_c;
    rad_t.piece = 2;

    for (a = 0; a < nch; a++) {
        for (b = 0; b < nch; b++) {
            int same = (Lch[a] == Lch[b] && fabs(Sch[a] - Sch[b]) < 1e-10);
            double ocent = operator_center_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);
            double osds = kss * operator_sdots_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J);
            double otens = has_vt
                ? kss * operator_tensor_sl(s1, s2, Sch[a], Lch[a], s1, s2, Sch[b], Lch[b], J)
                : 0.0;

            *cent = ocent;
            if (input->model == MODEL_OBESTAT) {
                obe_dyn.OSdS = osds;
                obe_dyn.OTens = otens;
            }
            else if (input->model == MODEL_YUKAWA) {
                ykw_dyn.OSdS = osds;
            }

            for (i = 0; i < nmax; i++) {
                for (j = 0; j < nmax; j++) {
                    int ia = a * nmax + i;
                    int jb = b * nmax + j;
                    double factor_r = 1.0 / sqrt(basis[ia].scale + basis[jb].scale);
                    double factor_p = sqrt(4.0 * basis[ia].scale * basis[jb].scale
                        / (basis[ia].scale + basis[jb].scale));

                    if (same) {
                        kinctx.piece = 0;
                        mass.value[ia][jb] = integral_nlp_hamilton(GRnlp, mol2_csm_kin, factor_p,
                            &basis[ia], &basis[jb], &kinctx);
                        kinctx.piece = 1;
                        kin.value[ia][jb] = integral_nlp_hamilton(GRnlp, mol2_csm_kin, factor_p,
                            &basis[ia], &basis[jb], &kinctx);
                        vc.value[ia][jb] = integral_nlr_hamilton_c(GRnlr, csm_radial, factor_r,
                            &basis[ia], &basis[jb], &rad_c);
                        if (has_vss) {
                            vss.value[ia][jb] = integral_nlr_hamilton_c(GRnlr, csm_radial, factor_r,
                                &basis[ia], &basis[jb], &rad_s);
                        }
                        overlap.value[ia][jb] = integral_nlr_overlap(GRnlr, factor_r,
                            &basis[ia], &basis[jb]);
                    }
                    if (has_vt && fabs(otens) > 1e-14) {
                        vt.value[ia][jb] = integral_nlr_hamilton_c(GRnlr, csm_radial, factor_r,
                            &basis[ia], &basis[jb], &rad_t);
                    }
                }
            }
        }
    }

    matrix_symmetrize(&overlap);
    mol2_csm_diagonalize(input, &mass, &kin, &vc,
        has_vss ? &vss : NULL, has_vt ? &vt : NULL, &overlap, spec);

    if (n_out != NULL) {
        *n_out = matrix_init(overlap.row, overlap.col);
        matrix_copy(&overlap, n_out);
    }

    if (input->print_wfn) {
        for (i = 0; i < ntot; i++) {
            char path[280];
            FILE *wf;
            sprintf(path, "%s.wfn.%d.dat", input->project, i + 1);
            wf = fopen(path, "w");
            if (!wf) continue;
            fprintf(wf, "# i re im\n");
            for (j = 0; j < ntot; j++) {
                fprintf(wf, "%d  %.16e  %.16e\n", j,
                    creal(spec->evec.value[i][j]), cimag(spec->evec.value[i][j]));
            }
            fclose(wf);
        }
    }

    free(basis);
    matrix_free(&mass);
    matrix_free(&kin);
    matrix_free(&overlap);
    cmatrix_free(&vc);
    cmatrix_free(&vss);
    cmatrix_free(&vt);
}
