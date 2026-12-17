/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <gemstore/write.h>
#include <gemstore/basis/orbit.h>
#include <gemstore/math/soc.h>
#include <gemstore/model/gimodel.h>
#include <gemstore/model/nrmodel.h>
#include <gemstore/model/obemodel.h>
#include <gemstore/model/ykwmodel.h>
#include <gemstore/model/eftmodel.h>
#include <gemstore/model/halmodel.h>
#include <gemstore/model/cmol2.h>
#include <gemstore/model/wfntrans.h>
#include <gemstore/types.h>

#include "cJSON.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int write_meson_spectra(const argsInput_t *input, const array_t *mass, const array_t *radius, const matrix_t *vector, int len)
{
    if (input == NULL || mass == NULL || radius == NULL || vector == NULL || len <= 0) {
        fprintf(stderr, "Error: Invalid input parameters to write_meson_spectra()\n");
        return 0;
    }

    FILE *pf;
    cJSON *root = NULL;
    cJSON *states = NULL;
    char *json_text = NULL;
    int state = 0;

    char path[267];
    sprintf(path, "%s%s", input->project, ".state.json");
    pf = fopen(path, "w");

    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    /* Create root object with "states" array (no other metadata) */
    root = cJSON_CreateObject();
    if (root == NULL) {
        fprintf(stderr, "Error: Cannot allocate JSON root for %s\n", path);
        fclose(pf);
        return 0;
    }

    states = cJSON_AddArrayToObject(root, "states");
    if (states == NULL) {
        fprintf(stderr, "Error: Cannot allocate states array for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    /* Populate states array with state objects */
    for (int n = 0; n < len; n++) {
        cJSON *state_obj = cJSON_CreateObject();
        cJSON *eigenvector = cJSON_CreateArray();

        if (state_obj == NULL || eigenvector == NULL) {
            cJSON_Delete(eigenvector);
            cJSON_Delete(state_obj);
            fprintf(stderr, "Error: Cannot allocate state JSON for %s\n", path);
            cJSON_Delete(root);
            fclose(pf);
            return 0;
        }

        cJSON_AddNumberToObject(state_obj, "index", n + 1);
        cJSON_AddNumberToObject(state_obj, "mass", mass->value[n]);
        cJSON_AddNumberToObject(state_obj, "rms_radius", radius->value[n]);

        for (int d = 0; d < vector->col; d++) {
            cJSON_AddItemToArray(eigenvector, cJSON_CreateNumber(vector->value[n][d]));
        }

        cJSON_AddItemToObject(state_obj, "eigenvector", eigenvector);
        cJSON_AddItemToArray(states, state_obj);
    }

    json_text = cJSON_Print(root);
    if (json_text == NULL) {
        fprintf(stderr, "Error: Cannot serialize JSON output for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    if (fputs(json_text, pf) == EOF) {
        fprintf(stderr, "Error: Failed writing JSON output to %s\n", path);
        cJSON_Delete(root);
        free(json_text);
        fclose(pf);
        return 0;
    }

    state = fclose(pf) == 0 ? 1 : 0;
    cJSON_Delete(root);
    free(json_text);

    return state;
}

int write_baryon_spectra(const argsInput_t *input, const array_t *mass, const matrix_t *vector,
    const array_t *rms12, const array_t *rms13, const array_t *rms23, int len)
{
    if (input == NULL || mass == NULL || vector == NULL || len <= 0) {
        fprintf(stderr, "Error: Invalid input parameters to write_baryon_spectra()\n");
        return 0;
    }

    FILE *pf;
    cJSON *root = NULL;
    cJSON *states = NULL;
    char *json_text = NULL;
    int state = 0;

    char path[267];
    sprintf(path, "%s%s", input->project, ".state.json");
    pf = fopen(path, "w");

    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    root = cJSON_CreateObject();
    if (root == NULL) {
        fprintf(stderr, "Error: Cannot allocate JSON root for %s\n", path);
        fclose(pf);
        return 0;
    }

    states = cJSON_AddArrayToObject(root, "states");
    if (states == NULL) {
        fprintf(stderr, "Error: Cannot allocate states array for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    for (int n = 0; n < len; n++) {
        cJSON *state_obj = cJSON_CreateObject();
        cJSON *eigenvector = cJSON_CreateArray();

        if (state_obj == NULL || eigenvector == NULL) {
            cJSON_Delete(eigenvector);
            cJSON_Delete(state_obj);
            fprintf(stderr, "Error: Cannot allocate state JSON for %s\n", path);
            cJSON_Delete(root);
            fclose(pf);
            return 0;
        }

        cJSON_AddNumberToObject(state_obj, "index", n + 1);
        cJSON_AddNumberToObject(state_obj, "mass", mass->value[n]);
        if (rms12 && n < rms12->len) {
            cJSON_AddNumberToObject(state_obj, "rms_r12", rms12->value[n]);
        }
        if (rms13 && n < rms13->len) {
            cJSON_AddNumberToObject(state_obj, "rms_r13", rms13->value[n]);
        }
        if (rms23 && n < rms23->len) {
            cJSON_AddNumberToObject(state_obj, "rms_r23", rms23->value[n]);
        }

        for (int d = 0; d < vector->col; d++) {
            cJSON_AddItemToArray(eigenvector, cJSON_CreateNumber(vector->value[n][d]));
        }

        cJSON_AddItemToObject(state_obj, "eigenvector", eigenvector);
        cJSON_AddItemToArray(states, state_obj);
    }

    json_text = cJSON_Print(root);
    if (json_text == NULL) {
        fprintf(stderr, "Error: Cannot serialize JSON output for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    if (fputs(json_text, pf) == EOF) {
        fprintf(stderr, "Error: Failed writing JSON output to %s\n", path);
        cJSON_Delete(root);
        free(json_text);
        fclose(pf);
        return 0;
    }

    state = fclose(pf) == 0 ? 1 : 0;
    cJSON_Delete(root);
    free(json_text);

    return state;
}

int write_mol3_spectra(const argsInput_t *input, const array_t *mass, const matrix_t *vector,
    const array_t *rms12, const array_t *rms13, const array_t *rms23, double threshold, int len)
{
    if (input == NULL || mass == NULL || vector == NULL || len <= 0) {
        fprintf(stderr, "Error: Invalid input parameters to write_mol3_spectra()\n");
        return 0;
    }

    FILE *pf;
    cJSON *root = NULL;
    cJSON *states = NULL;
    char *json_text = NULL;
    int state = 0;

    char path[267];
    sprintf(path, "%s%s", input->project, ".state.json");
    pf = fopen(path, "w");

    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    root = cJSON_CreateObject();
    if (root == NULL) {
        fprintf(stderr, "Error: Cannot allocate JSON root for %s\n", path);
        fclose(pf);
        return 0;
    }

    cJSON_AddNumberToObject(root, "threshold", threshold);
    states = cJSON_AddArrayToObject(root, "states");
    if (states == NULL) {
        fprintf(stderr, "Error: Cannot allocate states array for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    for (int n = 0; n < len; n++) {
        cJSON *state_obj = cJSON_CreateObject();
        cJSON *eigenvector = cJSON_CreateArray();

        if (state_obj == NULL || eigenvector == NULL) {
            cJSON_Delete(eigenvector);
            cJSON_Delete(state_obj);
            fprintf(stderr, "Error: Cannot allocate state JSON for %s\n", path);
            cJSON_Delete(root);
            fclose(pf);
            return 0;
        }

        cJSON_AddNumberToObject(state_obj, "index", n + 1);
        cJSON_AddNumberToObject(state_obj, "mass", mass->value[n]);
        cJSON_AddNumberToObject(state_obj, "ebind", mass->value[n] - threshold);
        if (rms12 && n < rms12->len) {
            cJSON_AddNumberToObject(state_obj, "rms_r12", rms12->value[n]);
        }
        if (rms13 && n < rms13->len) {
            cJSON_AddNumberToObject(state_obj, "rms_r13", rms13->value[n]);
        }
        if (rms23 && n < rms23->len) {
            cJSON_AddNumberToObject(state_obj, "rms_r23", rms23->value[n]);
        }

        for (int d = 0; d < vector->col; d++) {
            cJSON_AddItemToArray(eigenvector, cJSON_CreateNumber(vector->value[n][d]));
        }

        cJSON_AddItemToObject(state_obj, "eigenvector", eigenvector);
        cJSON_AddItemToArray(states, state_obj);
    }

    json_text = cJSON_Print(root);
    if (json_text == NULL) {
        fprintf(stderr, "Error: Cannot serialize JSON output for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    if (fputs(json_text, pf) == EOF) {
        fprintf(stderr, "Error: Failed writing JSON output to %s\n", path);
        cJSON_Delete(root);
        free(json_text);
        fclose(pf);
        return 0;
    }

    state = fclose(pf) == 0 ? 1 : 0;
    cJSON_Delete(root);
    free(json_text);

    return state;
}

int write_csm_spectra(const argsInput_t *input, const carray_t *eval,
    const cmatrix_t *evec, double threshold)
{
    FILE *pf;
    cJSON *root = NULL;
    cJSON *states = NULL;
    char *json_text = NULL;
    int state = 0;
    int n, d, ncol;
    char path[267];
    double *re = NULL;
    double *im = NULL;

    if (input == NULL || eval == NULL || eval->value == NULL
        || evec == NULL || evec->value == NULL || eval->len <= 0) {
        fprintf(stderr, "Error: Invalid input parameters to write_csm_spectra()\n");
        return 0;
    }

    sprintf(path, "%s%s", input->project, ".state.json");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    root = cJSON_CreateObject();
    if (root == NULL) {
        fprintf(stderr, "Error: Cannot allocate JSON root for %s\n", path);
        fclose(pf);
        return 0;
    }

    cJSON_AddNumberToObject(root, "theta", input->theta);
    cJSON_AddNumberToObject(root, "threshold", threshold);
    states = cJSON_AddArrayToObject(root, "states");
    if (states == NULL) {
        fprintf(stderr, "Error: Cannot allocate states array for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    ncol = evec->col;
    if (ncol > 0) {
        re = (double *)malloc((size_t)ncol * sizeof(double));
        im = (double *)malloc((size_t)ncol * sizeof(double));
        if (re == NULL || im == NULL) {
            fprintf(stderr, "Error: Cannot allocate coefficient buffers for %s\n", path);
            free(re);
            free(im);
            cJSON_Delete(root);
            fclose(pf);
            return 0;
        }
    }

    for (n = 0; n < eval->len; n++) {
        cJSON *state_obj = cJSON_CreateObject();
        cJSON *coeff_re = NULL;
        cJSON *coeff_im = NULL;
        double mass = creal(eval->value[n]);
        double mass_im = cimag(eval->value[n]);

        if (state_obj == NULL) {
            fprintf(stderr, "Error: Cannot allocate state JSON for %s\n", path);
            free(re);
            free(im);
            cJSON_Delete(root);
            fclose(pf);
            return 0;
        }

        for (d = 0; d < ncol; d++) {
            re[d] = creal(evec->value[n][d]);
            im[d] = cimag(evec->value[n][d]);
        }
        if (ncol > 0) {
            coeff_re = cJSON_CreateDoubleArray(re, ncol);
            coeff_im = cJSON_CreateDoubleArray(im, ncol);
        }
        else {
            coeff_re = cJSON_CreateArray();
            coeff_im = cJSON_CreateArray();
        }
        if (coeff_re == NULL || coeff_im == NULL) {
            cJSON_Delete(coeff_re);
            cJSON_Delete(coeff_im);
            cJSON_Delete(state_obj);
            fprintf(stderr, "Error: Cannot allocate coefficient JSON for %s\n", path);
            free(re);
            free(im);
            cJSON_Delete(root);
            fclose(pf);
            return 0;
        }

        cJSON_AddNumberToObject(state_obj, "index", n + 1);
        cJSON_AddNumberToObject(state_obj, "mass", mass);
        cJSON_AddNumberToObject(state_obj, "mass_im", mass_im);
        cJSON_AddNumberToObject(state_obj, "ebind", mass - threshold);
        cJSON_AddNumberToObject(state_obj, "ebind_im", mass_im);
        cJSON_AddNumberToObject(state_obj, "width", -2.0 * mass_im);
        cJSON_AddItemToObject(state_obj, "coeff_re", coeff_re);
        cJSON_AddItemToObject(state_obj, "coeff_im", coeff_im);
        cJSON_AddItemToArray(states, state_obj);
    }

    json_text = cJSON_Print(root);
    if (json_text == NULL) {
        fprintf(stderr, "Error: Cannot serialize JSON output for %s\n", path);
        free(re);
        free(im);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }
    if (fputs(json_text, pf) == EOF) {
        fprintf(stderr, "Error: Failed writing JSON output to %s\n", path);
        free(re);
        free(im);
        cJSON_Delete(root);
        free(json_text);
        fclose(pf);
        return 0;
    }

    state = fclose(pf) == 0 ? 1 : 0;
    free(re);
    free(im);
    cJSON_Delete(root);
    free(json_text);
    return state;
}

int write_bag_spectra(const argsInput_t *input, const bag_mit_t *state, int nstate, const char *order, const qmc_matter_t *matter)
{
    if (input == NULL || state == NULL || nstate < 1) {
        fprintf(stderr, "Error: Invalid input parameters to write_bag_spectra()\n");
        return 0;
    }

    FILE *pf;
    cJSON *root;
    cJSON *states;
    char *json_text;
    char path[267];
    int ok;

    sprintf(path, "%s%s", input->project, ".state.json");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    root = cJSON_CreateObject();
    if (root == NULL) {
        fprintf(stderr, "Error: Cannot allocate JSON root for %s\n", path);
        fclose(pf);
        return 0;
    }
    if (order != NULL && order[0] != '\0') cJSON_AddStringToObject(root, "configuration", order);

    states = cJSON_AddArrayToObject(root, "states");
    if (states == NULL) {
        fprintf(stderr, "Error: Cannot allocate states array for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }

    for (int n = 0; n < nstate; n++) {
        cJSON *obj = cJSON_CreateObject();
        cJSON *xarr = cJSON_CreateArray();
        cJSON *evec = cJSON_CreateArray();

        if (obj == NULL || xarr == NULL || evec == NULL) {
            cJSON_Delete(evec);
            cJSON_Delete(xarr);
            cJSON_Delete(obj);
            fprintf(stderr, "Error: Cannot allocate state JSON for %s\n", path);
            cJSON_Delete(root);
            fclose(pf);
            return 0;
        }

        cJSON_AddNumberToObject(obj, "index", n + 1);
        if (isfinite(state[n].st)) cJSON_AddNumberToObject(obj, "st", state[n].st);
        cJSON_AddNumberToObject(obj, "mass", state[n].mass);
        cJSON_AddNumberToObject(obj, "R", state[n].R);
        for (int f = 0; f < 4; f++) cJSON_AddItemToArray(xarr, cJSON_CreateNumber(state[n].x[f]));
        cJSON_AddItemToObject(obj, "x", xarr);

        for (int a = 0; a < state[n].nvec; a++) {
            cJSON *comp = cJSON_CreateObject();
            int cid = state[n].color_id[a];
            const cmi_spin_t *ch = &state[n].spin_ch[a];

            if (comp == NULL) {
                cJSON_Delete(evec);
                cJSON_Delete(obj);
                fprintf(stderr, "Error: Cannot allocate eigenvector JSON for %s\n", path);
                cJSON_Delete(root);
                fclose(pf);
                return 0;
            }
            if (input->basis == BASIS_CMI && cid >= CMI_COLOR_MESON && cid <= CMI_COLOR_HEXA11) {
                cJSON_AddStringToObject(comp, "color", cmicolor_type_str[cid]);
                cJSON_AddNumberToObject(comp, "s12", ch->s12);
                cJSON_AddNumberToObject(comp, "s34", ch->s34);
                cJSON_AddNumberToObject(comp, "s123", ch->s123);
                cJSON_AddNumberToObject(comp, "s45", ch->s45);
                cJSON_AddNumberToObject(comp, "s456", ch->s456);
                cJSON_AddNumberToObject(comp, "st", ch->st);
                cJSON_AddNumberToObject(comp, "st3", ch->st3);
            }
            cJSON_AddNumberToObject(comp, "c", state[n].coeff[a]);
            cJSON_AddItemToArray(evec, comp);
        }
        cJSON_AddItemToObject(obj, "eigenvector", evec);
        cJSON_AddItemToArray(states, obj);
    }

    if (matter != NULL) {
        cJSON_AddNumberToObject(root, "sigma", matter->field.sigma);
        cJSON_AddNumberToObject(root, "omega", matter->field.omega);
        cJSON_AddNumberToObject(root, "B", matter->field.B);
        cJSON_AddNumberToObject(root, "mn_star", matter->field.mn_star);
        cJSON_AddNumberToObject(root, "m_free", matter->m_free);
        cJSON_AddNumberToObject(root, "m_nucleon", matter->m_nucleon);
        cJSON_AddNumberToObject(root, "R_nucleon", matter->R_nucleon);
        cJSON_AddNumberToObject(root, "rho_s", matter->rho_s);
        cJSON_AddNumberToObject(root, "mu", matter->mu);
        cJSON_AddNumberToObject(root, "eps", matter->eps);
        cJSON_AddNumberToObject(root, "press", matter->press);
        cJSON_AddNumberToObject(root, "ebind", matter->ebind);
    }

    json_text = cJSON_Print(root);
    if (json_text == NULL) {
        fprintf(stderr, "Error: Cannot serialize JSON output for %s\n", path);
        cJSON_Delete(root);
        fclose(pf);
        return 0;
    }
    ok = (fputs(json_text, pf) != EOF);
    if (!ok) fprintf(stderr, "Error: Failed writing JSON output to %s\n", path);

    cJSON_Delete(root);
    free(json_text);
    if (fclose(pf) != 0) return 0;
    return ok ? 1 : 0;
}

int write_meson_wfn(const argsInput_t *input, const matrix_t *vector, const matrix_t *overlap)
{
    if (input == NULL || vector == NULL || overlap == NULL || overlap->value == NULL
        || overlap->row != vector->col || overlap->col != vector->col) {
        fprintf(stderr, "Error: Invalid input parameters to write_meson_wfn()\n");
        return 0;
    }

    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    int nstate = vector->row;
    int state = 1;

    if (input->rmax > rmax) {
        rmax = input->rmax;
    }

    for (int n = 0; n < nstate; n++) {
        FILE *pf;
        char path[275];
        double nrm;
        double normalized;
        int L = (int)input->L;
        int nmax = input->nmax;

        sprintf(path, "%s.wfn.%d.dat", input->project, n + 1);
        pf = fopen(path, "w");
        if (pf == NULL) {
            fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
            state = 0;
            continue;
        }

        nrm = matrix_expect(vector, n, overlap);
        normalized = (nrm > 1e-16) ? sqrt(1.0 / nrm) : 1.0;
        fprintf(pf, "# r[fm]    R(r)[fm^(-3/2)]    u(r)=rR(r)[fm^(-1/2)]    r^2|R(r)|^2[fm^(-1)]\n");

        for (double r = rmin; r <= rmax; r += dr) {
            double wfn = 0.0;
            if (input->basis == BASIS_GEM) {
                wfn = get_gem_channel_wfn(L, nmax, input->rmax, input->rmin, vector->value[n], r);
            }
            else if (input->basis == BASIS_SHO) {
                wfn = get_sho_channel_wfn(L, nmax, input->beta, vector->value[n], r);
            }
            wfn *= normalized;
            double uwfn = r * wfn;
            double density = r * r * wfn * wfn;
            fprintf(pf, "%.8f    %.8e    %.8e    %.8e\n", r, wfn, uwfn, density);
        }

        if (fclose(pf) != 0) {
            fprintf(stderr, "Error: Failed to close file %s\n", path);
            state = 0;
        }
    }

    return state;
}

int write_mol2_wfn(const argsInput_t *input, const matrix_t *vector, const matrix_t *overlap)
{
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    int Lch[MOL2_CHMAX];
    double Sch[MOL2_CHMAX];
    int nch;
    int nstate;
    int nmax;
    int state = 1;
    int n;

    if (input == NULL || vector == NULL || overlap == NULL || overlap->value == NULL
        || overlap->row != vector->col || overlap->col != vector->col) {
        fprintf(stderr, "Error: Invalid input parameters to write_mol2_wfn()\n");
        return 0;
    }

    nch = mol2_build_channels(input, Lch, Sch, MOL2_CHMAX);
    nmax = input->nmax;
    nstate = vector->row;
    if (nch < 1 || nmax < 1 || vector->col < nch * nmax) {
        fprintf(stderr, "Error: write_mol2_wfn needs nch * nmax coefficients per state.\n");
        return 0;
    }
    if (input->rmax > rmax) {
        rmax = input->rmax;
    }

    for (n = 0; n < nstate; n++) {
        FILE *pf;
        char path[275];
        int a;
        double nrm;
        double normalized;

        sprintf(path, "%s.wfn.%d.dat", input->project, n + 1);
        pf = fopen(path, "w");
        if (pf == NULL) {
            fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
            state = 0;
            continue;
        }

        nrm = matrix_expect(vector, n, overlap);
        normalized = (nrm > 1e-16) ? sqrt(1.0 / nrm) : 1.0;
        fprintf(pf, "# r[fm]");
        for (a = 0; a < nch; a++) {
            fprintf(pf, "    R%d[L=%d,S=%.1f,fm^(-3/2)]", a, Lch[a], Sch[a]);
        }
        fprintf(pf, "    r^2 sum_a |R_a|^2 [fm^(-1)]\n");
        for (double r = rmin; r <= rmax; r += dr) {
            double density = 0.0;
            fprintf(pf, "%.8f", r);
            for (a = 0; a < nch; a++) {
                double wfn = get_gem_channel_wfn(Lch[a], nmax, input->rmax, input->rmin,
                    &vector->value[n][a * nmax], r);
                wfn *= normalized;
                density += r * r * wfn * wfn;
                fprintf(pf, "    %.8e", wfn);
            }
            fprintf(pf, "    %.8e\n", density);
        }

        if (fclose(pf) != 0) {
            fprintf(stderr, "Error: Failed to close file %s\n", path);
            state = 0;
        }
    }

    return state;
}

int write_meson_gi_pot(const argsInput_t *input, const argsGIModel_t *args_model, argsGIModelDy_t *args_dynmc)
{
    if (input == NULL || args_model == NULL || args_dynmc == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_meson_pot()\n");
        return 0;
    }

    /* prepare variables */
    int f1 = input->f1, f2 = input->f2;
    double s1 = 0.5, s2 = 0.5;
    double S = input->S, L = input->L, J = input->J;
    double m1 = getmq(f1, args_model);
    double m2 = getmq(f2, args_model);
    double sigmaij = sigma_ij(m1, m2, args_model->sigma_0, args_model->s);
    args_dynmc->mi = m1;
    args_dynmc->mj = m2;
    args_dynmc->Cij = -4.0 / 3.0;
    args_dynmc->OCent = operator_center_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OSdS = operator_sdots_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OLSi = operator_ldotsi_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OLSj = operator_ldotsj_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OTens = operator_tensor_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->Sigij = sigmaij;
    sigma_k_ij(sigmaij, args_dynmc->Sigkij);

    FILE *pf;
    char path[264];
    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    double fm = 5.06773093854369882649;
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    gi_pot_ctx_t ctx = { args_model, args_dynmc };
    for (double r = rmin; r <= rmax; r += dr) {
        double rGeV = r * fm; /* convert fm to GeV^-1 */
        double potential = GIVconf(rGeV, &ctx)
            + GIVcoul(rGeV, &ctx)
            + GIVcont(rGeV, &ctx)
            + GIVsovi(rGeV, &ctx)
            + GIVsovj(rGeV, &ctx)
            + GIVsovij(rGeV, &ctx)
            + GIVsosi(rGeV, &ctx)
            + GIVsosj(rGeV, &ctx)
            + GIVtens(rGeV, &ctx);

        fprintf(pf, "%.8f    %.8e\n", r, potential);
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_meson_nr_pot(const argsInput_t *input, const argsNRModel_t *args_model, argsNRModelDy_t *args_dynmc)
{
    if (input == NULL || args_model == NULL || args_dynmc == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_meson_nr_pot()\n");
        return 0;
    }

    int f1 = input->f1, f2 = input->f2;
    double s1 = 0.5, s2 = 0.5;
    double S = input->S, L = input->L, J = input->J;
    args_dynmc->mi = getmq(f1, args_model);
    args_dynmc->mj = getmq(f2, args_model);
    args_dynmc->Cij = -4.0 / 3.0;
    args_dynmc->OCent = operator_center_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OSdS = operator_sdots_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OLSi = operator_ldotsi_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OLSj = operator_ldotsj_sl(s1, s2, S, L, s1, s2, S, L, J);
    args_dynmc->OTens = operator_tensor_sl(s1, s2, S, L, s1, s2, S, L, J);

    FILE *pf;
    char path[264];
    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    double fm = 5.06773093854369882649;
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    nr_pot_ctx_t ctx = { args_model, args_dynmc };
    for (double r = rmin; r <= rmax; r += dr) {
        double rGeV = r * fm;
        double potential = NRVconf(rGeV, &ctx)
            + NRVcoul(rGeV, &ctx)
            + NRVcont(rGeV, &ctx)
            + NRVsov(rGeV, &ctx)
            + NRVsos(rGeV, &ctx)
            + NRVtens(rGeV, &ctx);

        fprintf(pf, "%.8f    %.8e\n", r, potential);
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_baryon_gi_pot(const argsInput_t *input, const argsGIModel_t *args_model, argsGIModelDy_t *args_dynmc)
{
    if (input == NULL || args_model == NULL || args_dynmc == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_baryon_pot()\n");
        return 0;
    }

    FILE *pf;
    char path[264];
    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    double fm = 5.06773093854369882649;
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    gi_pot_ctx_t ctx = { args_model, args_dynmc };
    args_dynmc->Cij = -2.0 / 3.0;
    args_dynmc->OCent = 1.0;
    args_dynmc->OSdS = 0.0;
    args_dynmc->OLSi = 0.0;
    args_dynmc->OLSj = 0.0;
    args_dynmc->OTens = 0.0;
    args_dynmc->system = SYSTEM_BARYON;

    fprintf(pf, "# r[fm]    V12[GeV]    V13[GeV]    V23[GeV]    Vsum[GeV]  (central GI, colour -2/3)\n");
    for (double r = rmin; r <= rmax; r += dr) {
        double rGeV = r * fm;
        double Vpair[3];
        int flav[3][2] = {{input->f1, input->f2}, {input->f3, input->f1}, {input->f2, input->f3}};
        for (int p = 0; p < 3; p++) {
            double mi = getmq(flav[p][0], args_model);
            double mj = getmq(flav[p][1], args_model);
            args_dynmc->mi = mi;
            args_dynmc->mj = mj;
            args_dynmc->Sigij = sigma_ij(mi, mj, args_model->sigma_0, args_model->s);
            sigma_k_ij(args_dynmc->Sigij, args_dynmc->Sigkij);
            Vpair[p] = GIVconf(rGeV, &ctx) + GIVcoul(rGeV, &ctx);
        }
        fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n",
            r, Vpair[0], Vpair[1], Vpair[2], Vpair[0] + Vpair[1] + Vpair[2]);
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_mol2_obe_pot(const argsInput_t *input, const argsOBEModel_t *args_model)
{
    if (args_model == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_obe_pot()\n");
        return 0;
    }

    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    
    FILE *pf;
    char path[264];
    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    fprintf(pf, "# r[fm]    Vc[GeV]    Vss[GeV]    Vt[GeV]    V[GeV]\n");
    for (double r = rmin; r <= rmax; r += dr) {
        double vc, vss, vt;
        obe_radial(args_model, r * GEMSTORE_FM, &vc, &vss, &vt);
        fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, vc, vss, vt, vc + vss + vt);
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_mol2_ykw_pot(const argsInput_t *input, const argsYKWModel_t *args_model)
{
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    FILE *pf;
    char path[264];

    if (args_model == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_ykw_pot()\n");
        return 0;
    }

    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    fprintf(pf, "# r[fm]    Vc[GeV]    Vss[GeV]    Vt[GeV]    V[GeV]\n");
    fprintf(pf, "# Vss is the coefficient of sigma1·sigma2. Vt is 0.\n");

    argsYKWModelDy_t dyn = {0};
    ykw_pot_ctx_t ctx;
    dyn.OCent = 1.0;
    dyn.OSdS = 1.0;
    ctx.model = args_model;
    ctx.dyn = &dyn;
    for (double r = rmin; r <= rmax; r += dr) {
        double rg = r * GEMSTORE_FM;
        double vc = YKWVc(rg, &ctx);
        double vss = YKWVss(rg, &ctx);

        fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, vc, vss, 0.0, vc + vss);
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_mol2_eft_pot(const argsInput_t *input, const argsEFTModel_t *args_model)
{
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    FILE *pf;
    char path[264];

    if (args_model == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_eft_pot()\n");
        return 0;
    }

    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    fprintf(pf, "# r[fm]    Vc[GeV]    Vss[GeV]    Vt[GeV]    V[GeV]\n");
    fprintf(pf, "# V = -Ca exp(-(r/Rc)^2), Ca = %.6f MeV, Rc = %.6f fm. Vss = Vt = 0.\n",
        args_model->Ca, args_model->Rc);

    argsEFTModelDy_t dyn = {0};
    eft_pot_ctx_t ctx;
    dyn.OCent = 1.0;
    ctx.model = args_model;
    ctx.dyn = &dyn;
    for (double r = rmin; r <= rmax; r += dr) {
        double vc = EFTVc(r * GEMSTORE_FM, &ctx);

        fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, vc, 0.0, 0.0, vc);
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_mol2_hal_pot(const argsInput_t *input, const argsHALModel_t *args_model)
{
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    FILE *pf;
    char path[264];

    if (args_model == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_hal_pot()\n");
        return 0;
    }

    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    fprintf(pf, "# r[fm]    V0[GeV]    Vsig[GeV]    VT[GeV]    V1S0[GeV]\n");
    fprintf(pf, "# V = V0 + Vsig (sigma1·sigma2) + VT S12. V1S0 = V0 - 3 Vsig.\n");
    for (double r = rmin; r <= rmax; r += dr) {
        double v0 = 0.0;
        double vs = 0.0;
        double vt = 0.0;
        argsHALModelDy_t dyn = {0};
        hal_pot_ctx_t ctx;

        dyn.OCent = 1.0;
        dyn.OSdS = 1.0;
        dyn.OTens = 1.0;
        ctx.model = args_model;
        ctx.dyn = &dyn;
        v0 = HALVc(r * GEMSTORE_FM, &ctx);
        vs = HALVss(r * GEMSTORE_FM, &ctx);
        vt = HALVten(r * GEMSTORE_FM, &ctx);
        fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, v0, vs, vt, v0 - 3.0 * vs);
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_mol3_pot(const argsInput_t *input)
{
    static const char *pair_name[MOL3_PAIR_N] = { "12", "13", "23" };
    double rmin = 0.01;
    double rmax = 10.0;
    double dr = 0.01;
    FILE *pf;
    char path[264];
    int p;

    if (input == NULL) {
        fprintf(stderr, "Error: Invalid input parameters to write_mol3_pot()\n");
        return 0;
    }

    sprintf(path, "%s%s", input->project, ".pot.dat");
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }

    for (p = 0; p < MOL3_PAIR_N; p++) {
        fprintf(pf, "# pair %s  %s\n", pair_name[p], model_type_str[input->mol3_pairs[p].model]);
        fprintf(pf, "# r[fm]    Vc[GeV]    Vss[GeV]    Vt[GeV]    V[GeV]\n");
        if (input->mol3_pairs[p].model == MODEL_YUKAWA) {
            argsYKWModel_t model = argsYKWModel_from(input, p);
            argsYKWModelDy_t dyn = {0};
            ykw_pot_ctx_t ctx;

            dyn.OCent = 1.0;
            dyn.OSdS = 1.0;
            ctx.model = &model;
            ctx.dyn = &dyn;
            for (double r = rmin; r <= rmax; r += dr) {
                double rg = r * GEMSTORE_FM;
                double vc = YKWVc(rg, &ctx);
                double vss = YKWVss(rg, &ctx);

                fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, vc, vss, 0.0, vc + vss);
            }
        }
        else if (input->mol3_pairs[p].model == MODEL_EFTCONT) {
            argsEFTSet_t set;
            argsEFTSet_from(input, p, &set);
            fprintf(pf, "# V = -Ca exp(-(r/Rc)^2). Vss = Vt = 0.\n");
            for (int i = 0; i < set.n; i++) {
                argsEFTModelDy_t dyn = {0};
                eft_pot_ctx_t ctx;

                dyn.OCent = 1.0;
                ctx.model = &set.ch[i];
                ctx.dyn = &dyn;
                if (set.tagged) {
                    fprintf(pf, "# t_ij=%.4g  Ca = %.6f MeV  Rc = %.6f fm\n",
                        set.tij[i], set.ch[i].Ca, set.ch[i].Rc);
                }
                else {
                    fprintf(pf, "# Ca = %.6f MeV  Rc = %.6f fm\n", set.ch[i].Ca, set.ch[i].Rc);
                }
                for (double r = rmin; r <= rmax; r += dr) {
                    double vc = EFTVc(r * GEMSTORE_FM, &ctx);

                    fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, vc, 0.0, 0.0, vc);
                }
                fprintf(pf, "\n");
            }
        }
        else if (input->mol3_pairs[p].model == MODEL_HALQCD) {
            argsHALSet_t set;
            argsHALSet_from(input, p, &set);
            fprintf(pf, "# columns are V0, Vsig, VT, V1S0=V0-3 Vsig, GeV\n");
            for (int i = 0; i < set.n; i++) {
                argsHALModelDy_t dyn = {0};
                hal_pot_ctx_t ctx;

                dyn.OCent = 1.0;
                dyn.OSdS = 1.0;
                dyn.OTens = 1.0;
                ctx.model = &set.ch[i];
                ctx.dyn = &dyn;
                if (set.tagged) {
                    fprintf(pf, "# t_ij=%.4g\n", set.tij[i]);
                }
                for (double r = rmin; r <= rmax; r += dr) {
                    double v0 = HALVc(r * GEMSTORE_FM, &ctx);
                    double vs = HALVss(r * GEMSTORE_FM, &ctx);
                    double vt = HALVten(r * GEMSTORE_FM, &ctx);

                    fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, v0, vs, vt, v0 - 3.0 * vs);
                }
                fprintf(pf, "\n");
            }
        }
        else if (input->mol3_pairs[p].model == MODEL_OBESTAT) {
            argsOBEModel_t model = argsOBEModel_from(input, p);
            for (double r = rmin; r <= rmax; r += dr) {
                double vc, vss, vt;
                obe_radial(&model, r * GEMSTORE_FM, &vc, &vss, &vt);
                fprintf(pf, "%.8f    %.8e    %.8e    %.8e    %.8e\n", r, vc, vss, vt, vc + vss + vt);
            }
        }
        else {
            fprintf(stderr, "Error: write_mol3_pot does not know pair model %s.\n",
                model_type_str[input->mol3_pairs[p].model]);
            fclose(pf);
            return 0;
        }
        fprintf(pf, "\n");
    }

    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }

    return 1;
}

int write_ere(const argsInput_t *input, double mu_gev, double a0_fm, double r0_fm)
{
    char path[512];
    FILE *pf;
    int nw;

    if (input == NULL) {
        fprintf(stderr, "Error: write_scatter needs a project.\n");
        return 0;
    }
    nw = snprintf(path, sizeof path, "%s.scatter.json", input->project);
    if (nw < 0 || nw >= (int)sizeof path) {
        fprintf(stderr, "Error: scatter output path is too long.\n");
        return 0;
    }
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }
    fprintf(pf, "{\n");
    fprintf(pf, "  \"mu\": %.16g,\n", mu_gev);
    fprintf(pf, "  \"a0\": %.16g,\n", a0_fm);
    fprintf(pf, "  \"r0\": %.16g\n", r0_fm);
    fprintf(pf, "}\n");
    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }
    return 1;
}

int write_qpc(const argsInput_t *input, const qpc_result_t *result)
{
    char path[512];
    FILE *pf;
    int nw;
    int i;

    if (input == NULL || result == NULL) {
        fprintf(stderr, "Error: write_decay needs a project.\n");
        return 0;
    }
    nw = snprintf(path, sizeof path, "%s.decay.json", input->project);
    if (nw < 0 || nw >= (int)sizeof path) {
        fprintf(stderr, "Error: decay output path is too long.\n");
        return 0;
    }
    pf = fopen(path, "w");
    if (pf == NULL) {
        fprintf(stderr, "Error: Cannot open file %s for writing\n", path);
        return 0;
    }
    fprintf(pf, "{\n");
    fprintf(pf, "  \"open\": %d,\n", result->open);
    fprintf(pf, "  \"p\": %.16g,\n", result->p);
    fprintf(pf, "  \"EB\": %.16g,\n", result->EB);
    fprintf(pf, "  \"EC\": %.16g,\n", result->EC);
    fprintf(pf, "  \"width\": %.16g,\n", result->width);
    fprintf(pf, "  \"waves\": [\n");
    for (i = 0; i < result->nwave; i++) {
        fprintf(pf, "    {\"L\": %d, \"S\": %d, \"M\": %.16g}%s\n",
            result->wave[i].L, result->wave[i].S, result->wave[i].M,
            i + 1 < result->nwave ? "," : "");
    }
    fprintf(pf, "  ]\n");
    fprintf(pf, "}\n");
    if (fclose(pf) != 0) {
        fprintf(stderr, "Error: Failed to close file %s\n", path);
        return 0;
    }
    return 1;
}