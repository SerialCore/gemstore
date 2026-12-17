/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <gemstore/model/compute.h>
#include <gemstore/model/bagmodel.h>
#include <gemstore/model/qmcmodel.h>
#include <gemstore/model/cmeson.h>
#include <gemstore/model/cbaryon.h>
#include <gemstore/model/cmol2.h>
#include <gemstore/model/cmol3.h>
#include <gemstore/model/cscale.h>
#include <gemstore/model/ykwmodel.h>
#include <gemstore/model/eftmodel.h>
#include <gemstore/model/halmodel.h>
#include <gemstore/model/obemodel.h>
#include <gemstore/model/cscatter.h>
#include <gemstore/model/cdecay.h>

#include <gemstore/math/matrix.h>
#include <gemstore/math/interplt.h>

#include <gemstore/param/argset.h>

#include <gemstore/input.h>
#include <gemstore/types.h>
#include <gemstore/print.h>
#include <gemstore/write.h>

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

void compute_spectra_bag(const argsInput_t *input)
{
    argsBAGModel_t bag;
    qmc_matter_t matter;
    const qmc_matter_t *medium = NULL;
    bag_mit_t state[CMI_COLOR_MAX * CMI_SPIN_MAX];
    char order[7] = {0};
    int nstate = 0;

    if (input->model == MODEL_QMCSTAD || input->model == MODEL_QMCMOD) {
        argsQMCModel_t param = argsQMCModel_from(input);

        qmc_solve(input, &param, &matter, &bag);
        medium = &matter;
    }
    else bag = argsBAGModel_from(input);

    bag_compute(input, &bag, state, &nstate, order);
    if (medium != NULL) print_qmc_matter(medium);
    print_bag_spectra(state, nstate, order[0] ? order : NULL);
    write_bag_spectra(input, state, nstate, order[0] ? order : NULL, medium);
}

void compute_spectra_meson(const argsInput_t *input)
{
    int nmax = input->nmax;

    array_t eigenvalue = array_init(nmax);
    matrix_t eigenvector = matrix_init(nmax, nmax);
    matrix_t overlap = {0};
    array_t rms12 = {0};

    if (input->model == MODEL_NRSTRING || input->model == MODEL_NRSCREEN) {
        argsNRModel_t args_model = argsNRModel_from(input);
        argsNRModelDy_t args_dynmc = {0};
        args_dynmc.model = input->model;
        args_dynmc.system = input->system;

        if (input->basis == BASIS_GEM) {
            meson_nrmodel_GEM(input, &args_model, &args_dynmc, &eigenvalue, &eigenvector, &overlap, &rms12);
        }
        else if (input->basis == BASIS_SHO) {
            meson_nrmodel_SHO(input, &args_model, &args_dynmc, &eigenvalue, &eigenvector, &overlap, &rms12);
        }
        else {
            fprintf(stderr, "Error: Unsupported orbit type for meson system.\n");
            exit(1);
        }

        interpolate_divergence(rms12.value, rms12.len);
        print_meson_spectra(&eigenvalue, &eigenvector, &overlap, &rms12, 0);
        write_meson_spectra(input, &eigenvalue, &rms12, &eigenvector, eigenvalue.len);

        if (input->print_pot) {
            write_meson_nr_pot(input, &args_model, &args_dynmc);
        }
        if (input->print_wfn) {
            write_meson_wfn(input, &eigenvector, &overlap);
        }

        array_free(&eigenvalue);
        array_free(&rms12);
        matrix_free(&eigenvector);
        matrix_free(&overlap);
    }
    else if (input->model == MODEL_GISTRING || input->model == MODEL_GISCREEN) {
        argsGIModel_t args_model = argsGIModel_from(input);
        argsGIModelDy_t args_dynmc = {0};
        args_dynmc.model = input->model;
        args_dynmc.system = input->system;

        if (input->basis == BASIS_GEM) {
            meson_gimodel_GEM(input, &args_model, &args_dynmc, &eigenvalue, &eigenvector, &overlap, &rms12);
        }
        else if (input->basis == BASIS_SHO) {
            meson_gimodel_SHO(input, &args_model, &args_dynmc, &eigenvalue, &eigenvector, &overlap, &rms12);
        }
        else {
            fprintf(stderr, "Error: Unsupported orbit type for meson system.\n");
            exit(1);
        }

        interpolate_divergence(rms12.value, rms12.len);
        print_meson_spectra(&eigenvalue, &eigenvector, &overlap, &rms12, 0);
        write_meson_spectra(input, &eigenvalue, &rms12, &eigenvector, eigenvalue.len);

        if (input->print_pot) {
            write_meson_gi_pot(input, &args_model, &args_dynmc);
        }
        if (input->print_wfn) {
            write_meson_wfn(input, &eigenvector, &overlap);
        }

        array_free(&eigenvalue);
        array_free(&rms12);
        matrix_free(&eigenvector);
        matrix_free(&overlap);
    }
    else {
        fprintf(stderr, "Error: Unsupported model for meson spectra.\n");
        exit(1);
    }
}

void compute_spectra_baryon(const argsInput_t *input)
{
    array_t eigenvalue = {0};
    matrix_t eigenvector = {0};
    matrix_t overlap = {0};
    array_t rms12 = {0};
    array_t rms13 = {0};
    array_t rms23 = {0};

    if (input->model == MODEL_NRSTRING || input->model == MODEL_NRSCREEN) {
        fprintf(stderr, "Error: Non-relativistic baryon SPECTRA is not implemented.\n");
        exit(1);
    }
    else if (input->model == MODEL_GISTRING || input->model == MODEL_GISCREEN) {
        argsGIModel_t args_model = argsGIModel_from(input);
        argsGIModelDy_t args_dynmc = {0};
        args_dynmc.model = input->model;
        args_dynmc.system = input->system;

        if (input->basis != BASIS_GEM) {
            fprintf(stderr, "Error: Baryon SPECTRA currently supports GEM basis only.\n");
            exit(1);
        }
        baryon_gimodel_GEM(input, &args_model, &args_dynmc, &eigenvalue, &eigenvector, &overlap, &rms12, &rms13, &rms23);

        print_baryon_spectra(&eigenvalue, &eigenvector, &overlap, &rms12, &rms13, &rms23, 20);
        write_baryon_spectra(input, &eigenvalue, &eigenvector, &rms12, &rms13, &rms23, eigenvalue.len);

        if (input->print_pot) {
            write_baryon_gi_pot(input, &args_model, &args_dynmc);
        }

        array_free(&eigenvalue);
        array_free(&rms12);
        array_free(&rms13);
        array_free(&rms23);
        matrix_free(&eigenvector);
        matrix_free(&overlap);
    }
    else {
        fprintf(stderr, "Error: Unsupported model for baryon spectra.\n");
        exit(1);
    }
}

void compute_spectra_mol2(const argsInput_t *input)
{
    int nmax = input->nmax;
    int nch = mol2_channel_count(input);
    int ntot = nch * nmax;
    array_t eigenvalue;
    matrix_t eigenvector;
    matrix_t overlap = {0};
    array_t rms12 = {0};
    argsOBEModel_t args_model;
    argsOBEModelDy_t args_dynmc = {0};
    argsYKWModel_t ykw_model;
    argsYKWModelDy_t ykw_dyn = {0};
    argsEFTModel_t eft_model;
    argsEFTModelDy_t eft_dyn = {0};
    argsHALModel_t hal_model;
    argsHALModelDy_t hal_dyn = {0};

    if (input->model != MODEL_OBESTAT && input->model != MODEL_YUKAWA
        && input->model != MODEL_EFTCONT && input->model != MODEL_HALQCD) {
        fprintf(stderr, "Error: MOLECUL2 SPECTRA supports OBESTAT, YUKAWA, EFTCONT, and HALQCD.\n");
        exit(1);
    }
    if (input->basis != BASIS_GEM) {
        fprintf(stderr, "Error: MOLECUL2 SPECTRA currently supports GEM basis only.\n");
        exit(1);
    }
    if (input->m1 <= 0.0 || input->m2 <= 0.0) {
        fprintf(stderr, "Error: MOLECUL2 needs positive physical masses m1 and m2.\n");
        exit(1);
    }

    if (nch < 1 || ntot < 1) {
        fprintf(stderr, "Error: MOLECUL2 has no partial-wave channels for this J, L");
        if (input->type1 == input->type2 && fabs(input->m1 - input->m2) < 1e-9) {
            fprintf(stderr, " (identical-leg Fermi/Bose emptied the list)");
        }
        fprintf(stderr, ".\n");
        exit(1);
    }

    eigenvalue = array_init(ntot);
    eigenvector = matrix_init(ntot, ntot);

    if (input->model == MODEL_YUKAWA) {
        ykw_model = argsYKWModel_from(input, 0);
        mol2_yukawa_GEM(input, &ykw_model, &ykw_dyn, &eigenvalue, &eigenvector, &overlap, &rms12);
    }
    else if (input->model == MODEL_EFTCONT) {
        eft_model = argsEFTModel_from(input, 0);
        mol2_eftcont_GEM(input, &eft_model, &eft_dyn, &eigenvalue, &eigenvector, &overlap, &rms12);
    }
    else if (input->model == MODEL_HALQCD) {
        hal_model = argsHALModel_from(input, 0);
        mol2_halqcd_GEM(input, &hal_model, &hal_dyn, &eigenvalue, &eigenvector, &overlap, &rms12);
    }
    else if (input->model == MODEL_OBESTAT) {
        args_model = argsOBEModel_from(input, 0);
        mol2_obestat_GEM(input, &args_model, &args_dynmc, &eigenvalue, &eigenvector, &overlap, &rms12);
    }

    print_mol2_spectra(&eigenvalue, &eigenvector, &overlap, &rms12, input->m1 + input->m2, 0);
    write_meson_spectra(input, &eigenvalue, &rms12, &eigenvector, eigenvalue.len);

    if (input->print_pot) {
        if (input->model == MODEL_YUKAWA) {
            write_mol2_ykw_pot(input, &ykw_model);
        }
        else if (input->model == MODEL_EFTCONT) {
            write_mol2_eft_pot(input, &eft_model);
        }
        else if (input->model == MODEL_HALQCD) {
            write_mol2_hal_pot(input, &hal_model);
        }
        else if (input->model == MODEL_OBESTAT) {
            write_mol2_obe_pot(input, &args_model);
        }
    }
    if (input->print_wfn) {
        write_mol2_wfn(input, &eigenvector, &overlap);
    }

    array_free(&eigenvalue);
    array_free(&rms12);
    matrix_free(&eigenvector);
    matrix_free(&overlap);
}

void compute_spectra_mol3(const argsInput_t *input)
{
    array_t eigenvalue = {0};
    matrix_t eigenvector = {0};
    matrix_t overlap = {0};
    array_t rms12 = {0};
    array_t rms13 = {0};
    array_t rms23 = {0};
    double threshold;

    if (input->model != MODEL_HYBRID) {
        fprintf(stderr, "Error: MOLECUL3 SPECTRA supports HYBRID pair models only.\n");
        exit(1);
    }
    if (input->basis != BASIS_GEM) {
        fprintf(stderr, "Error: MOLECUL3 SPECTRA currently supports GEM basis only.\n");
        exit(1);
    }
    if (input->m1 <= 0.0 || input->m2 <= 0.0 || input->m3 <= 0.0) {
        fprintf(stderr, "Error: MOLECUL3 needs positive physical masses m1, m2, and m3.\n");
        exit(1);
    }
    if (input->nmax < 1) {
        fprintf(stderr, "Error: MOLECUL3 needs nmax >= 1.\n");
        exit(1);
    }

    threshold = input->m1 + input->m2 + input->m3;
    mol3_hybrid_GEM(input, &eigenvalue, &eigenvector, &overlap, &rms12, &rms13, &rms23, NULL);

    print_mol3_spectra(&eigenvalue, &eigenvector, &overlap, &rms12, &rms13, &rms23,
        threshold, 20);
    write_mol3_spectra(input, &eigenvalue, &eigenvector, &rms12, &rms13, &rms23,
        threshold, eigenvalue.len);

    if (input->print_pot) {
        write_mol3_pot(input);
    }

    array_free(&eigenvalue);
    array_free(&rms12);
    array_free(&rms13);
    array_free(&rms23);
    matrix_free(&eigenvector);
    matrix_free(&overlap);
}

void compute_spectra_csm(const argsInput_t *input)
{
    if (input->theta == 0.0) {
        fprintf(stderr, "Error: compute_spectra_csm is the scaled path. theta == 0 stays on the real driver.\n");
        exit(1);
    }

    if (input->system == SYSTEM_MOLECUL2) {
        int nmax = input->nmax;
        int nch = mol2_channel_count(input);
        int ntot = nch * nmax;
        csm_spectrum_t spec = {0};
        matrix_t cover = {0};
        argsOBEModel_t args_model;
        argsYKWModel_t ykw_model;
        argsEFTModel_t eft_model;

        if (input->model != MODEL_OBESTAT && input->model != MODEL_YUKAWA
            && input->model != MODEL_EFTCONT && input->model != MODEL_HALQCD) {
            fprintf(stderr, "Error: MOLECUL2 SPECTRA supports OBESTAT, YUKAWA, EFTCONT, and HALQCD.\n");
            exit(1);
        }
        if (input->basis != BASIS_GEM) {
            fprintf(stderr, "Error: MOLECUL2 SPECTRA currently supports GEM basis only.\n");
            exit(1);
        }
        if (input->m1 <= 0.0 || input->m2 <= 0.0) {
            fprintf(stderr, "Error: MOLECUL2 needs positive physical masses m1 and m2.\n");
            exit(1);
        }
        if (nch < 1 || ntot < 1) {
            fprintf(stderr, "Error: MOLECUL2 has no partial-wave channels for this J, L");
            if (input->type1 == input->type2 && fabs(input->m1 - input->m2) < 1e-9) {
                fprintf(stderr, " (identical-leg Fermi/Bose emptied the list)");
            }
            fprintf(stderr, ".\n");
            exit(1);
        }

        mol2_csm_GEM(input, &spec, &cover);
        print_csm_spectra("TWO-BODY MOLECULE COMPLEX SCALING", input->theta,
            &spec.eval, &spec.evec, &cover, input->m1 + input->m2, 0);
        write_csm_spectra(input, &spec.eval, &spec.evec, input->m1 + input->m2);
        if (input->print_pot) {
            if (input->model == MODEL_YUKAWA) {
                ykw_model = argsYKWModel_from(input, 0);
                write_mol2_ykw_pot(input, &ykw_model);
            }
            else if (input->model == MODEL_EFTCONT) {
                eft_model = argsEFTModel_from(input, 0);
                write_mol2_eft_pot(input, &eft_model);
            }
            else if (input->model == MODEL_OBESTAT) {
                args_model = argsOBEModel_from(input, 0);
                write_mol2_obe_pot(input, &args_model);
            }
        }
        if (spec.eval.value != NULL) carray_free(&spec.eval);
        if (spec.evec.value != NULL) cmatrix_free(&spec.evec);
        if (cover.value != NULL) matrix_free(&cover);
    }
    else if (input->system == SYSTEM_MOLECUL3) {
        csm_spectrum_t spec = {0};
        matrix_t overlap = {0};
        double threshold;

        if (input->model != MODEL_HYBRID) {
            fprintf(stderr, "Error: MOLECUL3 SPECTRA supports HYBRID pair models only.\n");
            exit(1);
        }
        if (input->basis != BASIS_GEM) {
            fprintf(stderr, "Error: MOLECUL3 SPECTRA currently supports GEM basis only.\n");
            exit(1);
        }
        if (input->m1 <= 0.0 || input->m2 <= 0.0 || input->m3 <= 0.0) {
            fprintf(stderr, "Error: MOLECUL3 needs positive physical masses m1, m2, and m3.\n");
            exit(1);
        }
        if (input->nmax < 1) {
            fprintf(stderr, "Error: MOLECUL3 needs nmax >= 1.\n");
            exit(1);
        }

        threshold = input->m1 + input->m2 + input->m3;
        mol3_hybrid_GEM(input, NULL, NULL, &overlap, NULL, NULL, NULL, &spec);
        print_csm_spectra("THREE-BODY MOLECULE COMPLEX SCALING", input->theta,
            &spec.eval, &spec.evec, &overlap, threshold, 20);
        write_csm_spectra(input, &spec.eval, &spec.evec, threshold);
        if (input->print_pot) {
            write_mol3_pot(input);
        }
        if (spec.eval.value != NULL) carray_free(&spec.eval);
        if (spec.evec.value != NULL) cmatrix_free(&spec.evec);
        if (overlap.value != NULL) matrix_free(&overlap);
    }
    else {
        fprintf(stderr, "Error: complex scaling is available for MOLECUL2 and MOLECUL3 spectra.\n");
        exit(1);
    }
}

void compute_scatter(const argsInput_t *input)
{
    double mu;
    double a0;
    double r0;

    scatter_ere_mol2(input, &mu, &a0, &r0);
    print_ere(mu, a0, r0);
    write_ere(input, mu, a0, r0);
}

void compute_qpc(const argsInput_t *input)
{
    qpc_result_t result;

    decay_qpc_meson(input, &result);
    print_qpc(&result);
    write_qpc(input, &result);
}
