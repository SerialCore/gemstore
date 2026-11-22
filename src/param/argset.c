/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <gemstore/param/argset.h>

#include <gemstore/types.h>
#include <gemstore/parse.h>
#include <gemstore/model/obemodel.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

const argsGIModel_t argsGIString_meson = {
    .mn = 0.220,
    .ms = 0.419,
    .mc = 1.628,
    .mb = 4.977,
    .b = 0.18,
    .c = -0.253,
    .sigma_0 = 1.8,
    .s = 1.55,
    .epsilon_cont = -0.168,
    .epsilon_sov = -0.035,
    .epsilon_sos = 0.055,
    .epsilon_tens = 0.025
};

const argsGIModel_t argsGIString_baryon = {
    .mn = 0.220,
    .ms = 0.419,
    .mc = 1.628,
    .mb = 4.977,
    .b = 0.141,
    .c = -0.204,
    .sigma_0 = 1.889,
    .s = 1.422,
    .epsilon_cont = -0.156,
    .epsilon_tens = 0.379,
    .epsilon_sov = 0.006,
    .epsilon_sos = 0.449
};

const argsGIModel_t argsGIScreen_meson = {
    .mn = 0.4560806209112,
    .ms = 0.6173440068792,
    .mc = 1.805387067165,
    .mb = 5.151269542382,
    .b = 0.2522010221331,
    .mu = 0.1345502083599,
    .c = -0.6482214863381,
    .sigma_0 = 1.770545357386,
    .s = 1.146340880694,
    .epsilon_cont = -0.3199525941084,
    .epsilon_sov = -0.3428467195716,
    .epsilon_sos = 0.9999999905835,
    .epsilon_tens = -0.5000469699086,
};

const argsGIModel_t argsGIScreen_bbbar = {
    .mn = 0.4560806209112,
    .ms = 0.6173440068792,
    .mc = 1.805387067165,
    .mb = 5.151269542382,
    .b = 0.2469561138537,
    .mu = 0.1221612749279,
    .c = -0.6482214863381,
    .sigma_0 = 1.770545357386,
    .s = 1.146340880694,
    .epsilon_cont = -0.4982927251991,
    .epsilon_sov = -0.1461227889302,
    .epsilon_sos = -0.5018806829405,
    .epsilon_tens = -0.8456374804674,
};

const argsGIModel_t argsGIScreen_bcbar = {
    .mn = 0.4560806209112,
    .ms = 0.6173440068792,
    .mc = 1.805387067165,
    .mb = 5.151269542382,
    .b = 0.2549474924,
    .mu = 0.13561,
    .c = -0.6482214863381,
    .sigma_0 = 1.770545357386,
    .s = 1.146340880694,
    .epsilon_cont = -0.4993633033,
    .epsilon_sov = -0.3428460826,
    .epsilon_sos = 0.7914990349,
    .epsilon_tens = -0.500062988,
};

const argsGIModel_t argsGIScreen_bsbar = {
    .mn = 0.4560806209112,
    .ms = 0.6173440068792,
    .mc = 1.805387067165,
    .mb = 5.151269542382,
    .b = 0.2594958766,
    .mu = 0.15600,
    .c = -0.6482214863381,
    .sigma_0 = 1.770545357386,
    .s = 1.146340880694,
    .epsilon_cont = -0.3202159303,
    .epsilon_sov = -0.2947420493,
    .epsilon_sos = -0.1691792532,
    .epsilon_tens = -0.9995011891,
};

const argsGIModel_t argsGIScreen_ccbar = {
    .mn = 0.4560806209112,
    .ms = 0.6173440068792,
    .mc = 1.805387067165,
    .mb = 5.151269542382,
    .b = 0.256309879544,
    .mu = 0.1440535603044,
    .c = -0.6482214863381,
    .sigma_0 = 1.770545357386,
    .s = 1.146340880694,
    .epsilon_cont = -0.3585942884847,
    .epsilon_sov = -0.4985927372035,
    .epsilon_sos = 0.9999999949382,
    .epsilon_tens = -0.4999999166133,
};

const argsGIModel_t argsGIScreen_csbar = {
    .mn = 0.4560806209112,
    .ms = 0.6173440068792,
    .mc = 1.805387067165,
    .mb = 5.151269542382,
    .b = 0.2575524695,
    .mu = 0.16255,
    .c = -0.6482214863381,
    .sigma_0 = 1.770545357386,
    .s = 1.146340880694,
    .epsilon_cont = -0.2795867762,
    .epsilon_sov = -0.4999906411,
    .epsilon_sos = 0.9999999437,
    .epsilon_tens = -0.5000014157,
};

const argsNRModel_t argsNRString_meson = {
    .mn = 0.606,
    .ms = 0.780,
    .mc = 1.984,
    .mb = 5.368,
    .b = 0.2312,
    .c = -1.1711,
    .alpha_s = 0.3930,
    .sigma = 1.842
};

const argsNRModel_t argsNRScreen_meson = {
    .mn = 0.606,
    .ms = 0.780,
    .mc = 1.984,
    .mb = 5.368,
    .b = 0.2312,
    .mu = 0.0690,
    .c = -1.1711,
    .alpha_s = 0.3930,
    .sigma = 1.842
};

const argsQMCModel_t argsQMCSTAD_default = {
    .mn = 0.000,
    .ms = 0.279,
    .mc = 1.641,
    .mb = 5.093,
    .B = 0.000442051,
    .Z = 1.83,
    .m_sigma = 0.550,
    .m_omega = 0.7825,
    .m_rho = 0.7753,
    .g_sigma = 0.0,
    .g_omega = 0.0,
    .g_rho = 0.0,
    .lambda3 = 0.0
};

const argsBAGModel_t argsBAGMIT_default = {
    .mn = 0.000,
    .ms = 0.279,
    .mc = 1.641,
    .mb = 5.093,
    .Bcs = -0.0246,
    .Bbs = -0.0319,
    .Bcc = -0.0772,
    .Bbc = -0.1013,
    .Bbb = -0.1279,
    .B = 0.000442051,
    .Z = 1.83
};

const argsYKWModel_t argsYUKAWA_MT13 = {
    .nterm = 3,
    .term[0].V = 1438.72,
    .term[0].mu = 3.11,
    .term[0].wigner = 1.0,
    .term[0].bartlett = 0.0,
    .term[1].V = -0.5 * (626.885 + 513.968),
    .term[1].mu = 1.55,
    .term[1].wigner = 1.0,
    .term[1].bartlett = 0.0,
    .term[2].V = -0.5 * (626.885 - 513.968),
    .term[2].mu = 1.55,
    .term[2].wigner = 0.0,
    .term[2].bartlett = 1.0,
};

argsGIModel_t argsGIModel_from(const argsInput_t *input)
{
    argsGIModel_t args_model = {0};

    if (input->param == PARAM_GISTRING_MESON) args_model = argsGIString_meson;
    else if (input->param == PARAM_GISTRING_BARYON) args_model = argsGIString_baryon;
    else if (input->param == PARAM_GISCREEN_MESON) args_model = argsGIScreen_meson;
    else if (input->param == PARAM_GISCREEN_BBBAR) args_model = argsGIScreen_bbbar;
    else if (input->param == PARAM_GISCREEN_BCBAR) args_model = argsGIScreen_bcbar;
    else if (input->param == PARAM_GISCREEN_BSBAR) args_model = argsGIScreen_bsbar;
    else if (input->param == PARAM_GISCREEN_CCBAR) args_model = argsGIScreen_ccbar;
    else if (input->param == PARAM_GISCREEN_CSBAR) args_model = argsGIScreen_csbar;
    else if (input->param == PARAM_GISTRING_CUSTOM || input->param == PARAM_GISCREEN_CUSTOM) {
        parse_param_GI(input->param_file, &args_model);
    }

    return args_model;
}

argsNRModel_t argsNRModel_from(const argsInput_t *input)
{
    argsNRModel_t args_model = {0};

    if (input->param == PARAM_NRSTRING_MESON) args_model = argsNRString_meson;
    else if (input->param == PARAM_NRSCREEN_MESON) args_model = argsNRScreen_meson;
    else if (input->param == PARAM_NRSTRING_CUSTOM || input->param == PARAM_NRSCREEN_CUSTOM) {
        parse_param_NR(input->param_file, &args_model);
    }

    return args_model;
}

argsBAGModel_t argsBAGModel_from(const argsInput_t *input)
{
    argsBAGModel_t args_model = {0};

    if (input->param == PARAM_BAGMIT_DEFAULT) args_model = argsBAGMIT_default;
    else if (input->param == PARAM_BAGMIT_CUSTOM) {
        parse_param_BAG(input->param_file, &args_model);
    }

    return args_model;
}

argsQMCModel_t argsQMCModel_from(const argsInput_t *input)
{
    argsQMCModel_t args_model = {0};

    if (input->param == PARAM_QMCSTAD_DEFAULT) args_model = argsQMCSTAD_default;
    else if (input->param == PARAM_QMCSTAD_CUSTOM) {
        parse_param_QMC(input->param_file, &args_model, MODEL_QMCSTAD);
    }
    else if (input->param == PARAM_QMCMOD_CUSTOM) {
        parse_param_QMC(input->param_file, &args_model, MODEL_QMCMOD);
    }

    return args_model;
}

argsOBEModel_t argsOBEModel_from(const argsInput_t *input, int p)
{
    argsOBEModel_t args_model = {0};
    
    if (input->model == MODEL_HYBRID) {
        if (p < 0 || p >= MOL3_PAIR_N) {
            fprintf(stderr, "Error: argsOBEModel_from pair index must be 0, 1, or 2.\n");
            exit(1);
        }
        parse_param_OBESTAT(input->mol3_pairs[p].param_file, &args_model);
        if (p == 0) {
            args_model.type1 = input->type1;
            args_model.type2 = input->type2;
        }
        else if (p == 1) {
            args_model.type1 = input->type1;
            args_model.type2 = input->type3;
        }
        else {
            args_model.type1 = input->type2;
            args_model.type2 = input->type3;
        }
        return args_model;
    }

    parse_param_OBESTAT(input->param_file, &args_model);
    args_model.type1 = input->type1;
    args_model.type2 = input->type2;
    if (input->iso_I < fabs(input->iso_t1 - input->iso_t2) - 1e-8
        || input->iso_I > input->iso_t1 + input->iso_t2 + 1e-8) {
        fprintf(stderr,
            "Error: two-body OBESTAT I=%.4g is outside |t1−t2| .. t1+t2 (t=%.4g, %.4g).\n",
            input->iso_I, input->iso_t1, input->iso_t2);
        exit(1);
    }
    args_model.iso = obe_tau_dot(input->iso_t1, input->iso_t2, input->iso_I);
    return args_model;
}

argsYKWModel_t argsYKWModel_from(const argsInput_t *input, int p)
{
    argsYKWModel_t args_model = {0};
    param_type_t param;
    const char *file;

    if (input->model == MODEL_HYBRID) {
        if (p < 0 || p >= MOL3_PAIR_N) {
            fprintf(stderr, "Error: argsYKWModel_from pair index must be 0, 1, or 2.\n");
            exit(1);
        }
        param = input->mol3_pairs[p].param;
        file = input->mol3_pairs[p].param_file;
        if (param == PARAM_YUKAWA_MT13) {
            args_model = argsYUKAWA_MT13;
        }
        else if (param == PARAM_YUKAWA_CUSTOM) {
            parse_param_YUKAWA(file, &args_model);
        }
        return args_model;
    }

    param = input->param;
    file = input->param_file;
    if (param == PARAM_YUKAWA_MT13) {
        args_model = argsYUKAWA_MT13;
    }
    else if (param == PARAM_YUKAWA_CUSTOM) {
        parse_param_YUKAWA(file, &args_model);
    }
    return args_model;
}

void argsEFTSet_from(const argsInput_t *input, int p, argsEFTSet_t *set)
{
    const char *file;

    if (set == NULL) {
        fprintf(stderr, "Error: argsEFTSet_from needs a parameter set.\n");
        exit(1);
    }
    memset(set, 0, sizeof(*set));
    if (input->model == MODEL_HYBRID) {
        if (p < 0 || p >= MOL3_PAIR_N) {
            fprintf(stderr, "Error: argsEFTSet_from pair index must be 0, 1, or 2.\n");
            exit(1);
        }
        file = input->mol3_pairs[p].param_file;
        if (input->mol3_pairs[p].param == PARAM_EFTCONT_CUSTOM) {
            parse_param_EFTCONT(file, set);
        }
        return;
    }
    file = input->param_file;
    if (input->param == PARAM_EFTCONT_CUSTOM) {
        parse_param_EFTCONT(file, set);
    }
}

void argsEFTModel_pick(const argsEFTSet_t *set, double tij, int untagged_ok, argsEFTModel_t *out)
{
    int i;

    if (set == NULL || out == NULL || set->n < 1) {
        fprintf(stderr, "Error: EFTCONT parameter set is empty.\n");
        exit(1);
    }
    if (!set->tagged) {
        if (!untagged_ok || set->n != 1) {
            fprintf(stderr, "Error: EFTCONT file has no t_ij block for t_ij=%.4g.\n", tij);
            exit(1);
        }
        *out = set->ch[0];
        return;
    }
    for (i = 0; i < set->n; i++) {
        if (fabs(set->tij[i] - tij) < 1e-6) {
            *out = set->ch[i];
            return;
        }
    }
    fprintf(stderr, "Error: EFTCONT file has no block for t_ij=%.4g.\n", tij);
    exit(1);
}

argsEFTModel_t argsEFTModel_from(const argsInput_t *input, int p)
{
    argsEFTSet_t set = {0};
    const char *file;

    if (input->model == MODEL_HYBRID) {
        if (p < 0 || p >= MOL3_PAIR_N) {
            fprintf(stderr, "Error: argsEFTModel_from pair index must be 0, 1, or 2.\n");
            exit(1);
        }
        file = input->mol3_pairs[p].param_file;
        if (input->mol3_pairs[p].param == PARAM_EFTCONT_CUSTOM) {
            parse_param_EFTCONT(file, &set);
        }
    }
    else {
        file = input->param_file;
        if (input->param == PARAM_EFTCONT_CUSTOM) {
            parse_param_EFTCONT(file, &set);
        }
    }
    if (set.n != 1) {
        fprintf(stderr, "Error: EFTCONT file %s has %d isospin blocks. A single-channel use needs one block.\n",
            file, set.n);
        exit(1);
    }
    return set.ch[0];
}

void argsHALSet_from(const argsInput_t *input, int p, argsHALSet_t *set)
{
    const char *file;

    if (set == NULL) {
        fprintf(stderr, "Error: argsHALSet_from needs a parameter set.\n");
        exit(1);
    }
    memset(set, 0, sizeof(*set));
    if (input->model == MODEL_HYBRID) {
        if (p < 0 || p >= MOL3_PAIR_N) {
            fprintf(stderr, "Error: argsHALSet_from pair index must be 0, 1, or 2.\n");
            exit(1);
        }
        file = input->mol3_pairs[p].param_file;
        if (input->mol3_pairs[p].param == PARAM_HALQCD_CUSTOM) {
            parse_param_HALQCD(file, set);
        }
        return;
    }
    file = input->param_file;
    if (input->param == PARAM_HALQCD_CUSTOM) {
        parse_param_HALQCD(file, set);
    }
}

void argsHALModel_pick(const argsHALSet_t *set, double tij, int untagged_ok, argsHALModel_t *out)
{
    int i;

    if (set == NULL || out == NULL || set->n < 1) {
        fprintf(stderr, "Error: HALQCD parameter set is empty.\n");
        exit(1);
    }
    if (!set->tagged) {
        if (!untagged_ok || set->n != 1) {
            fprintf(stderr, "Error: HALQCD file has no t_ij block for t_ij=%.4g.\n", tij);
            exit(1);
        }
        *out = set->ch[0];
        return;
    }
    for (i = 0; i < set->n; i++) {
        if (fabs(set->tij[i] - tij) < 1e-6) {
            *out = set->ch[i];
            return;
        }
    }
    fprintf(stderr, "Error: HALQCD file has no block for t_ij=%.4g.\n", tij);
    exit(1);
}

argsHALModel_t argsHALModel_from(const argsInput_t *input, int p)
{
    argsHALSet_t set = {0};
    const char *file;

    if (input->model == MODEL_HYBRID) {
        if (p < 0 || p >= MOL3_PAIR_N) {
            fprintf(stderr, "Error: argsHALModel_from pair index must be 0, 1, or 2.\n");
            exit(1);
        }
        file = input->mol3_pairs[p].param_file;
        if (input->mol3_pairs[p].param == PARAM_HALQCD_CUSTOM) {
            parse_param_HALQCD(file, &set);
        }
    }
    else {
        file = input->param_file;
        if (input->param == PARAM_HALQCD_CUSTOM) {
            parse_param_HALQCD(file, &set);
        }
    }
    if (set.n > 1) {
        fprintf(stderr, "Error: HALQCD file %s has %d isospin blocks. A single-channel use needs one block.\n",
            file, set.n);
        exit(1);
    }
    return set.ch[0];
}

argsQPCModel_t argsQPCModel_from(const argsInput_t *input)
{
    argsQPCModel_t args_model = {0};

    if (input->param != PARAM_QPC3P0_CUSTOM) {
        fprintf(stderr, "Error: QPC3P0 has no built-in parameter set.\n");
        exit(1);
    }
    parse_param_QPC3P0(input->param_file, &args_model);
    return args_model;
}