/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <gemstore/print.h>
#include <gemstore/parse.h>
#include <gemstore/input.h>
#include <gemstore/math/matrix.h>
#include <gemstore/param/argset.h>
#include <gemstore/types.h>

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

void print_logo()
{
    printf("\n");
    printf("  ██████╗  ███████╗  ███╗   ███╗  ███████╗  ████████╗   ██████╗  ██████╗  ███████╗\n");
    printf(" ██╔════╝  ██╔════╝  ████╗ ████║  ██╔════╝  ╚══██╔══╝  ██╔═══██║ ██╔══██╗ ██╔════╝\n");
    printf(" ██║  ███╗ █████╗    ██╔████╔██║  ███████╗     ██║     ██║   ██║ ██████╔╝ █████╗  \n");
    printf(" ██║   ██║ ██╔══╝    ██║╚██╔╝██║  ╚════██║     ██║     ██║   ██║ ██╔══██╗ ██╔══╝  \n");
    printf(" ╚██████╔╝ ███████╗  ██║ ╚═╝ ██║  ███████║     ██║     ╚██████╔╝ ██║  ██║ ███████╗\n");
    printf("  ╚═════╝  ╚══════╝  ╚═╝     ╚═╝  ╚══════╝     ╚═╝      ╚═════╝  ╚═╝  ╚═╝ ╚══════╝\n");
    printf("\n");
}

void print_help()
{
    printf("gemstore: hadron spectroscopy tools using Gaussian Expanding Method, Godfrey-Isgur models and more.\n\n");
    printf("Usage: gemstore [--compute FILE] [--debug UNIT]\n\n");
    printf("Arguments:\n");
    printf("  -c, --compute         run FILE. task is SPECTRA, FITTING, SCATTER, or 3P0DECAY\n");
    printf("  -d, --debug           debug UNIT such as su3_product, soc_operator, casimir_operator, \n");
    printf("                        color_wfn, spin_wfn, isospin_wfn, orbit_wfn, eigen_system,\n");
    printf("                        eigen_system_complex\n");
    printf("  -h,--help             show this help\n");
    printf("  -v,--version          show version\n\n");
}

void print_copyright()
{
    printf("\n");
    printf("================================================================================\n");
    printf("                              COPYRIGHT NOTICE                                \n");
    printf("================================================================================\n");
    printf("\n");
    printf("GEMSTORE - Hadron Spectroscopy Simulation Tools\n");
    printf("\n");
    printf("Version: 1.6\n");
    printf("\n");
    printf("Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>\n");
    printf("\n");
    printf("This program is free software: you can redistribute it and/or modify\n");
    printf("it under the terms of the GNU General Public License as published by\n");
    printf("the Free Software Foundation, either version 3 of the License, or\n");
    printf("(at your option) any later version.\n");
    printf("\n");
    printf("This program is distributed in the hope that it will be useful,\n");
    printf("but WITHOUT ANY WARRANTY; without even the implied warranty of\n");
    printf("MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the\n");
    printf("GNU General Public License for more details.\n");
    printf("\n");
    printf("You should have received a copy of the GNU General Public License\n");
    printf("along with this program. If not, see <https://www.gnu.org/licenses/>.\n");
    printf("\n");
    printf("SPDX-License-Identifier: GPL-3.0-or-later\n");
    printf("\n");
    printf("================================================================================\n");
    printf("\n");
}

void print_input_parameters(const argsInput_t *input)
{
    if (input == NULL) {
        return;
    }

    printf("\n");
    printf("================================================================================\n");
    printf("                          INPUT PARAMETERS SUMMARY                            \n");
    printf("================================================================================\n");
    printf("\n");

    /* Task and Model Configuration */
    printf("Configuration Settings:\n");
    printf("  Project Name:         %-50s\n", input->project);
    printf("  Task Type:            %-50s\n", task_type_str[input->task]);
    if (input->task == TASK_3P0DECAY) {
        const qpc_meson_t *mesons[3] = {
            &input->qpc_initial, &input->qpc_final[0], &input->qpc_final[1]
        };
        const char *label[3] = { "Initial", "Final 1", "Final 2" };
        int i;

        argsQPCModel_t qpc = argsQPCModel_from(input);

        printf("  System Type:          %-50s\n", system_type_str[input->system]);
        printf("  Model Type:           %-50s\n", model_type_str[input->model]);
        printf("  Parameter Set:        %-50s\n", param_type_str[input->param]);
        printf("  Parameter File:       %-50s\n", input->param_file);
        printf("\n");
        printf("3P0 Decay:\n");
        printf("  gamma:                %-50.6f\n", qpc.gamma);
        printf("  Charge multiplicity:  %-50.6f\n", input->qpc_F);
        printf("  mq1, mq2, mq3:        %.6f, %.6f, %.6f GeV\n",
            qpc.mq1, qpc.mq2, qpc.mq3);
        printf("  Diagram weights:      %.6f, %.6f\n", input->qpc_fl1, input->qpc_fl2);
        for (i = 0; i < 3; i++) {
            const qpc_meson_t *m = mesons[i];
            printf("  %s: f1=%d f2=%d n=%d S=%.0f L=%.0f J=%.0f mass=%.6f GeV beta=%.6f GeV\n",
                label[i], m->f1, m->f2, m->n, m->S, m->L, m->J, m->mass, m->beta);
        }
        printf("\n");
        return;
    }
    if (input->task == TASK_FITTING) {
        printf("  Fit Target:           %-50s\n", fitting_type_str[input->target]);
    }
    else if (input->model == MODEL_HYBRID) {
        static const char *pair_name[MOL3_PAIR_N] = { "12", "13", "23" };
        printf("  System Type:          %-50s\n", system_type_str[input->system]);
        printf("  Model Type:           %-50s\n", model_type_str[input->model]);
        for (int p = 0; p < MOL3_PAIR_N; p++) {
            printf("  Pair %s model:        %-50s\n", pair_name[p], model_type_str[input->mol3_pairs[p].model]);
            printf("  Pair %s param:        %-50s\n", pair_name[p], param_type_str[input->mol3_pairs[p].param]);
            printf("  Pair %s file:         %-50s\n", pair_name[p], input->mol3_pairs[p].param_file);
        }
    }
    else {
        printf("  System Type:          %-50s\n", system_type_str[input->system]);
        printf("  Model Type:           %-50s\n", model_type_str[input->model]);
        printf("  Parameter Set:        %-50s\n", param_type_str[input->param]);
        if (input->param == PARAM_GISTRING_CUSTOM || input->param == PARAM_GISCREEN_CUSTOM
            || input->param == PARAM_NRSTRING_CUSTOM || input->param == PARAM_NRSCREEN_CUSTOM
            || input->param == PARAM_BAGMIT_CUSTOM  || input->param == PARAM_QMCSTAD_CUSTOM 
            || input->param == PARAM_QMCMOD_CUSTOM || input->param == PARAM_OBESTAT_CUSTOM
            || input->param == PARAM_YUKAWA_CUSTOM || input->param == PARAM_EFTCONT_CUSTOM
            || input->param == PARAM_HALQCD_CUSTOM || input->param == PARAM_QPC3P0_CUSTOM) {
            printf("  Parameter File:       %-50s\n", input->param_file);
        }
    }
    printf("\n");

    if (input->task != TASK_SCATTER) {
        printf("Basis Parameters:\n");
        printf("  Basis Type:           %-50s\n", basis_type_str[input->basis]);
        if (input->basis == BASIS_GEM) {
            printf("  Number of Gaussians (nmax): %-44d\n", input->nmax);
            printf("  Minimum Range (rmin):       %-44.6f fm\n", input->rmin);
            printf("  Maximum Range (rmax):       %-44.6f fm\n", input->rmax);
        }
        if (input->basis == BASIS_SHO) {
            printf("  Number of Oscillators (nmax): %-44d\n", input->nmax);
            printf("  Harmonic Scale (beta):        %-44.6f GeV\n", input->beta);
        }
        if (input->basis == BASIS_NONE) {
            printf("  No color-magnetic basis\n");
        }
        if (input->basis == BASIS_CMI) {
            printf("  Color channels:");
            for (int i = 0; i < input->ncolor; i++) printf(" %s", cmicolor_type_str[input->color_id[i]]);
            printf("\n");
            printf("  Spin channels: %d\n", input->nspin);
            for (int i = 0; i < input->nspin; i++) {
                const cmi_spin_t *ch = &input->spin_ch[i];
                printf("    %d  s12=%.1f s34=%.1f s123=%.1f s45=%.1f s456=%.1f st=%.1f st3=%.1f\n",
                    i + 1, ch->s12, ch->s34, ch->s123, ch->s45, ch->s456, ch->st, ch->st3);
            }
        }
        if (input->theta != 0.0) {
            printf("  Complex scaling theta:      %-44.6f deg\n", input->theta);
        }
        printf("\n");
    }

    if (input->task == TASK_FITTING) {
        printf("Fitting task running ...\n");
        return;
    }

    /* System configurations */
    printf("System Configuration:\n");
    if (input->system == SYSTEM_MESON) {
        printf("  Flavor 1 (f1):        %-50d\n", input->f1);
        printf("  Flavor 2 (f2):        %-50d\n", input->f2);
    }
    else if (input->system == SYSTEM_BARYON) {
        printf("  Flavor 1 (f1):        %-50d\n", input->f1);
        printf("  Flavor 2 (f2):        %-50d\n", input->f2);
        printf("  Flavor 3 (f3):        %-50d\n", input->f3);
    }
    else if (input->system == SYSTEM_BAG) {
        printf("  n quarks (nn):        %-50d\n", input->nn);
        printf("  s quarks (ns):        %-50d\n", input->ns);
        printf("  c quarks (nc):        %-50d\n", input->nc);
        printf("  b quarks (nb):        %-50d\n", input->nb);
        if (input->model == MODEL_QMCSTAD || input->model == MODEL_QMCMOD) {
            printf("  Baryon density:       %-46.6f fm^-3\n", input->rho_b);
            printf("  Temperature:          %-46.6f GeV\n", input->temp);
        }
    }
    else if (input->system == SYSTEM_MOLECUL2) {
        printf("  Leg 1 type:           %-50s\n", obe_leg_type_str[input->type1]);
        printf("  Leg 2 type:           %-50s\n", obe_leg_type_str[input->type2]);
        printf("  Physical mass m1:     %-50.6f GeV\n", input->m1);
        printf("  Physical mass m2:     %-50.6f GeV\n", input->m2);
        printf("  Total isospin (I):    %-50.6f\n", input->iso_I);
        printf("  Particle t1, t2:      %.6f, %.6f\n", input->iso_t1, input->iso_t2);
    }
    else if (input->system == SYSTEM_MOLECUL3) {
        printf("  Leg 1 type:           %-50s\n", obe_leg_type_str[input->type1]);
        printf("  Leg 2 type:           %-50s\n", obe_leg_type_str[input->type2]);
        printf("  Leg 3 type:           %-50s\n", obe_leg_type_str[input->type3]);
        printf("  Physical mass m1:     %-50.6f GeV\n", input->m1);
        printf("  Physical mass m2:     %-50.6f GeV\n", input->m2);
        printf("  Physical mass m3:     %-50.6f GeV\n", input->m3);
    }
    printf("\n");

    /* Angular Momentum Quantum Numbers */
    printf("Angular Momentum Quantum Numbers:\n");
    if (input->system == SYSTEM_MESON || input->system == SYSTEM_MOLECUL2) {
        printf("  Spin Momentum (S):    %-50.6f\n", input->S);
        printf("  Orbital Momentum (L): %-50.6f\n", input->L);
        printf("  Total Momentum (J):   %-50.6f\n", input->J);
    }
    else if (input->system == SYSTEM_BARYON) {
        printf("  1<->2 symmetry:       %-50d\n", input->sym12);
        printf("  Parity (P):           %-50d\n", input->P);
        printf("  Jacobi Lmax:          %-50d\n", input->Lmax);
        printf("  Total Momentum (J):   %-50.6f\n", input->J);
    }
    else if (input->system == SYSTEM_MOLECUL3) {
        printf("  Parity (P):           %-50d\n", input->P);
        printf("  Jacobi Lmax:          %-50d\n", input->Lmax);
        printf("  Total Momentum (J):   %-50.6f\n", input->J);
        printf("  Total isospin (I):    %-50.6f\n", input->iso_I);
        printf("  Particle t1,t2,t3:    %.6f, %.6f, %.6f\n",
            input->iso_t1, input->iso_t2, input->iso_t3);
    }
    else if (input->system == SYSTEM_BAG) {
        printf("  Defined in color-magnetic basis parameters\n");
    }
    printf("\n");

    /* Model Parameters */
    printf("Model Parameters:\n");
    if (input->model == MODEL_HYBRID) {
        static const char *pair_name[MOL3_PAIR_N] = { "12", "13", "23" };
        for (int p = 0; p < MOL3_PAIR_N; p++) {
            printf("  Pair %s (%s):\n", pair_name[p],
                model_type_str[input->mol3_pairs[p].model]);
            if (input->mol3_pairs[p].model == MODEL_OBESTAT) {
                argsOBEModel_t args_model = argsOBEModel_from(input, p);
                printf("    Lambda:                  %-46.6f GeV\n", args_model.lambda);
                printf("    Tensor mass M1, M2:      %.6f, %.6f GeV\n", args_model.tensor_mass1, args_model.tensor_mass2);
                printf("    g_pi:                    %.6f, %.6f\n", args_model.g_pi1, args_model.g_pi2);
                printf("    g_sigma:                 %.6f, %.6f\n", args_model.g_sigma1, args_model.g_sigma2);
                printf("    g_rho:                   %.6f, %.6f\n", args_model.g_rho1, args_model.g_rho2);
                printf("    f_rho:                   %.6f, %.6f\n", args_model.f_rho1, args_model.f_rho2);
                printf("    g_omega:                 %.6f, %.6f\n", args_model.g_omega1, args_model.g_omega2);
                printf("    f_omega:                 %.6f, %.6f\n", args_model.f_omega1, args_model.f_omega2);
                printf("    cc1, cc2:                %d, %d\n", args_model.cc1, args_model.cc2);
                printf("    eta:                     %-46.6f\n", args_model.eta);
            }
            else if (input->mol3_pairs[p].model == MODEL_YUKAWA) {
                argsYKWModel_t args_model = argsYKWModel_from(input, p);
                for (int i = 0; i < args_model.nterm; i++) {
                    printf("    term %d: V=% .6f MeV·fm  mu=% .6f fm^-1  W=% .3f  B=% .3f\n",
                        i + 1, args_model.term[i].V, args_model.term[i].mu, 
                        args_model.term[i].wigner, args_model.term[i].bartlett);
                }
            }
            else if (input->mol3_pairs[p].model == MODEL_EFTCONT) {
                argsEFTSet_t set;
                argsEFTSet_from(input, p, &set);
                for (int i = 0; i < set.n; i++) {
                    if (set.tagged) {
                        printf("    t_ij=%-6.4g Ca, Rc:        %.6f MeV, %.6f fm\n",
                            set.tij[i], set.ch[i].Ca, set.ch[i].Rc);
                    }
                    else {
                        printf("    Ca:                      %-46.6f MeV\n", set.ch[i].Ca);
                        printf("    Rc:                      %-46.6f fm\n", set.ch[i].Rc);
                    }
                }
            }
            else if (input->mol3_pairs[p].model == MODEL_HALQCD) {
                argsHALSet_t set;
                argsHALSet_from(input, p, &set);
                for (int i = 0; i < set.n; i++) {
                    if (set.tagged) {
                        printf("    t_ij=%-6.4g V0, Vsig, VT:  %d, %d, %d\n",
                            set.tij[i], set.ch[i].n0, set.ch[i].nsig, set.ch[i].nt);
                    }
                    else {
                        printf("    V0, Vsig, VT points:     %d, %d, %d\n",
                            set.ch[i].n0, set.ch[i].nsig, set.ch[i].nt);
                    }
                }
            }
        }
        printf("\n");
    }
    else if (input->model == MODEL_GISTRING || input->model == MODEL_GISCREEN) {
        argsGIModel_t args_model = argsGIModel_from(input);
        printf("  Quark Masses:\n");
        printf("    Light Quark (n)   (mn):  %-46.6f GeV\n", args_model.mn);
        printf("    Strange Quark (s) (ms):  %-46.6f GeV\n", args_model.ms);
        printf("    Charm Quark (c)   (mc):  %-46.6f GeV\n", args_model.mc);
        printf("    Bottom Quark (b)  (mb):  %-46.6f GeV\n", args_model.mb);
        printf("\n");

        printf("  Potential Parameters:\n");
        printf("    String Tension (b):      %-46.6f\n", args_model.b);
        printf("    Screen Length (mu):      %-46.6f\n", args_model.mu);
        printf("    Constant Potential (c):  %-46.6f\n", args_model.c);
        printf("\n");

        printf("  Gaunov-Isgur Smearing Parameters:\n");
        printf("    sigma_0 (Center):        %-46.6f\n", args_model.sigma_0);
        printf("    sigma (Spin-Spin):       %-46.6f\n", args_model.s);
        printf("    epsilon_cont (Contact):  %-46.6f\n", args_model.epsilon_cont);
        printf("    epsilon_sov (Spin-Orbit):%-46.6f\n", args_model.epsilon_sov);
        printf("    epsilon_sos (Thomas):    %-46.6f\n", args_model.epsilon_sos);
        printf("    epsilon_tens (Tensor):   %-46.6f\n", args_model.epsilon_tens);
        printf("\n");
    }
    else if (input->model == MODEL_NRSTRING || input->model == MODEL_NRSCREEN) {
        argsNRModel_t args_model = argsNRModel_from(input);
        printf("  Quark Masses:\n");
        printf("    Light Quark (n)   (mn):  %-46.6f GeV\n", args_model.mn);
        printf("    Strange Quark (s) (ms):  %-46.6f GeV\n", args_model.ms);
        printf("    Charm Quark (c)   (mc):  %-46.6f GeV\n", args_model.mc);
        printf("    Bottom Quark (b)  (mb):  %-46.6f GeV\n", args_model.mb);
        printf("\n");

        printf("  Potential Parameters:\n");
        printf("    String Tension (b):      %-46.6f\n", args_model.b);
        printf("    Screen Length (mu):      %-46.6f\n", args_model.mu);
        printf("    Constant Potential (c):  %-46.6f\n", args_model.c);
        printf("    Coupling Constant (as):  %-46.6f\n", args_model.alpha_s);
        printf("    Smearing (sigma):        %-46.6f\n", args_model.sigma);
        printf("\n");
    }
    else if (input->model == MODEL_BAGMIT) {
        argsBAGModel_t args_model = argsBAGModel_from(input);
        printf("  Quark Masses:\n");
        printf("    Light Quark (n)   (mn):  %-46.6f GeV\n", args_model.mn);
        printf("    Strange Quark (s) (ms):  %-46.6f GeV\n", args_model.ms);
        printf("    Charm Quark (c)   (mc):  %-46.6f GeV\n", args_model.mc);
        printf("    Bottom Quark (b)  (mb):  %-46.6f GeV\n", args_model.mb);
        printf("\n");
    
        printf("  Bag Parameters:\n");
        printf("    Bag Constant (B):        %-44.6e GeV^4\n", args_model.B);
        printf("    Zero Point (Z):          %-46.6f\n", args_model.Z);
        printf("\n");
    }
    else if (input->model == MODEL_QMCSTAD || input->model == MODEL_QMCMOD) {
        argsQMCModel_t args_model = argsQMCModel_from(input);
        printf("  Quark Masses:\n");
        printf("    Light Quark (n)   (mn):  %-46.6f GeV\n", args_model.mn);
        printf("    Strange Quark (s) (ms):  %-46.6f GeV\n", args_model.ms);
        printf("    Charm Quark (c)   (mc):  %-46.6f GeV\n", args_model.mc);
        printf("    Bottom Quark (b)  (mb):  %-46.6f GeV\n", args_model.mb);
        printf("\n");

        printf("  Bag Parameters:\n");
        printf("    Bag Constant (B0):      %-44.6e GeV^4\n", args_model.B);
        printf("    Zero Point (Z):          %-46.6f\n", args_model.Z);
        if (input->model == MODEL_QMCMOD) {
            printf("    g_sigma_B:               %-46.6f\n", args_model.g_sigma_B);
            printf("    delta:                   %-46.6f\n", args_model.delta);
        }
        printf("\n");

        printf("  Meson Mean Field:\n");
        printf("    m_sigma:                 %-46.6f GeV\n", args_model.m_sigma);
        printf("    m_omega:                 %-46.6f GeV\n", args_model.m_omega);
        printf("    m_rho:                   %-46.6f GeV\n", args_model.m_rho);
        printf("    g_sigma:                 %-46.6f\n", args_model.g_sigma);
        printf("    g_omega:                 %-46.6f\n", args_model.g_omega);
        printf("    g_rho:                   %-46.6f\n", args_model.g_rho);
        printf("    lambda3:                 %-46.6f\n", args_model.lambda3);
        printf("\n");
    }
    else if (input->model == MODEL_OBESTAT) {
        argsOBEModel_t args_model = argsOBEModel_from(input, 0);
        printf("  Parameter file (cutoff, tensor masses, couplings):\n");
        printf("    Lambda:                  %-46.6f GeV\n", args_model.lambda);
        printf("    Tensor mass M1:          %-46.6f GeV\n", args_model.tensor_mass1);
        printf("    Tensor mass M2:          %-46.6f GeV\n", args_model.tensor_mass2);
        printf("    g_pi:                    %.6f, %.6f\n", args_model.g_pi1, args_model.g_pi2);
        printf("    g_sigma:                 %.6f, %.6f\n", args_model.g_sigma1, args_model.g_sigma2);
        printf("    g_rho:                   %.6f, %.6f\n", args_model.g_rho1, args_model.g_rho2);
        printf("    f_rho:                   %.6f, %.6f\n", args_model.f_rho1, args_model.f_rho2);
        printf("    g_omega:                 %.6f, %.6f\n", args_model.g_omega1, args_model.g_omega2);
        printf("    f_omega:                 %.6f, %.6f\n", args_model.f_omega1, args_model.f_omega2);
        printf("    cc1, cc2:                %d, %d\n", args_model.cc1, args_model.cc2);
        printf("    eta:                     %-46.6f\n", args_model.eta);
        printf("    iso:                     %-46.6f\n", args_model.iso);
        printf("\n");
    }
    else if (input->model == MODEL_YUKAWA) {
        argsYKWModel_t args_model = argsYKWModel_from(input, 0);
        printf("  Yukawa terms (V, mu, Wigner W, Bartlett B):\n");
        for (int i = 0; i < args_model.nterm; i++) {
            printf("    term %d: V=% .6f MeV·fm  mu=% .6f fm^-1  W=% .3f  B=% .3f\n",
                i + 1, args_model.term[i].V, args_model.term[i].mu, 
                args_model.term[i].wigner, args_model.term[i].bartlett);
        }
        printf("\n");
    }
    else if (input->model == MODEL_EFTCONT) {
        argsEFTModel_t args_model = argsEFTModel_from(input, 0);
        printf("  EFT contact V = -Ca exp(-(r/Rc)^2):\n");
        printf("    Ca:                      %-46.6f MeV\n", args_model.Ca);
        printf("    Rc:                      %-46.6f fm\n", args_model.Rc);
        printf("\n");
    }
    else if (input->model == MODEL_HALQCD) {
        argsHALSet_t set;
        int i;
        argsHALSet_from(input, 0, &set);
        printf("  HAL QCD tables (r in fm, V in MeV):\n");
        for (i = 0; i < set.n; i++) {
            if (set.tagged) {
                printf("    t_ij=%-6.4g V0, Vsig, VT:  %d, %d, %d\n",
                    set.tij[i], set.ch[i].n0, set.ch[i].nsig, set.ch[i].nt);
            }
            else {
                printf("    V0 points:               %-46d\n", set.ch[i].n0);
                printf("    Vsig points:             %-46d\n", set.ch[i].nsig);
                printf("    VT points:               %-46d\n", set.ch[i].nt);
            }
        }
        printf("\n");
    }
}

void print_meson_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap, 
    const array_t *rms12, int nshow)
{
    int len;

    if (eigenvalue == NULL || eigenvector == NULL || overlap == NULL || rms12 == NULL) {
        return;
    }
    len = eigenvalue->len;
    if (len < 1 || eigenvalue->value == NULL) return;
    if (nshow <= 0 || nshow > len) nshow = len;

    printf("\n");
    printf("================================================================================\n");
    printf("                            MESON RESULTS SUMMARY                             \n");
    printf("================================================================================\n");
    printf("\n");

    /* Compute global statistics */
    double min_mass = eigenvalue->value[0];
    double max_mass = eigenvalue->value[0];
    double min_rms = rms12->value[0];
    double max_rms = rms12->value[0];
    double total_norm = 0.0;
    int num_states = 0;

    for (int n = 0; n < len; n++) {
        if (n < eigenvalue->len) {
            if (eigenvalue->value[n] < min_mass) min_mass = eigenvalue->value[n];
            if (eigenvalue->value[n] > max_mass) max_mass = eigenvalue->value[n];
        }
        if (n < rms12->len) {
            if (rms12->value[n] < min_rms) min_rms = rms12->value[n];
            if (rms12->value[n] > max_rms) max_rms = rms12->value[n];
        }
        num_states++;
    }

    /* Print header row */
    printf("%-6s%-12s%-12s%-12s%-15s\n",
        "State", "Mass(GeV)", "RMS(fm)", "max|c|", "c^T N c");
    printf("------+-----------+-----------+-----------+--------------\n");

    /* Print nshow rows. The norm sum still covers every eigenvalue. */
    for (int n = 0; n < len; n++) {
        double norm = 0.0;
        double maxc = 0.0;
        
        int nbas = eigenvector->col;
        for (int i = 0; i < nbas; i++) {
            double c = fabs(eigenvector->value[n][i]);
            if (c > maxc) maxc = c;
        }
        norm = matrix_expect(eigenvector, n, overlap);
        total_norm += norm;
        if (n >= nshow) continue;

        printf("%-6d%-12.6f%-12.6f%-12.6f%-15.10f\n",
            n+1, eigenvalue->value[n], rms12->value[n], maxc, norm);
    }
    if (nshow < len) {
        printf("  ... %d more states in the .state.json file\n", len - nshow);
    }

    printf("\n");
    printf("GLOBAL STATISTICS:\n");
    printf("  Number of states:    %d\n", num_states);
    printf("  Mass range:          %.6f - %.6f GeV (Δ=%.6f GeV)\n", 
        min_mass, max_mass, max_mass - min_mass);
    printf("  RMS radius range:    %.6f - %.6f fm (Δ=%.6f fm)\n", 
        min_rms, max_rms, max_rms - min_rms);
    printf("  Total c^T N c:       %.10f\n", total_norm);
    printf("\n");
}

void print_mol2_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap,
    const array_t *rms12, double threshold, int nshow)
{
    int len;

    if (eigenvalue == NULL || eigenvector == NULL || overlap == NULL || rms12 == NULL) {
        return;
    }
    len = eigenvalue->len;
    if (len < 1 || eigenvalue->value == NULL) return;
    if (nshow <= 0 || nshow > len) nshow = len;

    printf("\n");
    printf("================================================================================\n");
    printf("                          MOLECULE RESULTS SUMMARY                            \n");
    printf("================================================================================\n");
    printf("\n");
    printf("  Threshold m1+m2:     %.6f GeV\n", threshold);
    printf("  Ebind = Mass - (m1+m2). Negative is bound.\n");
    printf("\n");

    double min_mass = eigenvalue->value[0];
    double max_mass = eigenvalue->value[0];
    double min_rms = rms12->value[0];
    double max_rms = rms12->value[0];
    double total_norm = 0.0;
    int num_states = 0;

    for (int n = 0; n < len; n++) {
        if (n < eigenvalue->len) {
            if (eigenvalue->value[n] < min_mass) min_mass = eigenvalue->value[n];
            if (eigenvalue->value[n] > max_mass) max_mass = eigenvalue->value[n];
        }
        if (n < rms12->len) {
            if (rms12->value[n] < min_rms) min_rms = rms12->value[n];
            if (rms12->value[n] > max_rms) max_rms = rms12->value[n];
        }
        num_states++;
    }

    printf("%-6s%-12s%-12s%-12s%-12s%-15s\n",
        "State", "Mass(GeV)", "Ebind(GeV)", "RMS(fm)", "max|c|", "c^T N c");
    printf("------+-----------+----------+-----------+-----------+--------------\n");

    for (int n = 0; n < len; n++) {
        double norm = 0.0;
        double maxc = 0.0;
        int nbas = eigenvector->col;
        for (int i = 0; i < nbas; i++) {
            double c = fabs(eigenvector->value[n][i]);
            if (c > maxc) maxc = c;
        }
        norm = matrix_expect(eigenvector, n, overlap);
        total_norm += norm;
        if (n >= nshow) continue;
        printf("%-6d%-12.6f%-12.6f%-12.6f%-12.6f%-15.10f\n",
            n + 1, eigenvalue->value[n], eigenvalue->value[n] - threshold,
            rms12->value[n], maxc, norm);
    }
    if (nshow < len) {
        printf("  ... %d more states in the .state.json file\n", len - nshow);
    }

    printf("\n");
    printf("GLOBAL STATISTICS:\n");
    printf("  Number of states:    %d\n", num_states);
    printf("  Mass range:          %.6f - %.6f GeV (Δ=%.6f GeV)\n",
        min_mass, max_mass, max_mass - min_mass);
    printf("  Binding range:       %.6f - %.6f GeV\n",
        min_mass - threshold, max_mass - threshold);
    printf("  RMS radius range:    %.6f - %.6f fm (Δ=%.6f fm)\n",
        min_rms, max_rms, max_rms - min_rms);
    printf("  Total c^T N c:       %.10f\n", total_norm);
    printf("\n");
}

void print_baryon_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap,
    const array_t *rms12, const array_t *rms13, const array_t *rms23, int nshow)
{
    int len;

    if (eigenvalue == NULL || eigenvector == NULL || overlap == NULL) {
        return;
    }
    len = eigenvalue->len;
    if (len < 1 || eigenvalue->value == NULL) return;
    if (nshow <= 0 || nshow > len) nshow = len;

    printf("\n");
    printf("================================================================================\n");
    printf("                           BARYON RESULTS SUMMARY                              \n");
    printf("================================================================================\n");
    printf("\n");

    double min_mass = eigenvalue->value[0];
    double max_mass = eigenvalue->value[0];
    double total_norm = 0.0;

    printf("%-6s%-12s%-10s%-10s%-10s%-12s%-15s\n",
        "State", "Mass(GeV)", "r12(fm)", "r13(fm)", "r23(fm)", "max|c|", "c^T N c");
    printf("------+-----------+---------+---------+---------+-----------+--------------\n");

    for (int n = 0; n < len; n++) {
        double norm = 0.0;
        double maxc = 0.0;

        if (eigenvalue->value[n] < min_mass) min_mass = eigenvalue->value[n];
        if (eigenvalue->value[n] > max_mass) max_mass = eigenvalue->value[n];

        for (int i = 0; i < eigenvector->col; i++) {
            double c = fabs(eigenvector->value[n][i]);
            if (c > maxc) maxc = c;
        }
        norm = matrix_expect(eigenvector, n, overlap);
        total_norm += norm;

        if (n >= nshow) {
            printf("  ... %d more states in the .state.json file\n", len - nshow);
            break;
        }

        double r12 = (rms12 && n < rms12->len) ? rms12->value[n] : 0.0;
        double r13 = (rms13 && n < rms13->len) ? rms13->value[n] : 0.0;
        double r23 = (rms23 && n < rms23->len) ? rms23->value[n] : 0.0;

        printf(" %-5d%-12.6f%-10.4f%-10.4f%-10.4f%-12.6f%-15.10f\n",
            n + 1, eigenvalue->value[n], r12, r13, r23, maxc, norm);
    }

    printf("\n");
    printf("GLOBAL STATISTICS:\n");
    printf("  Number of states:    %d\n", len);
    printf("  Mass range:          %.6f - %.6f GeV (Δ=%.6f GeV)\n",
        min_mass, max_mass, max_mass - min_mass);
    printf("  Total norm sum:      %.10f\n", total_norm);
    printf("\n");
}

void print_mol3_spectra(const array_t *eigenvalue, const matrix_t *eigenvector, const matrix_t *overlap,
    const array_t *rms12, const array_t *rms13, const array_t *rms23, double threshold, int nshow)
{
    int len;

    if (eigenvalue == NULL || eigenvector == NULL || overlap == NULL) {
        return;
    }
    len = eigenvalue->len;
    if (len < 1 || eigenvalue->value == NULL) return;
    if (nshow <= 0 || nshow > len) nshow = len;

    printf("\n");
    printf("================================================================================\n");
    printf("                       THREE-BODY MOLECULE RESULTS SUMMARY                    \n");
    printf("================================================================================\n");
    printf("\n");
    printf("  Threshold m1+m2+m3:  %.6f GeV\n", threshold);
    printf("  Ebind = Mass - (m1+m2+m3). Negative is bound.\n");
    printf("\n");

    double min_mass = eigenvalue->value[0];
    double max_mass = eigenvalue->value[0];
    double total_norm = 0.0;

    printf("%-6s%-12s%-12s%-10s%-10s%-10s%-12s%-15s\n",
        "State", "Mass(GeV)", "Ebind(GeV)", "r12(fm)", "r13(fm)", "r23(fm)", "max|c|", "c^T N c");
    printf("------+-----------+----------+---------+---------+---------+-----------+--------------\n");

    for (int n = 0; n < len; n++) {
        double norm = 0.0;
        double maxc = 0.0;

        if (eigenvalue->value[n] < min_mass) min_mass = eigenvalue->value[n];
        if (eigenvalue->value[n] > max_mass) max_mass = eigenvalue->value[n];

        for (int i = 0; i < eigenvector->col; i++) {
            double c = fabs(eigenvector->value[n][i]);
            if (c > maxc) maxc = c;
        }
        norm = matrix_expect(eigenvector, n, overlap);
        total_norm += norm;

        if (n >= nshow) {
            printf("  ... %d more states in the .state.json file\n", len - nshow);
            break;
        }

        double r12 = (rms12 && n < rms12->len) ? rms12->value[n] : 0.0;
        double r13 = (rms13 && n < rms13->len) ? rms13->value[n] : 0.0;
        double r23 = (rms23 && n < rms23->len) ? rms23->value[n] : 0.0;

        printf(" %-5d%-12.6f%-12.6f%-10.4f%-10.4f%-10.4f%-12.6f%-15.10f\n",
            n + 1, eigenvalue->value[n], eigenvalue->value[n] - threshold,
            r12, r13, r23, maxc, norm);
    }

    printf("\n");
    printf("GLOBAL STATISTICS:\n");
    printf("  Number of states:    %d\n", len);
    printf("  Mass range:          %.6f - %.6f GeV (Δ=%.6f GeV)\n",
        min_mass, max_mass, max_mass - min_mass);
    printf("  Binding range:       %.6f - %.6f GeV\n",
        min_mass - threshold, max_mass - threshold);
    printf("  Total c^T N c:       %.10f\n", total_norm);
    printf("\n");
}

void print_csm_spectra(const char *title, double theta,
    const carray_t *eigenvalue, const cmatrix_t *eigenvector, const matrix_t *overlap,
    double threshold, int nshow)
{
    int len, n, shown;
    double min_re, max_re;

    if (title == NULL) title = "COMPLEX SCALING";
    if (eigenvalue == NULL || eigenvalue->value == NULL || eigenvector == NULL || eigenvector->value == NULL) return;

    len = eigenvalue->len;
    if (len < 1) return;
    if (nshow <= 0 || nshow > len) nshow = len;
    min_re = creal(eigenvalue->value[0]);
    max_re = min_re;

    printf("\n");
    printf("================================================================================\n");
    printf("                     %s\n", title);
    printf("================================================================================\n");
    printf("\n");
    printf("  theta:               %.6f deg\n", theta);
    printf("  Threshold:           %.6f GeV\n", threshold);
    printf("  Ebind = Re(mass) - threshold. Width = -2 Im(mass), shown in MeV.\n");
    printf("  c^T N c is bilinear. There is no RMS on this path.\n");
    printf("\n");
    printf("%-6s %-12s %-12s %-12s %-14s %-10s %s\n",
        "State", "ReM(GeV)", "ImM(GeV)", "Ebind", "WidthMeV", "max|c|", "c^T N c");
    printf("------+------------+------------+------------+--------------+----------+-----------------\n");

    shown = 0;
    for (n = 0; n < len; n++) {
        double complex energy = eigenvalue->value[n];
        double re = creal(energy);
        double im = cimag(energy);
        double maxc = 0.0;
        double complex norm = 0.0;
        int i, j;

        if (re < min_re) min_re = re;
        if (re > max_re) max_re = re;
        for (i = 0; i < eigenvector->col; i++) {
            double cabs_i = cabs(eigenvector->value[n][i]);
            if (cabs_i > maxc) maxc = cabs_i;
        }
        if (overlap != NULL && overlap->value != NULL) {
            for (i = 0; i < eigenvector->col && i < overlap->row; i++) {
                for (j = 0; j < eigenvector->col && j < overlap->col; j++) {
                    norm += eigenvector->value[n][i] * overlap->value[i][j] * eigenvector->value[n][j];
                }
            }
        }
        if (n >= nshow) {
            printf("  ... %d more states in the .state.json file\n", len - nshow);
            break;
        }
        shown++;
        printf("%-6d %-12.6f %-12.6f %-12.6f %-14.6f %-10.6f % .6f%+.6fi\n",
            n + 1, re, im, re - threshold, -2.0 * im * 1000.0, maxc,
            creal(norm), cimag(norm));
    }

    printf("\n");
    printf("GLOBAL STATISTICS:\n");
    printf("  Number of states:    %d\n", len);
    printf("  Printed:             %d\n", shown);
    printf("  Re(mass) range:      %.6f - %.6f GeV\n", min_re, max_re);
    printf("\n");
}

void print_qmc_matter(const qmc_matter_t *matter)
{
    if (matter == NULL) return;

    printf("\n");
    printf("================================================================================\n");
    printf("                             QMC MATTER SUMMARY                               \n");
    printf("================================================================================\n");
    printf("\n");
    printf("  sigma:               %-46.6f GeV\n", matter->field.sigma);
    printf("  omega:               %-46.6f GeV\n", matter->field.omega);
    printf("  B:                   %-44.6e GeV^4\n", matter->field.B);
    printf("  m_n*:                %-46.6f GeV\n", matter->field.mn_star);
    printf("  Free nucleon:        %-46.6f GeV\n", matter->m_free);
    printf("  Nucleon mass:        %-46.6f GeV\n", matter->m_nucleon);
    printf("  Nucleon radius:      %-46.6f GeV^-1\n", matter->R_nucleon);
    printf("  Scalar density:      %-46.6e GeV^3\n", matter->rho_s);
    printf("  Chemical potential:  %-46.6f GeV\n", matter->mu);
    printf("  Energy density:      %-46.6e GeV^4\n", matter->eps);
    printf("  Pressure:            %-46.6e GeV^4\n", matter->press);
    printf("  Binding energy:      %-46.6f GeV\n", matter->ebind);
    printf("\n");
}

void print_bag_spectra(const bag_mit_t *state, int nstate, const char *order)
{
    double min_mass;
    double max_mass;

    if (state == NULL || nstate < 1) return;

    printf("\n");
    printf("================================================================================\n");
    printf("                             BAG RESULTS SUMMARY                              \n");
    printf("================================================================================\n");
    printf("\n");
    printf("  Quark content:       n=%d  s=%d  c=%d  b=%d\n",
        state[0].n[0], state[0].n[1], state[0].n[2], state[0].n[3]);
    if (order == NULL) printf("  Configuration:       no need\n");
    else printf("  Configuration:       %s\n", order);
    printf("\n");

    printf("%-6s%-8s%-12s%-11s%-11s%-11s%-11s%-11s\n",
        "State", "st", "Mass(GeV)", "R(1/GeV)", "x_n", "x_s", "x_c", "x_b");
    printf("------+-------+-----------+----------+----------+----------+----------+---------\n");
    min_mass = state[0].mass;
    max_mass = state[0].mass;
    for (int n = 0; n < nstate; n++) {
        if (state[n].mass < min_mass) min_mass = state[n].mass;
        if (state[n].mass > max_mass) max_mass = state[n].mass;
        if (isfinite(state[n].st)) {
            printf("%-6d%-8.1f%-12.6f%-11.6f%-11.6f%-11.6f%-11.6f%-11.6f\n",
                n, state[n].st, state[n].mass, state[n].R,
                state[n].x[0], state[n].x[1], state[n].x[2], state[n].x[3]);
        }
        else {
            printf("%-6d%-8.1s%-12.6f%-11.6f%-11.6f%-11.6f%-11.6f%-11.6f\n",
                n, "---", state[n].mass, state[n].R,
                state[n].x[0], state[n].x[1], state[n].x[2], state[n].x[3]);
        }
    }
    printf("\n");
    printf("  Number of states:    %d\n", nstate);
    printf("  Mass range:          %.6f - %.6f GeV\n", min_mass, max_mass);
    printf("\n");
}

void print_ere(double mu_gev, double a0_fm, double r0_fm)
{
    printf("\n");
    printf("================================================================================\n");
    printf("                          SCATTERING LENGTH SUMMARY                            \n");
    printf("================================================================================\n");
    printf("\n");
    printf("  Reduced mass:        %.6f GeV\n", mu_gev);
    printf("  Scattering length:   %.6f fm\n", a0_fm);
    printf("  Effective range:     %.6f fm\n", r0_fm);
    printf("  Convention:          k cot delta = 1/a0 + r0 k^2 / 2\n");
    printf("\n");
}

void print_qpc(const qpc_result_t *result)
{
    int i;

    printf("\n");
    printf("================================================================================\n");
    printf("                            3P0 DECAY SUMMARY                                  \n");
    printf("================================================================================\n");
    printf("\n");
    if (result == NULL || !result->open) {
        printf("  Channel is below threshold.\n");
        printf("  Width:               0 MeV\n");
        printf("\n");
        return;
    }
    printf("  Momentum p:          %.6f GeV\n", result->p);
    printf("  EB, EC:              %.6f, %.6f GeV\n", result->EB, result->EC);
    printf("  Width:               %.6f MeV\n", result->width);
    printf("  Partial waves:\n");
    for (i = 0; i < result->nwave; i++) {
        printf("    L=%d  S=%d  M=% .8e\n", result->wave[i].L, result->wave[i].S, result->wave[i].M);
    }
    printf("\n");
}