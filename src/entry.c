/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include <gemstore/entry.h>
#include <gemstore/debug.h>
#include <gemstore/print.h>
#include <gemstore/parse.h>
#include <gemstore/input.h>
#include <gemstore/types.h>
#include <gemstore/model/compute.h>
#include <gemstore/param/fitting.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void entry_compute(const char* arg)
{
    argsInput_t input = {0};
    parse_input_file(arg, &input);
    print_input_parameters(&input);

    if (input.task == TASK_SPECTRA) {
        if (input.theta != 0.0) {
            compute_spectra_csm(&input);
        }
        else if (input.system == SYSTEM_MESON) {
            if (input.basis != BASIS_GEM && input.basis != BASIS_SHO) {
                fprintf(stderr, "SPECTRA meson compute supports: GEM, SHO basis\n");
                exit(1);
            }
            compute_spectra_meson(&input);
        }
        else if (input.system == SYSTEM_BARYON) {
            if (input.basis != BASIS_GEM) {
                fprintf(stderr, "SPECTRA baryon compute supports: GEM basis\n");
                exit(1);
            }
            compute_spectra_baryon(&input);
        }
        else if (input.system == SYSTEM_BAG) {
            if (input.basis != BASIS_NONE && input.basis != BASIS_CMI) {
                fprintf(stderr, "SPECTRA bag compute supports: NONE, CMI basis\n");
                exit(1);
            }
            compute_spectra_bag(&input);
        }
        else if (input.system == SYSTEM_MOLECUL2) {
            if (input.basis != BASIS_GEM) {
                fprintf(stderr, "SPECTRA MOLECUL2 compute supports: GEM basis\n");
                exit(1);
            }
            compute_spectra_mol2(&input);
        }
        else if (input.system == SYSTEM_MOLECUL3) {
            if (input.basis != BASIS_GEM) {
                fprintf(stderr, "SPECTRA MOLECUL3 compute supports: GEM basis\n");
                exit(1);
            }
            compute_spectra_mol3(&input);
        }
        else {
            fprintf(stderr, "SPECTRA currently supports MESON, BARYON, BAG, MOLECUL2, and MOLECUL3 systems\n");
            exit(1);
        }
    }
    else if (input.task == TASK_3P0DECAY) {
        if (input.system != SYSTEM_MESON) {
            fprintf(stderr, "3P0DECAY supports MESON only.\n");
            exit(1);
        }
        if (input.model != MODEL_QPC3P0) {
            fprintf(stderr, "3P0DECAY supports QPC3P0 only.\n");
            exit(1);
        }
        compute_qpc(&input);
    }
    else if (input.task == TASK_SCATTER) {
        if (input.system != SYSTEM_MOLECUL2) {
            fprintf(stderr, "SCATTER supports MOLECUL2 only.\n");
            exit(1);
        }
        compute_scatter(&input);
    }
    else if (input.task == TASK_FITTING) {
        fitting_run(&input);
    }
    else {
        fprintf(stderr, "Unknown task.\n");
        exit(1);
    }
}

void entry_debug(const char* arg)
{
    if (strcmp(arg, "su3_product") == 0) debug_su3_product();
    else if (strcmp(arg, "soc_operator") == 0) debug_soc_operator();
    else if (strcmp(arg, "casimir_operator") == 0) debug_casimir_operator();
    else if (strcmp(arg, "color_wfn") == 0) debug_color_wfn();
    else if (strcmp(arg, "spin_wfn") == 0) debug_spin_wfn();
    else if (strcmp(arg, "isospin_wfn") == 0) debug_isospin_wfn();
    else if (strcmp(arg, "orbit_wfn") == 0) debug_orbit_wfn();
    else if (strcmp(arg, "eigen_system") == 0) debug_eigen_system();
    else if (strcmp(arg, "eigen_system_complex") == 0) debug_eigen_system_complex();
    else {fprintf(stderr, "Unknown debug unit: %s\n", arg); exit(1);}
}
