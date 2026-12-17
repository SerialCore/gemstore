/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef GEMSTORE_MODEL_COMPUTE
#define GEMSTORE_MODEL_COMPUTE

#include <gemstore/input.h>

void compute_spectra_bag(const argsInput_t *input);
void compute_spectra_meson(const argsInput_t *input);
void compute_spectra_baryon(const argsInput_t *input);
void compute_spectra_mol2(const argsInput_t *input);
void compute_spectra_mol3(const argsInput_t *input);
void compute_spectra_csm(const argsInput_t *input);

void compute_scatter(const argsInput_t *input);
void compute_qpc(const argsInput_t *input);

#endif
