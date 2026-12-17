/*
 * Copyright (C) 2026, Wen-Xuan Zhang <serialcore@outlook.com>
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef GEMSTORE_MATH_CINTEGRAL
#define GEMSTORE_MATH_CINTEGRAL

#include <gemstore/basis/orbit.h>
#include <gemstore/param/argset.h>

#include <complex.h>

/* Complex sample of the same 50-point half-range Hermite grid.
 * The nodes live in cintegral.c. The Gaussian basis itself stays real. */
typedef double complex (*cpotential_t)(double x, void *ctx);

/* Coordinate GEM matrix element of a complex radial function. */
complex integral_nlr_hamilton_c(
    orbit_nlr_t wfn,
    cpotential_t pot,
    double node_factor,
    const argsOrbit_t *args_bra,
    const argsOrbit_t *args_ket,
    void *ctx);

/* ∫_0^∞ r^n exp(−b11 r²) pot(r) dr, with pot complex.
 * Same weight as integral_exp_rn. Not a GRnlr integral. */
complex integral_exp_rn_c(cpotential_t pot, double b11, int n, void *ctx);

#endif
