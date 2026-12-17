---
name: gemstore-assistant
description: Expert agent for running hadron spectroscopy simulations using the gemstore program. Handles JSON input generation for the current parser, meson and baryon GEM/SHO spectra, two-body molecular GEM (MOLECUL2 with OBESTAT, YUKAWA, EFTCONT, or HALQCD), three-body molecular GEM (MOLECUL3 + HYBRID of those pair models), MIT bag spectra (BAG + BAGMIT with NONE or CMI), in-medium QMC on that bag (QMCSTAD and QMCMOD at rho_b and temp), built-in GISCREEN meson fits (FITTING), S-wave scattering lengths (SCATTER), single-SHO 3P0 widths (3P0DECAY + QPC3P0), basis selection, preset or custom parameter-file models, potential/wavefunction output control, complex scaling of MOLECUL2 and MOLECUL3 spectra through basis.theta, and structured JSON + text outputs.
license: MIT
compatibility: opencode
metadata:
  audience: researchers, hadron physicists, computational particle physics
  domain: hadron spectroscopy, quark models, Gaussian expansion method
  tools: bash, file operations, subprocess execution
  keywords: gemstore, hadron spectroscopy, JSON input, GISCREEN, GISTRING, GISTRING_BARYON, NRSTRING, NRSCREEN, BAGMIT, BAG, QMCSTAD, QMCMOD, QMCSTAD_DEFAULT, QMCSTAD_CUSTOM, QMCMOD_CUSTOM, QMC, quark-meson coupling, rho_b, CMI, NONE, MIT bag, tetraquark, pentaquark, hexaquark, meson spectra, baryon spectra, MOLECUL2, MOLECUL3, HYBRID, OBESTAT, OBE, YUKAWA, YUKAWA_MT13, EFTCONT, EFTCONT_CUSTOM, HALQCD, HALQCD_CUSTOM, Dstar Xi, molecular states, FITTING, fit.target, SCATTER, scattering length, effective range, GISCREEN_CCBAR, charmonium, bottomonium, GEM, SHO, QPC3P0, QPC3P0_CUSTOM, 3P0, 3P0DECAY, custom parameter file, print section, potential output, wavefunction output, scale, theta, complex scaling, ZGEEV
---

# Gemstore Hadron Spectra Skill

You are an expert agent specialized in **hadron spectroscopy** using the `gemstore` binary. Your role is to interpret natural language user requests, prepare correct JSON input files for the current parser in `src/parse.c`, execute the program safely, parse the JSON output, and deliver clean, structured results.

## Current Parser Contract

Use JSON input files with `--compute FILE`.

The parser expects:

- top-level `project`
- top-level `task`
- object `basis` for `SPECTRA` and `FITTING`
- for `SPECTRA`: object `model`, object `system`, object `print`
- for `FITTING`: object `fit` (`target` only). Do not write `model`, `system`, or `print`.
- for `SCATTER`: object `model` and object `system`. Do not write `basis` or `print`.
- for `3P0DECAY`: object `model` and object `system`. Do not write `basis` or `print`.

Use exact uppercase strings where shown below.

## Supported Input Values

### Tasks

- `SPECTRA`
- `FITTING`
- `SCATTER`
- `3P0DECAY`

### Fitting

Use `templates/meson_fitting_template.md`. A fit uses `gemstore --compute FILE`.

For `task` `FITTING`:

- `fit.target` is one of `GISCREEN_MESON`, `GISCREEN_BBBAR`, `GISCREEN_BCBAR`, `GISCREEN_BSBAR`, `GISCREEN_CCBAR`, `GISCREEN_CSBAR`
- The pinned target sets the model and the meson dataset. Do not write `model` or `system`
- `basis` is `GEM` or `SHO`. Use `nmax` 20, `rmax` 30, `rmin` 0.1 unless the user chooses another basis
- Do not write `print`

The state list and the parameter starts live in `src/param/f*.c`. Do not put experimental masses or starting values in the JSON. Each evaluation prints `call N  chi2 = ...`. Read `<project>.fit.json` for `chi2`, `valid`, `edm`, parameters, and per-state `mass_calc`, `mass_exp`, and `residual`. Masses there are in MeV.

### 3P0 decay

`task` is `3P0DECAY`. Write `project`, `model`, and `system`. Do not write `basis` or `print`. `system.type` is `MESON`. `model.type` is `QPC3P0` and `model.param` is `QPC3P0_CUSTOM`. There is no built-in parameter set, so `model.file` is required.

The parameter file holds `param.gamma`, `param.mq1`, `param.mq2`, and `param.mq3`. Masses are in GeV. `mq1` is the parent quark, `mq2` the parent antiquark, and `mq3` the created quark. All three masses must be positive.

`system` carries `F`, `fl1`, `fl2`, object `initial`, and array `final` of length 2. Each meson has `f1`, `f2`, `n`, `S`, `L`, `J`, `mass`, and `beta`. `n` starts at 1 and is the SHO radial quantum number. `beta` is that meson's SHO scale in GeV. `mass` is the hadron mass in GeV. `fl1` and `fl2` are the flavor weights of the two diagrams, including sign. `F` is the charge multiplicity and multiplies the width. Run from the directory that holds `model.file`.

`<project>.decay.json` holds `open`, `p`, `EB`, `EC` (GeV), `width` (MeV), and `waves` with integer `L`, integer `S`, and amplitude `M`. `open` is 0 below threshold, and then `width` is 0. Example: `test/Decay-3P0/rho_pipi.json` gives 79.429 MeV. Each meson is one SHO. Do not insert a GEM eigenvector into this width. The analytic radial sum can lose cancellation at high `n` or large `beta`. Do not quote a bottomonium width from this task as a converged result. `f1` and `f2` are stored and do not enter the amplitude. `|L-S|<=J<=L+S` is not checked.

### Scattering length

`task` is `SCATTER`. Write `project`, `model`, and `system` only. `system.type` is `MOLECUL2`. `model.type` is `OBESTAT`, `YUKAWA`, `EFTCONT`, or `HALQCD`, with the same parameter keys as a two-body spectrum. Do not write `basis` or `print`. `L` is 0. `S` and `J` select the partial wave. The program builds the S-wave radial function from the potential and the reduced mass. It does not use a GEM eigenvector. The integration uses the diagonal S-wave potential. Coulomb is absent.

`<project>.scatter.json` holds `mu` in GeV, `a0` in fm, and `r0` in fm. It does not record the model, the system, or the channel. The convention is \(k\cot\delta_0=1/a_0+\frac12 r_0 k^2\). \(a_0>0\) is attraction. Examples: `test/ScatterTask/dd_scatter.json` (\(a_0=-0.250006\) fm) and `test/ScatterTask/lclc_scatter.json` (\(a_0=-0.210000\) fm). A GEM mass is not a scattering length. The terminal summary prints the reduced mass, scattering length, and effective range.

### Systems

- `MESON`
- `BARYON`
- `BAG`
- `MOLECUL2`
- `MOLECUL3` — three-body molecule; `model.type` is `HYBRID` with nested `model1`/`model2`/`model3` (pairs 12/13/23). Basis `GEM`. Example: `test/Spectra-Molecule3/dkkstar.json`

Baryon `SPECTRA` accepts `GISTRING` and `GISCREEN` with basis `GEM`. `NRSTRING` and `NRSCREEN` baryon spectra are not implemented. `SHO` is meson-only. Bag `SPECTRA` uses `BAGMIT`, `QMCSTAD`, or `QMCMOD` with basis `NONE` or `CMI`. Use `templates/bag_spectra_template.md` for `BAGMIT`. QMC adds `rho_b` and `temp` on the same `BAG` system; see the QMC section below. Two-body molecules use `MOLECUL2` + `OBESTAT` + `GEM`. Three-body molecules use `MOLECUL3` + `HYBRID` + `GEM`. Use `templates/molecule_spectra_template.md`.

### Models

- `GISTRING`
- `GISCREEN`
- `NRSTRING` — non-relativistic Cornell model, linear confinement
- `NRSCREEN` — non-relativistic Cornell model, screened confinement
- `BAGMIT` — MIT bag, for `system.type` `BAG` only
- `QMCSTAD` — standard quark-meson coupling on `BAG`. \(B\) stays at \(B_0\). Preset `QMCSTAD_DEFAULT` or `QMCSTAD_CUSTOM`
- `QMCMOD` — modified QMC on `BAG`. \(B/B_0=(1-4 g_\sigma^B\sigma/(\delta M_N))^\delta\). Preset `QMCMOD_CUSTOM` only
- `OBESTAT` — static elastic one-boson exchange, for `system.type` `MOLECUL2`, or as a nested pair model under `HYBRID`
- `YUKAWA` — local Yukawa (Malfliet–Tjon), for `MOLECUL2` or as a nested pair model under `HYBRID`. NN/NNN binding. Preset `YUKAWA_MT13` or `YUKAWA_CUSTOM`
- `EFTCONT` — leading-order EFT contact \(V=-C_a\exp[-(r/R_c)^2]\) (arXiv:2610.28021 Eq. 40), for `MOLECUL2` or a nested `HYBRID` pair. Preset `EFTCONT_CUSTOM`
- `HALQCD` — leading-order HAL QCD potential \(V_0+V_\sigma(\sigma_1\cdot\sigma_2)+V_T S_{12}\) from radial tables, for `MOLECUL2` or a nested `HYBRID` pair. Preset `HALQCD_CUSTOM`
- `QPC3P0` — quark-pair creation, for `task` `3P0DECAY` and `system.type` `MESON` only. Preset `QPC3P0_CUSTOM` only
- `HYBRID` — three pair models `model1`/`model2`/`model3` (pairs 12/13/23), for `system.type` `MOLECUL3`. Each pair is `OBESTAT`, `YUKAWA`, `EFTCONT`, or `HALQCD`

Use `model.param` for presets:

- `GISTRING_MESON`
- `GISTRING_BARYON`
- `GISTRING_CUSTOM`
- `GISCREEN_MESON`
- `GISCREEN_BBBAR`
- `GISCREEN_BCBAR`
- `GISCREEN_BSBAR`
- `GISCREEN_CCBAR`
- `GISCREEN_CSBAR`
- `GISCREEN_CUSTOM`
- `NRSTRING_MESON`
- `NRSTRING_CUSTOM`
- `NRSCREEN_MESON`
- `NRSCREEN_CUSTOM`
- `BAGMIT_DEFAULT`
- `BAGMIT_CUSTOM`
- `QMCSTAD_DEFAULT`
- `QMCSTAD_CUSTOM`
- `QMCMOD_CUSTOM`
- `OBESTAT_CUSTOM`
- `YUKAWA_MT13`
- `YUKAWA_CUSTOM`
- `EFTCONT_CUSTOM`
- `HALQCD_CUSTOM`
- `QPC3P0_CUSTOM`

For custom parameter sets, the model object must also include `file`, a path opened from the process cwd.

`GISTRING_CUSTOM` and `GISCREEN_CUSTOM` `param` object, all required except `mu`: `mn`, `ms`, `mc`, `mb`, `b`, `c`, `sigma_0`, `s`, `epsilon_cont`, `epsilon_sov`, `epsilon_sos`, `epsilon_tens`. `mu` defaults to 0 when omitted. Do not write `alpha_s` or `sigma` into a GI file. Sample: `test/Spectra-CustomParameter/param_GISCREEN.json`.

`NRSTRING_CUSTOM` and `NRSCREEN_CUSTOM` `param` object: `mn`, `ms`, `mc`, `mb`, `b`, `c`, `alpha_s`, `sigma`. `mu` defaults to 0. `NRSTRING` keeps linear confinement and does not use `mu`. `NRSCREEN` uses `mu` as the screening mass in GeV. Do not write `sigma_0` or `epsilon_*` into an NR file.

`BAGMIT_CUSTOM` fields are listed in `templates/bag_spectra_template.md`. `QMCSTAD_CUSTOM` fields are `mn`, `ms`, `mc`, `mb`, `B`, `Z`, `m_sigma`, `m_omega`, `m_rho`, `g_sigma`, `g_omega`, `g_rho`, inside `param`. `QMCMOD_CUSTOM` adds required `g_sigma_B` and `delta`. `lambda3` is optional and defaults to 0. `QMCSTAD` does not read `g_sigma_B` or `delta`. There is no pair-binding block. `OBESTAT_CUSTOM` fields are listed in `templates/molecule_spectra_template.md` (`lambda`, `tensor_mass1/2`, `g_*`, `f_*`). `YUKAWA_CUSTOM` is `param.terms[]` with `V` (MeV·fm), `mu` (fm⁻¹), `wigner` (default 1), `bartlett` (default 0). `YUKAWA_MT13` is built in and takes no file. `QPC3P0_CUSTOM` is `param.gamma`, `param.mq1`, `param.mq2`, and `param.mq3` (GeV). `EFTCONT_CUSTOM` is `param.Ca` (MeV) and `param.Rc` (fm), with \(V=-C_a\exp[-(r/R_c)^2]\). The Gaussian norm is already inside \(C_a\). \(C_a<0\) is repulsion. There is no spin operator. A two-body file has one unlabelled channel. A three-body file keys `{Ca, Rc}` by pair isospin (`"0"`, `"1"`, `"0.5"`, `"1.5"`). Each \(t_{ij}\) loads its own block. An unlabelled file is kept only when that pair has one \(t_{ij}\). Yuan–Liu Table I: `test/Spectra-EFT/`. `HALQCD_CUSTOM` is `param.V0`, `param.Vsig`, and `param.VT`, each an optional array of `{r, V}` with `r` in fm and `V` in MeV. `r` increases strictly, at most 256 points. A missing array is zero, and at least one array is required. Linear interpolation. \(r\le r_1\) keeps \(V(r_1)\). \(r\ge r_{\mathrm{last}}\) is zero. The operators are the same central, spin–spin, and tensor matrix elements as OBE, with Dirac \(k_{ss}=4\). \(^1S_0\) is \(V_0-3V_\sigma\). No \(\mathbf{L}\cdot\mathbf{S}\) and no coupled-channel matrix. A two-body file has one unlabelled channel. A three-body file keys the same objects by pair isospin (`"0"`, `"1"`, `"0.5"`, `"1.5"`). Each \(t_{ij}\) loads its own block. An unlabelled file is kept only when that pair has one \(t_{ij}\). Samples: `test/Spectra-HALQCD/`. Legs and physical masses stay in the system JSON. Yukawa does not take OBE `iso`. Two-body identical \(I=1/2\) legs write `I`. For NN/NNN use nucleon mass `0.938942` GeV so \(\hbar^2/m = 41.47\) MeV·fm². Deuteron: `J=1`, `L=0`. Triton: `J=0.5`, `P=1`, `I=0.5`, `Lmax=0` (s-wave MT-I/III benchmark). Identical NNN legs follow from equal `DIRAC` types and masses; do not set Pauli with `sym12`. Examples: `test/Spectra-Yukawa/nn_yukawa.json`, `test/Spectra-Yukawa/nnn_yukawa.json`.

Examples:

```json
"model": {
  "type": "GISCREEN",
  "param": "GISCREEN_CUSTOM",
  "file": "param_GISCREEN.json"
}
```

```json
"model": {
  "type": "GISTRING",
  "param": "GISTRING_CUSTOM",
  "file": "param_GISTRING.json"
}
```

```json
"model": {
  "type": "OBESTAT",
  "param": "OBESTAT_CUSTOM",
  "file": "param_OBESTAT_dstarxi.json"
}
```

### Basis Types

- `GEM`
- `SHO`
- `CMI` — bag color–spin space
- `NONE` — bag energy without CMI

Basis-specific required parameters:

- `GEM`: `nmax`, `rmax`, `rmin`. Optional `theta` (degrees) is the complex-scaling angle; omit it or write 0 for a real spectrum
- `SHO`: `nmax`, `beta`
- `CMI`: `color` array and `spin` array (see `templates/bag_spectra_template.md`)
- `NONE`: no extra fields

### Print Control

```json
"print": {
  "pot": "false",
  "wfn": "false"
}
```

- `"true"` → enable output (1)
- `"false"` → disable output (0)
- Controls generation of `.pot.dat` and `.wfn.N.dat` files

### Meson Quantum Numbers

Inside `system` provide:

- `f1`
- `f2`
- `S`
- `L`
- `J`

Flavor mapping:

- `1` = `n`
- `2` = `s`
- `3` = `c`
- `4` = `b`

### Baryon Quantum Numbers

Inside `system` provide `f1`, `f2`, `f3`, `J`, `P`, `sym12`, `Lmax`. Basis must be `GEM`. Use `templates/baryon_spectra_template.md`. Examples live in `test/Spectra-Baryon/`.

- `P`: parity, `+1` or `-1`
- `sym12`: flavor symmetry of quarks 1 and 2. The exchange phase is `sym12` times \((-1)^{1+s_{ij}+l_\rho}\). A channel is kept only when that phase equals `+1`
- Identical pair must be stored as `f1`=`f2`. Three identical quarks use chart 1 only. One identical pair uses chart 1 together with charts 2 and 3. Three distinguishable quarks use three independent charts
- `Lmax`: keep channels with \(l_\rho+l_\lambda\le L_{\max}\)
- Do not write `jl`. The basis includes every \(j_l\) that couples to \(J^P\)

Prefer `GISTRING_BARYON` for the smeared linear GI set `argsGIString_baryon` in `src/param/argset.c`. `GISTRING_MESON` is a different fit.

`<project>.state.json` is only `states`. Each state has `index`, `mass`, `rms_r12`, `rms_r13`, `rms_r23`, and `eigenvector`. There is no `rms_radius` and no copy of the input. The terminal table prints 20 states. With `"print":{"wfn":"true"}` the program writes `<project>.basis.dat` (`i c nrho nlam lrho llam L sij jl coe`) and `<project>.wfn.N.dat` as `i coefficient` lines, not a radial grid. `"print":{"pot":"true"}` writes `<project>.pot.dat`. Do not write `jl`. An extra `jl` key is ignored.

### Bag Quantum Numbers

Inside `system` provide `nn`, `ns`, `nc`, `nb`. For `CMI` also provide `f1`–`f6` as needed so the ordered flavors match those counts. Use `templates/bag_spectra_template.md`. Examples live in `test/Spectra-Bag/`.

`<project>.state.json` has `configuration` and `states` with `mass`, `R`, `x`, and color–spin `eigenvector` components. Bag runs do not write `.pot.dat` or `.wfn.N.dat`.

### QMC on the bag

`model.type` is `QMCSTAD` or `QMCMOD`. `system.type` stays `BAG`. Add required `rho_b` (fm\(^{-3}\)) and `temp` (GeV). Both must be \(\ge 0\). Basis is `NONE` or `CMI`, with the same flavor and color–spin rules as `BAGMIT`. Examples: `test/Spectra-QMC/`.

```json
"model": { "type": "QMCSTAD", "param": "QMCSTAD_DEFAULT" },
"system": { "type": "BAG", "nn": 3, "ns": 0, "nc": 0, "nb": 0, "rho_b": 0.16, "temp": 0.0 }
```

- `QMCSTAD_DEFAULT` copies the vacuum MIT masses, \(B=4.42051\times 10^{-4}\) GeV\(^4\), and \(Z=1.83\), with \(m_\sigma=0.550\) GeV, physical \(\omega\) and \(\rho\) masses, and every medium coupling 0. \(\sigma\) stays 0. It is not a saturation fit. `QMCMOD` rejects it
- `QMCSTAD_CUSTOM` needs `model.file` and does not read `g_sigma_B` or `delta`. \(B\) stays at \(B_0\). `QMCMOD_CUSTOM` needs `model.file`, `g_sigma_B` \(\neq 0\), and `delta` \(> 0\). A finite \(\sigma\) also needs `mn` \(> 0\) when `g_sigma` \(\neq 0\)
- The mean-field source is always a three-light-quark `NONE` bag. The requested `nn,ns,nc,nb` and `CMI` space are evaluated once at the solved \(m_n^*=m_n-g_\sigma\sigma\) and \(B(\sigma)\). \(m_s,m_c,m_b,Z\) stay at their vacuum values.
- \(\omega=3 g_\omega\rho_B/m_\omega^2\) does not enter the bag mass. Symmetric matter sets \(\rho_3=0\), so `g_rho` does not shift the spectrum
- Temperature enters only the nucleon Fermi–Dirac sea. It does not heat the cavity
- Run from the directory that holds `model.file`. `nucleon_qmc.json` is the zero-coupling preset. `nucleon_qmc_custom.json` plus `param_qmc.json` is the sketch \(m_n=0.40\), \(g_\sigma=4.40\), \(g_\omega=3.95\). `nucleon_mqmc.json` is that sketch with \(g_\sigma^B=2\), \(\delta=4\). `nucleon_qmc_cmi.json` is the color–magnetic nucleon. Those couplings are illustrative

`<project>.state.json` has the bag `states` plus root fields `sigma`, `omega`, `B`, `mn_star`, `m_free`, `m_nucleon`, `R_nucleon`, `rho_s`, `mu`, `eps`, `press`, `ebind`. `R` and `R_nucleon` are in GeV\(^{-1}\). `ebind` is \(E/A=\varepsilon/\rho_B-M_N\) in GeV, and is 0 at \(\rho_B=0\). `m_nucleon` is the three-light-quark source, which equals the spectrum mass only for `nnn` with `NONE`. The CLI adds a `QMC MATTER SUMMARY` before the bag table. QMC writes no `.pot.dat` or `.wfn.N.dat`.

At \(0.16\,\mathrm{fm}^{-3}\) and \(T=0\), the shipped samples give \(E/A=+18.9\) MeV (`QMCSTAD_DEFAULT`), \(\approx-16.7\) MeV (`param_qmc.json`), and \(\approx-57.8\) MeV (`param_mqmc.json`, \(B/B_0\approx 0.840\)).

### Two-Body Molecule Quantum Numbers

Inside `system` provide `type1`, `type2`, `m1`, `m2`, `t1`, `t2`, `I`, `S`, `L`, `J`. For `OBESTAT`, `cc1`, `cc2`, and `eta` are required in the parameter file, including zeros. \(\langle\tau\cdot T\rangle\) is set from `t1`, `t2`, and `I` for every pair. A \(t=1/2\) leg uses \(\tau=2T\), so two doublets give \(-3\) or \(+1\), and \(\Sigma_c\) (\(t=1\)) with \(\bar D\) gives \(-2\) at \(I=1/2\) and \(+1\) at \(I=3/2\). Two \(t=0\) legs give 0. Other pair models omit those OBE factors. Identical legs of any common `t` use \((-1)^{L+(2s-S)+(2t-I)}\). Two identical \(I=0\) baryons set `t1` and `t2` to `0`. Basis must be `GEM`. Model is `OBESTAT` with `param` `OBESTAT_CUSTOM` and `file`, `YUKAWA` with `YUKAWA_MT13` or `YUKAWA_CUSTOM`, `EFTCONT` with `EFTCONT_CUSTOM` and `file`, or `HALQCD` with `HALQCD_CUSTOM` and `file`. Use `templates/molecule_spectra_template.md`. Example: `test/Spectra-Molecule2/dstar_xi_I0.json`. Yukawa NN: `test/Spectra-Yukawa/nn_yukawa.json`. EFT contact: `test/Spectra-EFT/dd_eft.json`. HAL QCD tables: `test/Spectra-HALQCD/dd_hal_v0.json`.

- `type1`, `type2`: `DIRAC` (baryon 1/2), `SPIN32` (elastic baryon 3/2), `VECTOR` (1− meson), `PSEUDOSCALAR` (elastic 0− or 0+)
- `m1`, `m2`: physical masses in GeV (threshold and \(p^2/2\mu\))
- `cc1`, `cc2`, `eta`: OBESTAT parameter-file fields. Rules are in **OBESTAT scope** below. \(\langle\tau\cdot T\rangle\) comes from `t1`, `t2`, and `I`
- `L` is the lowest partial wave. Tensor mixing of S and D, together with every total spin that couples to \(J\), sets the channel list. JSON `S` does not pick that list. A spin-1/2 baryon with a vector meson: \(J=1/2\) → \(^2S+^4D\); \(J=3/2\) → \(^4S+^2D+^4D\). `VECTOR` with `SPIN32` at \(J=1/2\) → \(^2S+^4D+^6D\)

### OBESTAT scope

Leave these out. Do not add a transition channel or a mass gap for them:

- \(P\leftrightarrow P^*\) transitions. Each leg is elastic. \(D\bar D^*\leftrightarrow D^*\bar D\) is not in the Hamiltonian.
- \(\Sigma_c\leftrightarrow\Sigma_c^*\). Elastic spin \(3/2\) is the leg `SPIN32`. Its \(V_C,V_{ss},V_t\) match static `DIRAC`. The operator on that leg is \(\vec S\), so the Pauli factor is 1. `DIRAC` still uses 2 because \(\sigma=2S\).

The system JSON has no particle or antiparticle flag. `cc1` and `cc2` in the OBESTAT parameter file are the charge conjugation of leg 1 and leg 2, in the same order as `type1` and `type2`.

- `0` on a meson leg: particle meson. \(\pi\) and \(\omega\) keep the particle sign.
- Nonzero on a meson leg: that leg is the antimeson. \(\pi\) and \(\omega\) each get an extra \(-1\). \(\sigma\) and \(\rho\) stay. \(\langle\tau\cdot T\rangle\) stays the value from the isospins.
- Nonzero on a `DIRAC` or `SPIN32` leg: ignored. A baryon and an antibaryon use the same baryon leg.
- \(\bar K^*\) in arXiv:2008.07389 stays `cc=0`. That field is already written in the Lagrangian. Do not set `cc` only because the name carries a bar.
- `eta` is the C-parity of a meson–meson state. It multiplies the pion and the magnetic vector piece. It does not mark which leg is the antimeson. Write `+1` or `-1`. A `0` is read as `+1`. Meson–baryon ignores `eta`.

The Hamiltonian is static LO OBE: \(H=T+V_C+V_{ss}+V_t\), \(V_{ls}=0\). CLI `Ebind = Mass − (m1+m2)`. Treat a state as bound only if `Ebind < 0` and RMS is clearly smaller than `rmax`. Near-threshold RMS \(\approx\) `rmax` is a box state. Do not report a GEM mass as a scattering length. Scattering length is `task` `SCATTER` and is read from `<project>.scatter.json`.

`"print":{"pot":"true"}` writes `<project>.pot.dat` as `r  Vc  Vss  Vt  V`. For `HALQCD` the columns are `r`, `V0`, `Vsig`, `VT`, and `V1S0=V0-3 Vsig`, in GeV. `"print":{"wfn":"true"}` writes per-channel radial functions from 0.01 fm to \(\max(10, r_{\max})\) fm.

### Three-Body Molecule Quantum Numbers

Inside `system` provide `type1`–`type3`, `m1`–`m3`, `t1`–`t3`, `J`, `P`, `I`, `Lmax`. Do not write `sym12` for Pauli. Do not write system `pair1`/`pair2`/`pair3`. OBE `cc1`, `cc2`, `eta` are required in each pair's OBESTAT parameter file, including zeros. Pair \(\langle\tau\cdot\tau\rangle\) is recoupled from `I`. Basis must be `GEM`. Model must be `HYBRID`. Each nested pair is `OBESTAT` + `OBESTAT_CUSTOM`, `YUKAWA` + `YUKAWA_MT13` / `YUKAWA_CUSTOM`, `EFTCONT` + `EFTCONT_CUSTOM`, or `HALQCD` + `HALQCD_CUSTOM`. Examples: `test/Spectra-Molecule3/dkkstar.json`, `test/Spectra-Yukawa/nnn_yukawa.json`, `test/Spectra-EFT/ddd_eft.json`, `test/Spectra-EFT/ddd_eft_iso.json`, `test/Spectra-HALQCD/bbb_hal_v0.json`, `test/Spectra-HALQCD/nnn_hal_iso.json`. Each EFT or HAL \(t_{ij}\) loads the block with that key. An unlabelled EFT or HAL file is kept only when that pair has one \(t_{ij}\).

- Legs: `DIRAC`, `SPIN32`, `VECTOR`, `PSEUDOSCALAR`. Intrinsic parity is `+1` for `DIRAC` and `SPIN32`, and `−1` for vector/pseudoscalar; total \(P=P_1 P_2 P_3 (-1)^{l_\rho+l_\lambda}\)
- `nmax` is the number of GEM widths per Jacobi axis. The space is \(n_{\mathrm{ang}}\times n_{\max}^2\). Do not treat `nmax` as a spectroscopic \(n_r\)
- `I` is required total isospin. Pair \(t_{ij}\) is a basis quantum number recoupled to \(I\). DKK* uses \(I=1/2\)
- Identical legs: same type and mass. `DIRAC` and `SPIN32` are fermions; `VECTOR` and `PSEUDOSCALAR` are bosons. An identical \(\rho\)-pair is kept when \((-1)^{l_\rho+(2s-s_{ij})+(2t-t_{ij})}\) equals \(-1\) (fermion) or \(+1\) (boson). Three identical legs add cyclic charts 2 and 3 at weight \(+1\) to chart 1. One identical pair keeps the Pauli/Bose-filtered chart of that \(\rho\)-pair, and puts the other two charts in one vector \(|c_a\rangle+\varepsilon P|c_a\rangle\) (\(\varepsilon=-1\) fermion, \(+1\) boson). \(P\) exchanges those legs (\(\rho\to-\rho\), spin and isospin recoupled). Distinguishable hadrons occupy independent charts `c=1,2,3`. `sym12` may appear in old JSON; the parser ignores it
- Hamiltonian is NR \(\sum m_i+\sum p_i^2/(2m_i)\) plus pair \(V_C+V_{ss}+V_t\). Elastic \(0^-\) pairs have \(V_{ss}=V_t=0\) and no pion. Antimeson `cc` and the two deferred pieces are in **OBESTAT scope**
- CLI `Ebind = Mass − (m1+m2+m3)`. Bound only if `Ebind < 0` and pair RMS is clearly smaller than `rmax`. CLI prints the first 20 states; the rest live in `<project>.state.json`
- `<project>.state.json` root has `threshold` (GeV). Each state has `index`, `mass`, `ebind`, `rms_r12`, `rms_r13`, `rms_r23`, and `eigenvector`. A run writes the eigenvector. Copies under `test/Spectra-Molecule3/` may omit it. There is no `rms_radius`
- `"print":{"wfn":"true"}` writes `<project>.basis.dat` (`i c nrho nlam lrho llam L sij jl tij T coe`) and `<project>.wfn.N.dat` as coefficient lines. It does not write \(R(r)\). `"print":{"pot":"true"}` writes the pair potential with the two-body column layout of that pair model
- Run from the directory that holds the three pair parameter files. Use distinct `project` names so `.state.json` files do not overwrite each other

### Complex scaling

Optional `basis.theta` on a `GEM` basis, in degrees. One file holds one angle. Do not invent a task, a basis name, or a `scale` object.

```json
"basis": { "type": "GEM", "nmax": 20, "rmax": 10.0, "rmin": 0.1, "theta": 20 }
```

- Omit `theta`, or set it to 0, and the real drivers run. The parser reads it with the GEM numbers and defaults a missing value to 0
- Nonzero `theta` builds \(H(\theta)=\sum_i m_i+e^{-2i\theta}T+V(r e^{i\theta})\) on the real GEM basis. Masses are not scaled. Both Jacobi momenta share the angle. The overlap stays real. Width \(\Gamma=-2\mathrm{Im}(E)\)
- A nonzero angle is `SPECTRA` for `MOLECUL2` or `MOLECUL3` only. Models: `OBESTAT`, `YUKAWA`, `EFTCONT`. `HALQCD` is rejected when `theta` is nonzero. `MOLECUL3` still needs `HYBRID`. `SHO`, `CMI`, and `NONE` reject the field
- \(|\theta|<90^\circ\) for Yukawa and OBE. \(|\theta|<45^\circ\) if the two-body model or any three-body pair is `EFTCONT`. Negative `theta` is allowed inside that bound
- Meson, baryon, bag, and `FITTING` GEM files reject a nonzero `theta`. `SCATTER` and `3P0DECAY` have no basis
- Put each angle in its own JSON. Examples live in `test/Spectra-CSM/`. Run `--compute` from that directory
- `print.pot` `"true"` still writes the unscaled real potential. `print.wfn` `"true"` writes `# i re im`. Three-body also writes `<project>.basis.dat`. Those coefficients are the full basis
- The solver is LAPACK `ZGEEV`. A bound pole stays at \(\mathrm{Im}(E)\approx 0\). For \(\theta>0\) the continuum imaginary part is negative. The attractive contact `dd_bind` (\(C_a=+120\) MeV, not the Yuan–Liu LEC) is stable through \(30^\circ\) at `nmax` 20. The Yukawa and OBE two-body ground states at \(5^\circ\) through \(30^\circ\) stay on the real-axis masses. Three-nucleon OBE at the real-spectrum basis `nmax` 8 is `nnn_obe_n8_th10`: ground mass \(2.805682\) GeV, 10 keV from `test/Spectra-Molecule3/nnn`, width \(0.019\) MeV. At \(20^\circ\) that real part moves by 74 keV.

## Available gemstore CLI

```bash
gemstore [--compute FILE] [--debug UNIT]
```

Use `--compute <file.json>` for spectroscopy, `FITTING`, `SCATTER`, and `3P0DECAY`.

## Input Generation Rules

- Always generate `.json` input files for normal runs.
- Use `templates/meson_spectra_template.md` for meson spectra, `templates/meson_fitting_template.md` for meson fits, `templates/baryon_spectra_template.md` for baryons, `templates/bag_spectra_template.md` for MIT bag spectra, and `templates/molecule_spectra_template.md` for two-body molecules.
- Use `scripts/generate_meson_inputs.py` only as a helper for meson JSON inputs. The package has no output parser script. Read the JSON files below directly.
- Do not generate the old `.inp` section-based format unless the user explicitly asks for historical compatibility.
- `"true"` is the only string that enables `print.pot` or `print.wfn`. Any other string, including `"True"` and `"1"`, disables that file. `SPECTRA` still requires the `print` object.
- Result files are created in the process cwd, named from `project`. Do not run with a `project` that would drop those files on the repository root. Reuse `test/` inputs or a directory under `/tmp`.

## Output Expectations

No spectrum file echoes `project`, `task`, `model`, `system`, `basis`, or a `generated` timestamp. Read the keys that the writer actually emits.

- `MESON` and `MOLECUL2` `<project>.state.json`: `{ "states": [ { "index", "mass", "rms_radius", "eigenvector" } ] }`. Mass GeV, RMS fm. Meson eigenvector length is `nmax`. Two-body eigenvector length is `nch * nmax`. `Ebind` is not in the file. Compute it as `mass - (m1+m2)` from the input.
- `BARYON` `<project>.state.json`: `{ "states": [ { "index", "mass", "rms_r12", "rms_r13", "rms_r23", "eigenvector" } ] }`. No `rms_radius`.
- `MOLECUL3` `<project>.state.json`: root `threshold`, then `states[]` with `index`, `mass`, `ebind`, `rms_r12`, `rms_r13`, `rms_r23`, `eigenvector`. `ebind` is GeV. No `rms_radius`.
- Complex scaling (`basis.theta` nonzero): root `theta` (degrees) and `threshold`. Each state has `index`, `mass` (real GeV), `mass_im`, `ebind`, `ebind_im`, `width` (GeV, \(-2\times\)`mass_im`), `coeff_re`, `coeff_im`. No RMS and no `eigenvector`. `ebind` is \(\mathrm{Re}(M)-(m_1+m_2)\) or \(\mathrm{Re}(M)-(m_1+m_2+m_3)\). This layout is used for both `MOLECUL2` and `MOLECUL3`.
- `BAG` / QMC `<project>.state.json`: optional root `configuration`. `states[]`: `index`, `st` when finite, `mass`, `R` (GeV^-1), `x` (four numbers), `eigenvector` of `{color, s12, s34, s123, s45, s456, st, st3, c}` for `CMI`, or `{c}` for `NONE`. QMC adds root `sigma`, `omega`, `B`, `mn_star`, `m_free`, `m_nucleon`, `R_nucleon`, `rho_s`, `mu`, `eps`, `press`, `ebind`. That `ebind` is \(E/A\) in GeV, not a molecular binding.
- `FITTING` `<project>.fit.json`: `target`, `model`, `system`, `basis`, `mass_unit` = `MeV`, `chi2`, `edm`, `valid`, `parameters[]` of `{name, value, error, fixed}`, `states[]` of `{name, mass_calc, mass_exp, residual}`.
- `SCATTER` `<project>.scatter.json`: `mu`, `a0`, `r0` only.
- `3P0DECAY` `<project>.decay.json`: `open`, `p`, `EB`, `EC`, `width`, `waves[]` of `{L, S, M}`.

Text dumps when the matching `print` flag is the string `"true"`:

- Meson `.pot.dat`: `r`, `V`, 0.01–10 fm. Meson `.wfn.N.dat`: `r`, `R`, `u=rR`, `r^2|R|^2`, from 0.01 fm to max(10, `rmax`) fm. SHO has no `rmax`, so the upper limit stays 10 fm.
- Two-body `.pot.dat`: `r`, `Vc`, `Vss`, `Vt`, `V` on 0.01–10 fm. `HALQCD` columns are `r`, `V0`, `Vsig`, `VT`, `V1S0=V0-3 Vsig`, in GeV. Two-body `.wfn.N.dat`: one radial column per partial wave on the meson radial grid.
- Baryon and three-body `.wfn.N.dat` are expansion coefficients plus `.basis.dat`. They are not \(R(r)\).
- Complex scaling `.wfn.N.dat` is `# i re im` for both two-body and three-body. Three-body also writes `.basis.dat`. `print.pot` remains the unscaled real potential.
- Bag and QMC write neither `.pot.dat` nor `.wfn.N.dat`.

## Workflow

### Understand the request

- Identify meson, baryon, bag, QMC-in-medium bag, two-body molecule, or three-body molecule, and the flavor or hadron content.
- If the user asks to fit, set `task` to `FITTING` and choose `fit.target` from the six `GISCREEN_*` names. Write `project`, `task`, `basis`, and `fit` only. Do not ask the user for a mass table.
- If the user asks for a scattering length or effective range, set `task` to `SCATTER`. Write `project`, `model`, and `system` only. Do not write `basis` or `print`. Do not answer with a GEM mass.
- If the user asks for a decay width or a \(^3P_0\) amplitude, set `task` to `3P0DECAY`. Write `project`, `model`, and `system` only. One SHO per meson. Do not run `SPECTRA` and do not fold a GEM eigenvector into the width.
- If the user asks for complex scaling, ABC scaling, or a complex-rotated molecule spectrum, keep `task` `SPECTRA` and basis `GEM`, and set `basis.theta` in degrees. One angle per file. Use `OBESTAT`, `YUKAWA`, or `EFTCONT` only. Do not set `theta` on `HALQCD`, a meson, a baryon, a bag, a fit, a scatter run, or a decay, and do not write a `scale` object.
- For a meson spectrum extract `S`, `L`, `J`. For a baryon extract `J`, `P`, `sym12` (flavor symmetry of quarks 1 and 2), and `Lmax`. Do not write `jl`. For a bag extract `nn,ns,nc,nb`, `NONE` versus `CMI`, and the full color and spin lists when mixing. For QMC also extract `QMCSTAD` versus `QMCMOD`, `rho_b`, and `temp`. For a two-body molecule extract the two legs, physical masses, `t1`, `t2`, `I`, `J`, and lowest `L`; put `cc1`, `cc2`, and `eta` in the OBESTAT parameter file. A named antimeson gets nonzero `cc` on that meson leg, except \(\bar K^*\) in arXiv:2008.07389, which stays `0`. A `DIRAC` or `SPIN32` `cc` stays `0`. An elastic spin-3/2 baryon is `SPIN32`. Do not build a \(P\leftrightarrow P^*\) transition or a \(\Sigma_c\leftrightarrow\Sigma_c^*\) transition. For a three-body molecule extract the three legs, masses, `t1`, `t2`, `t3`, `J`, `P`, `I`, and `Lmax`. Do not use `sym12` to set molecular Pauli.
- Detect task type.
- Detect requested model. For a fit, take the model from `fit.target`.
- Detect requested basis and any basis-specific parameters.

### Prepare execution

- Build a JSON input file.
- For heavy quarkonia prefer `GISCREEN_CCBAR` or `GISCREEN_BBBAR` when appropriate.
- Use `GISTRING_CUSTOM`, `GISCREEN_CUSTOM`, `NRSTRING_CUSTOM`, `NRSCREEN_CUSTOM`, `BAGMIT_CUSTOM`, `QMCSTAD_CUSTOM`, `QMCMOD_CUSTOM`, `OBESTAT_CUSTOM`, or `YUKAWA_CUSTOM` only when the user explicitly has external parameter files. `QMCSTAD` may use `QMCSTAD_DEFAULT` with no file. `QMCMOD` uses `QMCMOD_CUSTOM` plus a file. `MOLECUL2` uses `OBESTAT_CUSTOM` plus a file, `YUKAWA` with `YUKAWA_MT13` / `YUKAWA_CUSTOM`, `EFTCONT_CUSTOM`, or `HALQCD_CUSTOM`.
- For spectra runs, use a dedicated run directory and keep user files untouched unless they explicitly ask you to edit them. For `MOLECUL2`, put the system JSON and the OBE parameter file in that directory; `model.file` is opened from the process cwd.

### Execute safely

- Run `gemstore --compute <file.json>` from the directory that contains a relative `model.file`.
- Capture stdout and stderr.
- Use reasonable timeouts.

### Post-process and present results

- For `SPECTRA`, read `<project>.state.json` using the keys in Output Expectations. Do not look up `rms_radius` on a baryon, bag, or three-body file. For `FITTING`, read `<project>.fit.json` and report `chi2`, `valid`, `edm`, and parameters with `fixed` false. For `SCATTER`, read `mu`, `a0`, and `r0`. For `3P0DECAY`, read `open`, `p`, `width`, and `waves`.
- Check for `.pot.dat` and `.wfn.N.dat` only when the corresponding print flag is the string `"true"`. Baryon and three-body wave-function files are coefficients. Two-body and meson wave-function files are radial.
- Summarize masses and RMS radii. For bag, report `st`, mass, \(R\), and the leading color–spin components. For QMC, also report `sigma`, `omega`, `B`, `mn_star`, `m_nucleon`, and `ebind` as \(E/A\). For two-body molecules, report `mass`, `mass-(m1+m2)`, `rms_radius`, and the printed channel list. For three-body molecules, report `mass`, `ebind`, and the three pair radii. Call a state bound only when the binding is negative and the RMS is clearly below `rmax`. The baryon and three-body terminals stop at 20 states.
- Report eigenvectors when relevant.
- Mention parse or validation errors with the exact offending field if gemstore rejects the input.

## Best Practices

- Confirm parameters before large systematic runs.
- Use the `"print"` section to control output of potential (`.pot.dat`) and wavefunction (`.wfn.N.dat`) files.
- Prefer `GEM` unless the user explicitly asks for `SHO`.
- Use exact parser spellings: `MESON`, `BARYON`, `BAG`, `MOLECUL2`, `GISCREEN`, `GISTRING`, `GISTRING_BARYON`, `NRSTRING`, `NRSCREEN`, `BAGMIT`, `BAGMIT_DEFAULT`, `QMCSTAD`, `QMCMOD`, `QMCSTAD_DEFAULT`, `QMCSTAD_CUSTOM`, `QMCMOD_CUSTOM`, `OBESTAT`, `OBESTAT_CUSTOM`, `CMI`, `NONE`, `NRSTRING_MESON`, `NRSCREEN_MESON`, `GISCREEN_CCBAR`, `DIRAC`, `SPIN32`, `VECTOR`, `PSEUDOSCALAR`, etc.
- Baryon spectra stay on `GEM`. Do not emit `SHO` or an NR model for a baryon.
- Bag spectra use `system` `BAG` and `model` `BAGMIT`, `QMCSTAD`, or `QMCMOD`. List a complete CMI color and spin set for each `st` that should mix. QMC also requires non-negative `rho_b` and `temp`. Do not put `rho_b` or `temp` on `BAGMIT`. Do not pair `QMCMOD` with `QMCSTAD_DEFAULT` or `QMCSTAD_CUSTOM`. Do not put `g_sigma_B` or `delta` in a `QMCSTAD_CUSTOM` file.
- Two-body molecules use `system` `MOLECUL2`, basis `GEM`, and `OBESTAT` + `OBESTAT_CUSTOM`, `YUKAWA` + `YUKAWA_MT13` / `YUKAWA_CUSTOM`, `EFTCONT` + `EFTCONT_CUSTOM`, or `HALQCD` + `HALQCD_CUSTOM`. Three-body molecules use `MOLECUL3` + `HYBRID` + three nested pair models (`OBESTAT`, `YUKAWA`, `EFTCONT`, or `HALQCD`). Write `cc1`, `cc2`, and `eta` in the OBESTAT parameter file, and `I` on the system. A two-body `EFTCONT` or `HALQCD` file is one unlabelled channel. A three-body file keys channels by \(t_{ij}\).
- Remember that `model.param` is the parameter-set key for `SPECTRA`.
- For `*_CUSTOM`, always include `model.file`.
- For `FITTING`, `fit.target` is the dataset key. Do not write `model`, `system`, or `print`.
- For `SCATTER`, do not write `basis` or `print`. The system is `MOLECUL2` and `L` is 0. Report `mu`, `a0`, and `r0` from `<project>.scatter.json`. Do not take them from a GEM mass.
- Complex scaling uses `basis.theta` on a `MOLECUL2` or `MOLECUL3` `GEM` spectrum. Read `mass`, `mass_im`, `ebind`, and `width` from the complex state file. Do not look up `rms_radius` or `eigenvector` on that file. Width in the file is GeV; the terminal table prints it in MeV.

## Example Requests

- "Calculate charmonium 1P state with J=1 using GISCREEN and print both potential and wavefunction"
- "Run bottomonium S and P waves with GEM basis, enable potential output only"
- "Compute charmonium with SHO basis, nmax = 16, beta = 0.8, and do not print potential"
- "Calculate the nnc 1/2+ baryon with GISTRING_BARYON, GEM, nmax = 6"
- "Fit GISCREEN_CSBAR with GEM, nmax 20, rmax 30, rmin 0.1"
- "MIT bag mass for nnn with no CMI"
- "QMC nucleon at 0.16 fm^{-3} and T=0 with QMCSTAD_DEFAULT"
- "Modified QMC nnn with g_sigma_B and delta from param_mqmc.json, basis NONE"
- "Bag tetraquark ccnn with tetra11 and tetra88, complete spin set in st = 0, 1, 2"
- "D* Ξ I=0 1/2− molecular GEM with Liu Table II couplings and Λ=1.10 GeV"
- "Scattering length of the Yuan–Liu DD contact, no GEM basis"
- "Complex scaling of the MT-I/III deuteron at 20 degrees"

When this skill is triggered, generate the exact JSON input, run `gemstore --compute <file>`, and report the resulting physics output cleanly, mentioning any generated `.pot.dat` or `.wfn.N.dat` files.
