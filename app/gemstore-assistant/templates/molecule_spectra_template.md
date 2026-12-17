# Gemstore Molecule Spectra JSON Template

Matches `src/parse.c`. Two-body molecular `SPECTRA` uses `system.type` `MOLECUL2`, basis `GEM`, and `model.type` `OBESTAT` (`OBESTAT_CUSTOM`), `YUKAWA` (`YUKAWA_MT13` or `YUKAWA_CUSTOM`), `EFTCONT` (`EFTCONT_CUSTOM`), or `HALQCD` (`HALQCD_CUSTOM`). Example: `test/Spectra-Molecule2/`. Three-body `MOLECUL3` uses `model.type` `HYBRID`. Each of `model1`/`model2`/`model3` is `OBESTAT`, `YUKAWA`, `EFTCONT`, or `HALQCD`. Example: `test/Spectra-Molecule3/`.

The parameter file holds OBE couplings and `cc1`, `cc2`, `eta`. Write those three even when they are 0. \(\langle\tau\cdot\tau\rangle\) comes from system `I`. The system JSON holds the state (legs, masses, \(J\), and total \(I\) when needed).

```json
{
  "project": "dstar_xi_I0",
  "task": "SPECTRA",
  "model": {
    "type": "OBESTAT",
    "param": "OBESTAT_CUSTOM",
    "file": "param_OBESTAT_dstarxi.json"
  },
  "system": {
    "type": "MOLECUL2",
    "type1": "VECTOR",
    "type2": "DIRAC",
    "m1": 2.010,
    "m2": 1.318,
    "t1": 0.5,
    "t2": 0.5,
    "I": 0,
    "S": 0.5,
    "L": 0,
    "J": 0.5
  },
  "basis": {
    "type": "GEM",
    "nmax": 20,
    "rmax": 30.0,
    "rmin": 0.1
  },
  "print": {
    "pot": "true",
    "wfn": "false"
  }
}
```

## Allowed Values

- `task`: `SPECTRA`
- `system.type`: `MOLECUL2`
- `model.type`: `OBESTAT`
- `model.param`: `OBESTAT_CUSTOM` (requires `model.file`)
- `basis.type`: `GEM` (`nmax`, `rmax`, `rmin`; optional `theta` in degrees)
- `print.pot`, `print.wfn`: `"true"` or `"false"`
- `type1`, `type2`: `DIRAC` (baryon 1/2), `SPIN32` (elastic baryon 3/2), `VECTOR` (1− meson), `PSEUDOSCALAR` (elastic 0− or 0+)

## System JSON (this state)

| Field | Meaning |
|-------|---------|
| `type1`, `type2` | OBE legs |
| `m1`, `m2` | Physical masses (GeV); kinetic \(T=m_1+m_2+p^2/2\mu\) and threshold |
| `t1`, `t2` | Particle isospin. Required. Two identical \(I=0\) legs (`Λc`) use `0`. |
| `I` | Two-body total isospin. Required. |
| `S`, `L`, `J` | `L` is the lowest partial wave. Tensor mixing of S and D, together with every total spin that couples to \(J\), sets the channel list. JSON `S` does not select that list. |

Examples for a spin-1/2 baryon with a vector meson: \(J=1/2\) → \(^2S+^4D\); \(J=3/2\) → \(^4S+^2D+^4D\). `SPIN32` uses the same static baryon vertices as `DIRAC`, and the spin operator on that leg is \(\vec S\). `VECTOR` with `SPIN32` at \(J=1/2\) is \(^2S+^4D+^6D\). \(\Sigma_c\leftrightarrow\Sigma_c^*\) is not a channel.

## Parameter File (how this pair couples to \(\pi\sigma\rho\omega\))

```json
{
  "param": {
    "lambda": 1.10,
    "tensor_mass1": 1.867,
    "tensor_mass2": 1.318,
    "g_pi1": 0.60,
    "g_pi2": -0.25,
    "g_sigma1": 3.4,
    "g_sigma2": 3.4,
    "g_rho1": 2.6,
    "g_rho2": 2.9,
    "f_rho1": 11.7,
    "f_rho2": -4.35,
    "g_omega1": 2.6,
    "g_omega2": 2.9,
    "f_omega1": 11.7,
    "f_omega2": -4.35,
    "cc1": 0,
    "cc2": 0,
    "eta": 0
  }
}
```

| Field | Meaning |
|-------|---------|
| `lambda` | Common monopole cutoff (GeV) |
| `tensor_mass1/2` | \(M\) in \(f/(2M)\), Liu Table II convention, not the pole mass |
| `g_*` | Liu table couplings; pion vertex conversion is internal |
| `f_*` | Magnetic \(f=\kappa g\). Omit or `0` to drop magnetic \(V_{ss},V_t\) |
| `cc1`, `cc2` | Meson C on each leg. `0` leaves G-parity. Nonzero on a meson leg flips \(\pi,\omega\) (the antimeson). Dirac `cc` is ignored. This does not change \(\langle\tau\cdot T\rangle\). |
| `eta` | MM C-parity on pion and magnetic vector. Write `+1` or `-1`. `0` is read as `+1`. Unused for meson–baryon. Write `0` when unused. |

`type1` and `m1` stay in the system JSON. `cc1`, `cc2`, and `eta` are required in this file. \(\langle\tau\cdot T\rangle\) is set from `t1`, `t2`, and `I`. A \(t=1/2\) leg uses \(\tau=2T\). \(\Sigma_c\bar D\) at \(I=1/2\) is \(-2\).

`model.file` is opened from the process cwd. Run next to the parameter file (as in `test/Spectra-Molecule2/`) or give an absolute path.

## Hamiltonian and output

Static LO OBE: \(H=T+V_C+V_{ss}+V_t\), \(V_{ls}=0\). Tensor mixes S and D.

CLI prints `Mass`, `Ebind = Mass − (m1+m2)`, `RMS`. Negative `Ebind` with RMS clearly below `rmax` is a bound state. Near-threshold RMS \(\approx\) `rmax` is a box state.

- `"print":{"pot":"true"}` writes `<project>.pot.dat`: `r[fm]  Vc  Vss  Vt  V` on 0.01–10 fm with unit spin matrix elements.
- `"print":{"wfn":"true"}` writes `<project>.wfn.N.dat` through `write_mol2_wfn`: one \(R_a(r)\) column per partial wave, from 0.01 fm to \(\max(10, r_{\max})\) fm.
- `<project>.state.json` reuses the meson writer: `mass`, `rms_radius`, `eigenvector` of length `nch * nmax`.

## Three-body (`MOLECUL3`)

```json
{
  "project": "dkkstar",
  "task": "SPECTRA",
  "model": {
    "type": "HYBRID",
    "model1": { "type": "OBESTAT", "param": "OBESTAT_CUSTOM", "file": "param_OBESTAT_dk.json" },
    "model2": { "type": "OBESTAT", "param": "OBESTAT_CUSTOM", "file": "param_OBESTAT_dkstar.json" },
    "model3": { "type": "OBESTAT", "param": "OBESTAT_CUSTOM", "file": "param_OBESTAT_kkstar.json" }
  },
  "system": {
    "type": "MOLECUL3",
    "type1": "PSEUDOSCALAR",
    "type2": "PSEUDOSCALAR",
    "type3": "VECTOR",
    "m1": 1.867,
    "m2": 0.494,
    "m3": 0.892,
    "J": 1.0,
    "P": -1,
    "I": 0.5,
    "t1": 0.5,
    "t2": 0.5,
    "t3": 0.5,
    "Lmax": 2
  },
  "basis": { "type": "GEM", "nmax": 6, "rmax": 30.0, "rmin": 0.1 },
  "print": { "pot": "false", "wfn": "false" }
}
```

- Nested models are pairs 12, 13, 23. `nmax` is widths per Jacobi axis; \(n_{\mathrm{full}}=n_{\mathrm{ang}}\times n_{\max}^2\).
- `I` is required total isospin. Pair \(t_{ij}\) is a basis quantum number; \(\pi/\rho\) use \(\langle\tau_i\cdot\tau_j\rangle\) of the operator pair after recoupling. Do not write system `pair1`/`pair2`/`pair3`. OBE `cc1`, `cc2`, `eta` are required in each pair's OBESTAT parameter file, including zeros. Pair \(\langle\tau\cdot\tau\rangle\) is recoupled from `I`. `t1`,`t2`,`t3` are required. DKK* uses \(I=1/2\).
- Identical legs follow from equal type and mass. `DIRAC` and `SPIN32` are fermions; `VECTOR` and `PSEUDOSCALAR` are bosons. An identical \(\rho\)-pair is kept when \((-1)^{l_\rho+(2s-s_{ij})+(2t-t_{ij})}\) equals \(-1\) (fermion) or \(+1\) (boson). Three identical legs add cyclic charts 2 and 3 at weight \(+1\) to chart 1. One identical pair keeps the Pauli/Bose-filtered chart of that \(\rho\)-pair, and puts the other two charts in one vector \(|c_a\rangle+\varepsilon P|c_a\rangle\) (\(\varepsilon=-1\) fermion, \(+1\) boson). Distinguishable hadrons occupy independent charts `c=1,2,3`. Do not write `sym12` for this filter; the parser ignores it.
- CLI `Ebind = Mass − (m1+m2+m3)` and three pair RMS. Bound only if `Ebind < 0` and RMS is clearly below `rmax`.
- `"print":{"pot":"true"}` writes three pair blocks in `<project>.pot.dat`.
- Run from `test/Spectra-Molecule3/` so relative pair files resolve. Use a distinct `project` per scan.
- A nested pair may be `YUKAWA`, `EFTCONT`, or `HALQCD` instead of `OBESTAT`. Those models do not take `cc`, `eta`, or `iso`. `YUKAWA_MT13` needs no file. `YUKAWA_CUSTOM` uses the same `terms` file as two-body Yukawa. Example: `test/Spectra-Yukawa/nnn_yukawa.json`. `EFTCONT_CUSTOM` uses `Ca` and `Rc`, or one such object per \(t_{ij}\). Example: `test/Spectra-EFT/`. `HALQCD_CUSTOM` uses `V0`, `Vsig`, and `VT`, or one such object per \(t_{ij}\). Example: `test/Spectra-HALQCD/`. Each recoupled \(t_{ij}\) loads its own block.

## Complex scaling

Optional `basis.theta` on `GEM`, in degrees. One file, one angle. The missing value is 0 and stays on the real drivers.

```json
"basis": { "type": "GEM", "nmax": 20, "rmax": 10.0, "rmin": 0.1, "theta": 20 }
```

A nonzero `theta` uses \(H(\theta)=\sum_i m_i+e^{-2i\theta}T+V(r e^{i\theta})\) on the real GEM basis. Masses are not scaled. Both Jacobi momenta share the angle. The overlap stays real. Width is \(\Gamma=-2\mathrm{Im}(E)\).

Allowed models are `OBESTAT`, `YUKAWA`, and `EFTCONT`. Nonzero `theta` rejects `HALQCD`. `MOLECUL3` still needs `HYBRID`. \(|\theta|<90^\circ\) for Yukawa and OBE. \(|\theta|<45^\circ\) if the two-body model or any pair is `EFTCONT`. Negative `theta` is allowed inside that bound. A nonzero angle is `SPECTRA` for `MOLECUL2` or `MOLECUL3` only. `SHO` rejects the field. Do not invent `TASK_SPECTCSM`, `BASIS_CSM`, or a `scale` object. Put each angle in its own file. Examples: `test/Spectra-CSM/`.

`print.pot` still writes the unscaled real potential. `print.wfn` `"true"` writes `# i re im`. Three-body also writes `<project>.basis.dat`, and the coefficients are the full basis. The complex `<project>.state.json` has root `theta` and `threshold`. Each state has `index`, `mass`, `mass_im`, `ebind`, `ebind_im`, `width` (GeV), `coeff_re`, `coeff_im`. No RMS. `ebind` is \(\mathrm{Re}(M)\) minus \(m_1+m_2\) or \(m_1+m_2+m_3\). The terminal width column is MeV.

The complex-symmetric matrix is LAPACK `ZGEEV`. A bound pole stays at \(\mathrm{Im}(E)\approx 0\). For \(\theta>0\) the continuum has negative imaginary energy. The shipped attractive contact `dd_bind` (\(C_a=+120\) MeV, \(R_c=1\) fm, \(DD\) masses, `nmax` 20) is stable through \(30^\circ\). That \(C_a\) is not the Yuan–Liu LEC.

## Yukawa (`YUKAWA`)

Local potential, not the molecular OBE. Two-body driver is `mol2_yukawa_GEM`. Three-body uses the same Jacobi GEM and picks the pair kernel from the nested model.

```json
"model": { "type": "YUKAWA", "param": "YUKAWA_MT13" }
```

`YUKAWA_CUSTOM` file:

```json
{
  "param": {
    "terms": [
      {"V": 1438.72, "mu": 3.11, "wigner": 1.0, "bartlett": 0.0},
      {"V": -570.4265, "mu": 1.55, "wigner": 1.0, "bartlett": 0.0},
      {"V": -56.4585, "mu": 1.55, "wigner": 0.0, "bartlett": 1.0}
    ]
  }
}
```

`V` is MeV·fm, `mu` is fm⁻¹. `wigner` defaults to 1 and `bartlett` to 0. \(P_\sigma=(1+\sigma_1\cdot\sigma_2)/2\). `YUKAWA_MT13` is that Malfliet–Tjon I/III set. With \(m_N=0.938942\) GeV (\(\hbar^2/m=41.47\) MeV·fm²), the deuteron (`J=1`, `L=0`, `nmax` 20) is −2.231 MeV. The triton (`Lmax=0`, `I=0.5`) uses the local potential in every partial wave. Identical nucleons follow from equal `DIRAC` masses. Inputs are in `test/Spectra-Yukawa/`. With `rmin` 0.1 fm and `rmax` 10 fm, `nmax` 7 (`nnn_yukawa.json`) gives −8.67 MeV and the scan levels off at −8.88 MeV by `nmax` 10. The s-wave-projected Faddeev benchmark is −8.54 MeV. The deuteron writes `"I": 0`. There is no tensor, so S and D do not mix.

## EFT contact (`EFTCONT`)

Leading-order coordinate-space contact of arXiv:2610.28021, Eq. (40). One-pion exchange is absent for the channels in that paper, and the normalized Gaussian that replaces \(\delta^{(3)}(\mathbf{r})\) is absorbed into \(C_a\):

\[
V(r)=-C_a\exp\bigl[-(r/R_c)^2\bigr].
\]

`Ca` is in MeV and `Rc` in fm. \(C_a<0\) is repulsion. There is no spin-spin or tensor piece, so partial waves do not mix. There is no isospin factor inside \(V(r)\): \(I=1\) \(DD\) and \(I=0\) \(\Lambda_c\Lambda_c\) are different channels, not a \(\langle\tau\cdot\tau\rangle\) multiplier. Do not write OBE `cc`, `eta`, or `iso` for this kernel. Identical \(I=1/2\) legs write `I` (`DD` uses `1`). `t1`,`t2` are required; two identical \(I=0\) baryons set them to `0` so the \(^1S_0\) state is kept.

One unlabelled channel is the two-body file, and a three-body pair that has only one \(t_{ij}\). When a three-body pair has several \(t_{ij}\), key each contact by that value. The \(t_{ij}=0\) block is used only on that pair isospin.

```json
{
  "param": { "Ca": -14.652, "Rc": 1.0 }
}
```

```json
{
  "param": {
    "0": { "Ca": -14.652, "Rc": 1.0 },
    "1": { "Ca": -40.0, "Rc": 1.0 }
  }
}
```

Yuan–Liu Table I central values are `test/Spectra-EFT/`: \(DD\) uses \(C_a=-14.652\) MeV, \(R_c=1.0\) fm and \(m=1.86725\) GeV (\(\mu=933.625\) MeV); \(\Lambda_c\Lambda_c\) uses \(C_a=-201.259\) MeV, \(R_c=0.4\) fm and the lattice mass \(m=2.413\) GeV (\(\mu=1206.5\) MeV). Both contacts are repulsive. `ddd_eft.json` repeats that \(DD\) contact on \(t_{ij}=0\) and \(t_{ij}=1\). `ddd_eft_iso.json` gives those two channels different contacts. This driver is a GEM spectrum. The scattering length is `task` `SCATTER`, in `test/ScatterTask/`.

## HAL QCD (`HALQCD`)

Leading-order local potential, Miyamoto thesis Eq. (3.11). The radial functions are input tables, not couplings and exchange masses:

\[
V(r)=V_0(r)+V_\sigma(r)\,(\sigma_1\cdot\sigma_2)+V_T(r)\,S_{12}.
\]

```json
{
  "param": {
    "V0":   [ {"r": 0.0, "V": 14.652}, {"r": 0.025, "V": 14.643} ],
    "Vsig": [ {"r": 0.0, "V": -4.884} ],
    "VT":   [ {"r": 0.0, "V": 0.0} ]
  }
}
```

`r` is fm and `V` is MeV. Each of `V0`, `Vsig`, and `VT` is optional; a missing array is zero, and at least one must be present. `r` increases strictly and stays non-negative. At most 256 points. Linear interpolation. \(r\le r_1\) keeps \(V(r_1)\). \(r\ge r_{\mathrm{last}}\) is zero. Two Dirac legs use the same \(k_{ss}=4\) factor as OBE, so the stored \(V_\sigma\) and \(V_T\) are coefficients of the Pauli operators. \(^1S_0\) is \(V_0-3V_\sigma\). \(S_{12}\) mixes S and D. No \(\mathbf{L}\cdot\mathbf{S}\) and no coupled-channel matrix. Do not write OBE `iso`.

One unlabelled channel is the two-body file, and a three-body pair that has only one \(t_{ij}\). When a three-body pair has several \(t_{ij}\), key each projected channel by that value. The \(I=0\) block is used only on \(t_{ij}=0\); it is not multiplied by the \(I=1\) factor.

```json
{
  "param": {
    "0": { "V0": [ {"r": 0.0, "V": 10.0}, {"r": 6.0, "V": 10.0} ] },
    "1": { "V0": [ {"r": 0.0, "V": 40.0}, {"r": 6.0, "V": 40.0} ] }
  }
}
```

Samples in `test/Spectra-HALQCD/` check the table against the Yuan–Liu \(DD\) Gaussian and the \(^1S_0\) combination. They are not Miyamoto lattice potentials. The scattering length is `task` `SCATTER`, not this GEM driver.

## Scattering length (`SCATTER`)

`task` is `SCATTER`. Write `project`, `model`, and `system` only. Do not write `basis` or `print`. `system.type` is `MOLECUL2`. `model.type` is `OBESTAT`, `YUKAWA`, `EFTCONT`, or `HALQCD`, with the same parameter keys as a spectrum. `L` is 0. `S` and `J` select the partial wave. The program integrates its own S-wave radial equation from the potential and the reduced mass. It does not read a GEM eigenvector. The integration uses the diagonal S-wave potential. Coulomb is absent.

The result file `<project>.scatter.json` holds `mu` in GeV, `a0` in fm, and `r0` in fm. It does not record the model, the system, or the channel. The convention is \(k\cot\delta_0=1/a_0+\frac12 r_0 k^2\). \(a_0>0\) is attraction. Examples: `test/ScatterTask/dd_scatter.json`, `test/ScatterTask/lclc_scatter.json`. \(DD\) gives \(a_0=-0.250006\) fm. \(\Lambda_c\Lambda_c\) gives \(a_0=-0.210000\) fm.
