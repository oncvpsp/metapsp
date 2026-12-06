# Transferability tests (test configurations) in metapsp

Branch `transferability-tests` (from `main` 465cf5b). Status: works in NR and SR
meta-GGA mode for the inputs tested (Si, Sr, Cu, r2SCAN01 and libxc PBE).

## 1. Assessment

### What upstream oncvpsp does
For `ncnf>0` `oncvpsp.F90` calls `run_config` for the reference configuration
(configuration 0) and each test configuration, after unscreening and before
`run_plot`. `run_config`:

1. merges the reference and test level lists (levels missing in one of them get
   occupancy 0);
2. computes the AE atom (`sratom`) for a "maximally ionized" intermediate
   configuration, fills in the energies of its empty levels (`lschfb`), and
   computes the AE atom for the test configuration;
3. computes the pseudo atom (`psatom`) self-consistently with the unscreened
   potentials, the VKB projectors and the frozen model core, switched adiabatically
   in two stages (reference to intermediate, intermediate to test, occupancies
   changed by 2% per iteration in the first 50 iterations);
4. prints AE and PS eigenvalues and the total energy differences, and the
   "PSP excitation error" `(AE_tst-AE_ref)-(PS_tst-PS_ref)`.

### What metapsp had
- `oncvpsp_m.f90` and `oncvpsp_mx.f90` read the test configurations, then set
  `ncnf=0`. That line is already in the original metapsp 1.0.1 tarball (commit
  1e909c7, "raw commit of metapsp1.0.1 from Don's web site"); there is no
  later history of it. `doc/Meta101_Description_and_Use.pdf` does not mention test
  configurations.
- There was no `run_config_m` or `psatom_m`. The ingredients existed: `sratom_m`
  (AE meta-GGA SCF with vtau, the reference atom), `lschvkbb_m` (pseudo
  bound states with vtau and VKB projectors), `vout_m` (Hartree, vxc, vtau, Exc),
  and the model core rho and tau (`rhomod(:,1)`, `taumod`).

### Why it was most likely disabled
Hamann did not write the meta-GGA versions of `run_config`/`psatom`. While
writing them, these obstacles came up:

1. **`vout_m` had the wrong sign of the net ionic charge.** In mode 0 it set
   `r*vh -> zz-sf` at large r. The correct value is `sf-zz` (upstream passes
   `zion=sf-zz` to `vout`). The two agree only for neutral atoms. All reference
   atoms are neutral, but ionized test configurations are not.
2. **`epstot` ("Pseudoatom total energy") is not a total energy.** It is
   `sum f <T+vloc_screened+VNL> + Exc`. The `-E_H` term is lost because the
   mode-1 `vout_m` call resets `eeel` to 0, and the `int rho*vxc` term is not
   subtracted. Excitation energies therefore need their own self-consistent
   pseudo-atom energy.
3. **The SR AE total energy is not the SR energy.** `sratom_m` prints the energy
   with the kinetic energy taken as `int tau` (the NR kinetic energy functional)
   evaluated with SR orbitals. In SR, the excitation energies computed from it
   are off by 2–24 mHa, **even for PBE** (see the results below).
4. `lschvkbb_m` takes `sqrt` of a negative number (an FPE trap with this build)
   when a weakly bound state has its classical turning point near the end of the
   mesh (45 bohr). This happens for excited states in test configurations.

None of these is a missing piece of physics. The physics choices made are
listed in Sec. 4.

## 2. Design (what was implemented)

| File | What |
|---|---|
| `src/vout_m.f90` | mode 0: `r*vh -> sf-zz` (fix 1). The pseudo-valence call in `oncvpsp_m`/`_mx` now passes `zz=0, sf=zval` and gives the identical `vhps`. |
| `src/run_config_m.f90` | new, follows `run_config` |
| `src/psatom_m.f90` | new, follows `psatom` |
| `src/lschvkbb_m.f90` | returns `ierr=3` instead of `sqrt(<0)` (fix 4) |
| `src/oncvpsp_m.f90`, `src/oncvpsp_mx.f90` | `ncnf=0` removed; when `ncnf>0`, loop over configurations 0..ncnf calling `run_config_m` (same place as upstream) |

- **AE atoms** are computed exactly like the reference atom: a PBE `sratom` gives
  the starting potential (empty levels from `lschfb`), then `sratom_m` (meta-GGA
  with vtau, same `srel` and `ircmin`, so the same SR crossover).
- **Pseudo atom** (`psatom_m`): it uses `lschvkbb_m` with the VKB projectors,
  the screened local potential `vpuns(:,lloc+1)+vh+vxc` and the pseudo vtau.
  vh is the Hartree potential of the valence pseudo charge. vxc and vtau come
  from `vout_m` with valence pseudo rho and tau plus the **frozen model core**
  `rhomod(:,1)` and `taumod`. This is how `vhps`, `vxcps` and `vtaumodps` are
  built for the reference configuration. The total energy is the Kohn-Sham
  energy `sum f <T+vloc+VNL> - int rho*v_scr + E_H + E_xc[rho+rhomod, tau+taumod]`.
  `<T+vloc+VNL>` is `ebar` of `lschvkbb_m`. Mixing: simple during the
  configuration switch, then Anderson with one coefficient for v and vtau.
  Convergence: eigenvalues to 1e-9, energy to 1e-10 (relative).
- **Reference energies**: AE_ref and PS_ref are those of the recomputed
  configuration 0, so configuration 0 gives exactly zero differences. Its
  eigenvalues reproduce the reference (diff 0.00).
- **AE total energy for excitation energies**: eigenvalue-based,
  `E = E_tau - int tau + T_eig` with `T_eig = sum f e - int rho*v_in - int tau*vtau_in`
  (the definition used by oncvpsp `sratom`). In NR it equals the tau-based
  energy at self-consistency (identical to all printed digits). In SR, the
  tau-based excitation error is printed as well.
- The intermediate occupancies are `min(f_ref, f_tst)`, as `run_config`
  intends. Upstream's loop uses the stale index `ii`, so its intermediate state
  has the test occupancies for all reference levels.
- Nothing runs when `ncnf=0`, so outputs are unchanged. Upstream runs
  configuration 0 even when `ncnf=0`; metapsp does not.

## 3. Tests and results

`sh scripts/run_tests.sh` (default suite, 12 NR + 12 SR, all with `ncnf=0`)
passes. Its outputs are identical to `main` except for roundoff-level noise:
diagnostic "diff" columns at 1e-12, and some psp values at up to 1e-5 relative
(56_Ba, 52_Te2, 60_Nd_new). This noise also appears between **two runs of the
same executable** (e.g. 60_Nd_new SR, 4e-5), and it appears when the solvers
are left untouched, so it is not caused by this change.

`sh scripts/run_tests.sh cnf` runs `tests/data/{14_Si,38_Sr,29_Cu}_cnf.dat`
(the r2SCAN01 inputs of the default suite with 3 test configurations each). The
references are in `tests/refs_cnf` and `tests/refs_sr_cnf`. In addition to the
usual checks, every configuration must produce output, and AE_tst/PS_tst must
agree to 1e-7 (relative). It takes about 17 s with NPROC=8.

The table gives PSP excitation errors in mHa, with the max |e_PS-e_AE| of the
valence eigenvalues in brackets. The columns are:
- **r2SCAN01** and **PBE(libxc)**: metapsp, same input; PBE uses `iexc=-101130`.
- **PBE upstream**: oncvpsp 4, `iexc=4`, upstream's own input for the element
  with the same test configurations.

dE_AE is the AE excitation energy in Ha. In SR, the metapsp error obtained
with the tau-based AE energy is shown as "tau:".

| config | mode | dE_AE | r2SCAN01 | PBE(libxc) | PBE upstream |
|---|---|---|---|---|---|
| Si 3s1 3p3 | NR | 0.26 | -0.92 [1.8] | -0.19 [0.4] | -0.12 [0.2] |
| Si 3s2 3p1 (+1) | NR | 0.28 | 0.18 [0.9] | 0.05 [0.1] | 0.05 [0.2] |
| Si 3s1 3p1 (+2) | NR | 1.18 | -0.20 [2.7] | -0.33 [0.9] | 0.41 [0.9] |
| Sr 5s1 (+1) | NR | 0.21 | -0.02 [0.1] | -0.00 [0.1] | -0.00 [0.2] |
| Sr 4d1 (+1) | NR | 0.27 | -0.24 [1.8] | -0.21 [1.2] | -0.22 [1.8] |
| Sr 5s0 (+2) | NR | 0.59 | -0.19 [0.5] | -0.04 [0.4] | -0.04 [0.6] |
| Cu 3d10 (+1) | NR | 0.28 | 1.17 [1.2] | 0.09 [2.6] | 0.33 [2.2] |
| Cu 3d9 4s2 | NR | 0.09 | 6.59 [13.8] | 5.05 [11.2] | 5.17 [11.2] |
| Cu 3d9 (+2) | NR | 1.07 | 4.55 [11.3] | -0.01 [5.4] | 0.98 [6.5] |
| Si 3s1 3p3 | SR | 0.26 | -0.98 [1.8] (tau: -3.0) | -0.21 (tau: -2.3) | -0.13 |
| Si 3s2 3p1 (+1) | SR | 0.28 | 0.17 [0.9] (tau: 0.6) | 0.03 (tau: 0.4) | 0.03 |
| Si 3s1 3p1 (+2) | SR | 1.18 | -0.30 [2.8] (tau: -2.1) | -0.40 (tau: -2.2) | 0.35 |
| Sr 5s1 (+1) | SR | 0.22 | -0.06 [0.1] (tau: -3.6) | -0.02 (tau: -3.5) | -0.02 |
| Sr 4d1 (+1) | SR | 0.28 | -0.39 [2.0] (tau: -18.1) | -0.33 (tau: -18.1) | -0.33 |
| Sr 5s0 (+2) | SR | 0.60 | -0.32 [0.6] (tau: -10.6) | -0.10 (tau: -10.8) | -0.08 |
| Cu 3d10 (+1) | SR | 0.29 | 1.17 [1.3] (tau: -8.4) | 0.08 (tau: -9.3) | 0.35 |
| Cu 3d9 4s2 | SR | 0.08 | 6.40 [13.2] (tau: 23.7) | 4.91 (tau: 21.5) | 5.04 |
| Cu 3d9 (+2) | SR | 1.07 | 4.02 [10.4] (tau: 0.6) | -0.46 (tau: -4.2) | 0.60 |

What the table shows:
- metapsp with PBE reproduces upstream oncvpsp PBE in NR and, with the
  eigenvalue-based AE energy, in SR. This validates `run_config_m`/`psatom_m`
  and the energy bookkeeping.
- In SR the tau-based AE energy gives errors of 2–24 mHa for PBE and for
  r2SCAN01 alike. That is an artefact of the energy definition, not of the
  pseudopotential.
- With r2SCAN01 the errors are of the usual oncvpsp size (sub-mHa to a few
  mHa) but typically 2–5x those of PBE, and the eigenvalue errors are larger
  (Si 3s: 1.8 vs 0.4 mHa). Cu 3d9 (+2): 4.5 mHa vs 0.0–1.0 mHa. NR and SR
  behave the same, so this is a property of the meta-GGA pseudopotential
  construction (frozen model core rho *and tau*, the vtau of the pseudo atom).
  Varying fcfact (1.5–6) and rcfact (0.25–1) changes it only modestly (Si
  config 1: -0.77 to -1.16 mHa; Cu config 3: 1.3 to 4.5 mHa).

## 4. Physics choices made (for review) and known limitations

1. **Frozen model core tau** in the test configurations (vxc and vtau of the
   pseudo atom from valence + `rhomod` + `taumod`). This is the natural
   extension of the nonlinear core correction and of how `vtaumodps` is built.
2. **AE energy in SR**: eigenvalue-based (oncvpsp convention). For the meta-GGA,
   the vtau term subtracted from the eigenvalue sum is `int tau*vtau` with the
   NR tau. The SR equation of `lschfb_m` has a mass-dependent vtau term, so this
   is an approximation, exact for GGA/LDA. Empirically, SR r2SCAN01 errors
   ≈ NR errors. The tau-based value is printed too. **This needs a decision**,
   which is linked to the pending relativistic-energy questions of the
   FR-meta-GGA project.
3. **PS reference energy**: the SCF `psatom_m` energy of configuration 0, not
   `epstot`. `epstot` is unchanged because the default tests check it.
4. **`vout_m` sign fix** changes the results of inputs whose **reference**
   configuration is ionized (none in `tests/data`). It is a plain bug fix (it
   matches upstream), but it changes default behaviour for such inputs and so
   needs approval before merging into main. It is a separate commit.
5. Intermediate configuration `min(f_ref,f_tst)` differs from upstream's actual
   (buggy) behaviour.
6. A state that is barely bound, with its turning point near the end of the mesh
   (45 bohr), cannot be solved by `lschvkbb_m`. Example: Sr 5s1 4d1 neutral,
   AE 4d at -0.030 Ha. The configuration is skipped with
   `WARNING no output for configuration`.
7. `sratom`/`sratom_m` still `stop` when an AE level cannot be solved (e.g. an
   unbound level in an anion). Such a test configuration aborts the run before
   the psp file is written. This is the same as upstream; the call is made at
   the same place as upstream.
8. Cost: each test configuration adds 2 AE (PBE+meta) SCF runs and 2 PS SCF
   runs, a few seconds for the elements tested. Configuration 0 recomputes the
   reference (as upstream).
9. With `ncnf>0`, the psp8/upf/psml headers echo the test configurations, as in
   upstream.
10. Possible extension, not done: AE frozen-core excitation energies, to separate
    the frozen-core error from the pseudization error.
