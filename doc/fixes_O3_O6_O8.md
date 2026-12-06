# Fixes O3, O6, O8 (branch `fixes`)

Three small bug fixes to metapsp, made on branch `fixes` from `main` (465cf5b),
one commit each, in the order O6, O3, O8. Test machine: macOS arm64, gfortran
(Homebrew), `make.inc` flags `-O3 -ffast-math ... -ffpe-trap=invalid,zero,overflow,underflow`.

## Measurement method and noise floor

* "old" and "new" are outputs of the 24 reference runs (12 NR, 12 SR,
  `scripts/run_tests.sh`) before and after each fix, made on the same machine.
* All 24 tests pass after every fix (tolerances of `run_tests.sh`).
* **Run-to-run noise.** The same executable run twice does not give
  byte-identical outputs: the main text output (energies, eigenvalues,
  diagnostic and ghost tests, plot data) is identical, but the
  pseudopotential-file dumps at the end vary (psp8 block of Si/Te up to 1e-5,
  UPF `PP_LOCAL` of Ba up to 7e-5 at the first grid points, PSML of Ca/Nd up to
  1e-4). The cause was not investigated. These dumps are left out of the
  conclusions below unless the change is clearly above this noise.
* **Full-precision quantities.** The printed energies have 7 to 9 significant
  digits, so separate diagnostic builds (in a scratch directory, not committed)
  also printed the AE total energy, all AE eigenvalues, the valence
  pseudo-eigenvalues and the pseudoatom total energy with 17 digits (`HP` lines).
  The tables below come from these builds. Ghost-test and diagnostic-test
  columns use the printed values (6-7 decimals).
* The existing refs (`tests/refs*`) come from another machine/compiler and from
  an older PSML writer. They already differ from this machine's outputs in
  100 to 4000 lines per test (roundoff in the last printed digits; PSML
  formatting for 20_Ca2 and 60_Nd_new).

## O6: wrong indices in two error messages

**Bug.** In `src/oncvpsp_m.f90` (messages `oncvpsp-530`, `oncvpsp-768`) and the
same places in `src/oncvpsp_mx.f90`, a failed `lschfb_m` call printed
`na(ii),la(ii)` inside loops over `kk`. Here `ii` is a stale index from an
earlier loop and can be out of bounds; with `-fcheck=all` the program would
then abort on the bounds check while trying to report the error.

**Fix.** Print `na(kk),la(kk)` (the projector loop over all states) and
`na(nc+kk),la(nc+kk)` (the valence loop). The third value printed ("iter") is
still the SCF iteration count of the reference atom, as before; it is not
related to the failed call. `sratom.f90:128` uses the correct index and is not
changed.

**Effect.** The fix only touches error paths. The main outputs of all 24 tests
are unchanged; the only differences are in the dumps and come from run-to-run
noise. No refs changed.

## O3: model-core crossover parse error

**Bug.** `oncvpsp_m.f90:606` / `oncvpsp_mx.f90:611` build the functions from
which the model core charge (`rholoc` -> `rhomod`, `rhomodps`) and the model
core kinetic energy density (`tauloc` -> `taumodps`, then `vtaumodps` via
`vout_m`) are extended to r = 0:

    rhodiff = fcrossover(xx) (rho - rhops) + fcrossover(-xx) rhoc
    taudiff = fcrossover(xx) (tau - taups) + fcrossover(-xx) tauc

Here `rho`, `tau` are the AE totals (core + valence), `rhops`, `taups` the
pseudo-valence values, and `rhoc`, `tauc` the AE core values. `fcrossover`
goes smoothly from 0 at x = -1 to 1 at x = +1. The intended argument is
xx = (1.3 rcmax - r)/(0.3 rcmax): xx = 1 at rcmax, 0 at 1.3 rcmax, -1 at
1.6 rcmax. The code reads

    xx=(1.3d0*rr(ircmax)-rr(ii))/0.3d0*rr(ircmax)

which Fortran parses as ((1.3 rcmax - r)/0.3) * rcmax.

**Fix.** `xx=(1.3d0*rr(ircmax)-rr(ii))/(0.3d0*rr(ircmax))` in both files.

### Analytic estimate

The old argument has the same centre (1.3 rcmax) but half-width 0.3/rcmax
instead of 0.3 rcmax, so the crossover is narrower by a factor 1/rcmax^2:

* rcmax > 1 bohr (all reference tests): the old window
  [1.3 rcmax - 0.3/rcmax, 1.3 rcmax + 0.3/rcmax] lies **inside** the intended
  window [rcmax, 1.6 rcmax]. Both stay outside every rc, so they only differ
  where both pieces of `rhodiff` are being mixed.
* rcmax < 1 bohr: the old window is *wider* and its inner edge
  1.3 rcmax - 0.3/rcmax falls below rcmax. Below rcmax = 0.42 bohr even
  r = 0 has xx < 1, so part of the full AE core rhoc/tauc would be mixed
  inside the pseudized region. No reference test is in this regime.
* Beyond rcmax the pseudo wave functions equal the AE ones, so when every
  occupied valence state is pseudized with its full occupation,
  rho - rhops = rhoc and tau - taups = tauc there. The crossover then mixes two
  identical functions and the window shape does not matter. The bug only has
  an effect when this identity fails beyond rcmax, for example when an occupied
  valence state has no projector (`nproj` smaller than the number of occupied
  valence states of that l), or when an occupied l > lmax is present.

Measured values per test, from a diagnostic build that evaluated both
arguments on the actual arrays. All quantities are in metapsp units (4 pi x
physical); "d" is new minus old.

| NR | 06_C_ae | 1.0519 | [1.082, 1.653] | [1.052, 1.683] | 0.904 | 1.597E-10 | 1.148E-17 | 2.236E-10 | 2.290E-12 | -4.057E-13 | 0.000E+00 |
| NR | 14_Si | 2.7080 | [3.410, 3.631] | [2.708, 4.333] | 0.136 | 5.840E-14 | 9.659E-18 | 8.814E-12 | 6.755E-13 | 1.182E-12 | 3.060E-04 |
| NR | 19_K_st | 2.4026 | [2.998, 3.248] | [2.403, 3.844] | 0.173 | 4.163E-17 | 4.906E-18 | 1.531E-08 | 1.837E-10 | 8.612E-13 | 2.701E-06 |
| NR | 20_Ca2 | 2.0006 | [2.451, 2.751] | [2.001, 3.201] | 0.250 | 1.110E-16 | 1.352E-17 | 3.095E-08 | 4.370E-10 | 2.657E-11 | 4.250E-05 |
| NR | 29_Cu | 2.1048 | [2.594, 2.879] | [2.105, 3.368] | 0.226 | 1.717E-12 | 8.025E-18 | 2.581E-11 | 5.510E-13 | -8.514E-13 | 9.691E-11 |
| NR | 38_Sr | 2.2806 | [2.833, 3.096] | [2.281, 3.649] | 0.192 | 3.062E-13 | 1.410E-17 | 1.447E-08 | 4.982E-10 | 3.203E-11 | 1.562E-03 |
| NR | 44_Ru | 2.2403 | [2.779, 3.046] | [2.240, 3.585] | 0.199 | 3.167E-12 | 1.948E-17 | 6.525E-11 | 3.969E-12 | -4.512E-12 | 2.060E-05 |
| NR | 52_Te2 | 2.8066 | [3.542, 3.756] | [2.807, 4.491] | 0.127 | 6.434E-14 | 1.288E-17 | 1.586E-11 | 7.082E-13 | 2.030E-12 | 5.688E-04 |
| NR | 56_Ba | 2.7015 | [3.401, 3.623] | [2.701, 4.322] | 0.137 | 1.110E-16 | 1.231E-17 | 9.194E-09 | 5.536E-10 | 1.099E-11 | 2.478E-03 |
| NR | 60_Nd_new | 2.6059 | [3.273, 3.503] | [2.606, 4.170] | 0.147 | 5.551E-17 | 1.031E-17 | 2.297E-09 | 1.391E-10 | -1.685E-10 | 2.209E-02 |
| NR | 74_W_d1 | 1.2736 | [1.420, 1.891] | [1.274, 2.038] | 0.617 | 1.434E-11 | 2.098E-16 | 3.167E-09 | 1.661E-10 | 4.948E-11 | 7.376E-07 |
| NR | 83_Bi_d1 | 1.0823 | [1.130, 1.684] | [1.082, 1.732] | 0.854 | 5.638E-12 | 1.060E-16 | 1.559E-08 | 2.865E-10 | 6.578E-11 | 1.882E-06 |
| SR | 06_C_ae | 1.0519 | [1.082, 1.653] | [1.052, 1.683] | 0.904 | 1.452E-10 | 1.703E-17 | 2.237E-10 | 2.271E-12 | -4.016E-13 | 0.000E+00 |
| SR | 14_Si | 2.7080 | [3.410, 3.631] | [2.708, 4.333] | 0.136 | 5.010E-14 | 7.935E-18 | 8.769E-12 | 6.655E-13 | 1.177E-12 | 3.046E-04 |
| SR | 19_K_st | 2.4026 | [2.998, 3.248] | [2.403, 3.844] | 0.173 | 5.551E-17 | 4.818E-18 | 1.246E-08 | 1.268E-10 | 9.049E-13 | 2.646E-06 |
| SR | 20_Ca2 | 2.0006 | [2.451, 2.751] | [2.001, 3.201] | 0.250 | 1.110E-16 | 1.487E-17 | 2.750E-08 | 5.232E-10 | 1.824E-11 | 4.142E-05 |
| SR | 29_Cu | 2.1048 | [2.594, 2.879] | [2.105, 3.368] | 0.226 | 3.555E-13 | 8.452E-18 | 2.528E-11 | 5.033E-13 | -7.966E-13 | 8.589E-11 |
| SR | 38_Sr | 2.2806 | [2.833, 3.096] | [2.281, 3.649] | 0.192 | 8.643E-14 | 9.460E-18 | 9.418E-09 | 3.449E-10 | -7.499E-12 | 1.669E-03 |
| SR | 44_Ru | 2.2403 | [2.779, 3.046] | [2.240, 3.585] | 0.199 | 2.587E-12 | 1.832E-17 | 6.501E-11 | 3.675E-12 | -4.276E-12 | 2.229E-05 |
| SR | 52_Te2 | 2.8066 | [3.542, 3.756] | [2.807, 4.491] | 0.127 | 2.860E-13 | 1.014E-17 | 1.340E-11 | 4.531E-13 | 1.494E-12 | 4.677E-04 |
| SR | 56_Ba | 2.7015 | [3.401, 3.623] | [2.701, 4.322] | 0.137 | 5.551E-17 | 9.629E-18 | 4.269E-09 | 3.231E-10 | -1.260E-10 | 2.757E-03 |
| SR | 60_Nd_new | 2.6059 | [3.273, 3.503] | [2.606, 4.170] | 0.147 | 5.551E-17 | 1.514E-17 | 1.838E-10 | 5.638E-11 | 1.213E-10 | 2.799E-02 |
| SR | 74_W_d1 | 1.2736 | [1.420, 1.891] | [1.274, 2.038] | 0.617 | 3.158E-11 | 1.290E-16 | 3.369E-09 | 1.142E-10 | 3.123E-11 | 6.503E-07 |
| SR | 83_Bi_d1 | 1.0823 | [1.130, 1.684] | [1.082, 1.732] | 0.854 | 1.777E-11 | 1.179E-16 | 1.229E-08 | 1.806E-10 | 3.946E-11 | 1.481E-06 |

The residual rho - rhops - rhoc beyond rcmax is <= 2e-10 and
tau - taups - tauc is <= 3e-8. So the change of the model core charge is
<= 2e-16 (roundoff) and the change of the model tau is <= 5e-10, located in
[rcmax, 1.6 rcmax].

### Numerical comparison (old = commit O6, new = commit O3)

Full-precision quantities (HP builds). "max dE_AE eig" is the largest change
of an AE eigenvalue; "max d eps_PS" is the largest change of a valence
pseudo-eigenvalue (et of the `<|KE,VLOC,VKB|>` table; state labelled by the
pseudo n).

| mode | test | Etot old (Ha) | dEtot (Ha) | rel | max dE_AE eig (state) | rel | Epseudo old (Ha) | dEpseudo (Ha) | max d eps_PS (state) | max d ghost E_basis | max d diag e_in |
|---|---|---|---|---|---|---|---|---|---|---|---|
| NR | 06_C_ae | -37.7557612011 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -27.0075297844 | -1.2e-10 | 0.0 | 0e+00 | 0e+00 |
| NR | 14_Si | -289.3126349588 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -2.5830164398 | 2.6e-13 | 0.0 | 0e+00 | 0e+00 |
| NR | 19_K_st | -599.8887305403 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -15.3739247673 | 3.9e-13 | -1.2e-13 (2p) | 0e+00 | 0e+00 |
| NR | 20_Ca2 | -677.5359056185 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -17.7146958088 | -4.0e-12 | 0.0 | 0e+00 | 0e+00 |
| NR | 29_Cu | -1640.5216656905 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -51.8132977439 | 2.4e-13 | 7.1e-15 (2s) | 0e+00 | 0e+00 |
| NR | 38_Sr | -3133.3812874945 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -16.0564838690 | -3.6e-12 | 0.0 | 0e+00 | 0e+00 |
| NR | 44_Ru | -4443.6252706235 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -35.1043688066 | 9.9e-14 | 0.0 | 0e+00 | 0e+00 |
| NR | 52_Te2 | -6614.3627218567 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -39.3860409296 | 3.4e-13 | 2.2e-14 (1s) | 0e+00 | 0e+00 |
| NR | 56_Ba | -7886.3352132502 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -14.0606365387 | -1.8e-11 | 2.6e-12 (2p) | 0e+00 | 0e+00 |
| NR | 60_Nd_new | -9286.7395088341 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -16.3155615914 | -5.0e-12 | 1.2e-12 (1s) | 0e+00 | 0e+00 |
| NR | 74_W_d1 | -15291.7182401024 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -369.3343788520 | 1.3e-12 | 0.0 | 0e+00 | 0e+00 |
| NR | 83_Bi_d1 | -20099.9787391176 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -654.4840592277 | 1.6e-11 | 0.0 | 0e+00 | 0e+00 |
| SR | 06_C_ae | -37.7556979539 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -27.0191030705 | 1.3e-10 | -3.7e-15 (2p) | 0e+00 | 0e+00 |
| SR | 14_Si | -289.3007468797 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -2.5869656941 | 2.4e-13 | 4.4e-14 (1s) | 0e+00 | 0e+00 |
| SR | 19_K_st | -599.8088924508 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -15.4365371190 | 5.3e-13 | -1.2e-13 (2p) | 0e+00 | 0e+00 |
| SR | 20_Ca2 | -677.4257930936 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -17.7626346342 | -7.9e-12 | 1.0e-12 (2p) | 0e+00 | 0e+00 |
| SR | 29_Cu | -1639.3905858766 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -52.1837937213 | -2.6e-13 | 1.2e-14 (3d) | 0e+00 | 0e+00 |
| SR | 38_Sr | -3127.0498911419 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -16.2869118395 | -2.6e-11 | 1.5e-12 (2p) | 0e+00 | 0e+00 |
| SR | 44_Ru | -4427.2204069674 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -35.8991433273 | -2.9e-13 | 6.6e-14 (3d) | 0e+00 | 0e+00 |
| SR | 52_Te2 | -6564.5625253813 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -38.5999284187 | 1.1e-13 | 1.1e-14 (2p) | 0e+00 | 0e+00 |
| SR | 56_Ba | -7803.7856295321 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -14.5042279347 | -3.4e-11 | 5.9e-12 (2p) | 0e+00 | 0e+00 |
| SR | 60_Nd_new | -9153.4132824831 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -17.1253518328 | 1.4e-11 | -6.7e-12 (3d) | 0e+00 | 0e+00 |
| SR | 74_W_d1 | -14670.7078028723 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -389.2532398106 | 4.1e-12 | -7.9e-14 (2s) | 0e+00 | 0e+00 |
| SR | 83_Bi_d1 | -18526.7586047331 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -666.2789562091 | 2.4e-12 | -4.9e-14 (3p) | 0e+00 | 0e+00 |

AE quantities cannot change (the model core is built after the AE atom), and
they do not. Pseudoatom energies change by <= 1.3e-10 Ha (C), valence
pseudo-eigenvalues by <= 7e-12 Ha. That is at the level of the roundoff
differences introduced by any recompilation (compare the SR columns of the O8
table, where the solver code that runs did not change and Epseudo still
moves by up to 6.6e-10 Ha). In the printed main
output nothing changes: energies, eigenvalues, diagnostic and ghost tests,
`!r` (model core), `!t` (taumodps) and `!vt` are identical. Only the UPF dumps
of 19_K_st and 56_Ba change, at the 1e-9 level (`PP_TAUMOD`, `PP_TAUATOM`,
`PP_RHOATOM`, wave-function blocks <= 1e-10). This matches the predicted model
tau change. The psp8/PSML dumps of Si, Ca, Te, Nd change only within their
run-to-run noise.

**Refs.** Not regenerated for O3. No checked quantity and no printed
main-output number changes, and the dump changes (1e-9) are far below the
existing differences between the refs and this machine (1e-13 to 1e-5).
Copying outputs would only have imported machine noise into the O3 commit.
The NR refs are regenerated in the O8 commit, which includes the O3 effect.

## O8: NR series start of the AE meta-GGA solvers

**Bug.** `lschfb_m` (AE bound states: `sratom_m` SCF, projector states,
valence states, `wellstate_m`, `run_diag_m`, `run_plot_m`) and `lschfs_m`
(AE outward solutions at fixed energy: log derivatives `fphsft_m`,
`run_diag_m`, `run_plot_m`) solve

    1/2 P (u'' - l(l+1) u/r^2) + 1/2 P' (u' - u/r) + (E - v) u = 0,   P = 1 + vtau.

They start the outward integration at mesh points 1-4 with
`u = r^gamma - Z r^2` (l = 0) and `u = r^gamma` (l > 0). In NR mode
(fss = 1e-24) gamma is Hamann's j-averaged Dirac exponent:

* l = 0: gamma = 1 and a1 = -Z. This is the correct NR start only for
  vtau(0) = 0.
* l > 0: gamma -> (l^2 + (l+1)^2)/(2l+1) = (2l^2+2l+1)/(2l+1), i.e. 5/3 for
  p, 13/5 for d, 25/7 for f, instead of l+1. This is the wrong exponent even
  for vtau = 0, and the r^(l+2) term is missing.

The out-to-10/back-to-1 restart in both routines largely repairs a poor start,
which is why the effect is small.

**Derivation of the correct start.** Write v = -Z/r + v0 + ... and
P = P0 + P1 r + ... (P0 = 1 + vtau(0), P1 = vtau'(0)), and try
u = r^(l+1) (1 + a1 r):

    u'' - l(l+1) u/r^2 = 2 a1 (l+1) r^l + ...
    u' - u/r           = l r^l + a1 (l+1) r^(l+1)
    (E - v) u          = Z r^l + ...

The r^(l-1) terms cancel identically (indicial exponent l+1, independent of
P0). At order r^l:

    P0 a1 (l+1) + P1 l/2 + Z = 0   =>   a1 = -(Z + P1 l/2) / (P0 (l+1)).

This is the formula of `dmg_integrate_out` (NR branch) on branch
`relativistic-mgga`, which was ported unchanged, including the estimate
P1 = (vtau(2)-vtau(1))/(rr(2)-rr(1)).

**Fix** (NR, `srel=.false.`, only):

* `gamma = l+1`. This is also used in the r < rr(1) piece of the
  normalization integral (negligible change).
* `u = r^(l+1) (1 + a1 r)`, `up = al r^(l+1) ((l+1) + (l+2) a1 r)` at points
  1-4, in both `lschfb_m.f90` and `lschfs_m.f90`.
* Guard: the gamma expressions now use `sqrt(max(.,0))`. With the new code,
  `-O3 -ffast-math` evaluated the l > 0 expression speculatively for l = 0
  (`ll**2 - fss*zz**2 < 0`) and tripped the invalid-FPE trap (SIGILL on arm64)
  in the unit test. The arguments are positive whenever the result is used,
  so gamma is bitwise unchanged (checked for Z = 20, 29, 56, 83, l = 0-3). The
  same guard is used in `dmg_gamma`.

**Not changed (reported):**

* **SR start** (`srel=.true.`, both routines): `r^gamma - Z r^2` (l = 0) and
  `r^gamma` (l > 0). Near the nucleus the implemented SR equation has
  1 + fss(E-v)/2 ~ fss Z/(2r). Then `cfmp + frp -> 0` and
  `cfm + fr -> al^2 (l(l+1) + 1 - fss Z^2)`, so the indicial exponent is
  sqrt(l(l+1) + 1 - (Z/c)^2), the Koelling-Harmon value. This equals gamma
  for l = 0, but **not for l > 0**: for p at Z = 29 it is 1.719 against
  1.652. The -Z r^2 term is the NR (vtau = 0) coefficient. So the SR start is
  also not the exact series, but this regime only holds for
  r << fss Z/2 (r(1)/(fss Z/2) ~ 19/Z^2, so it does not hold at all for C).
  Left as is, as instructed; the derivation above is quick and should be
  checked before acting on it.
* `lschfb.f90` (non-meta GGA solver, used by `sratom` only for the "PBE"
  column of the input echo) has the same NR l > 0 exponent issue (start
  `r^gamma` for all l). It is identical to upstream oncvpsp and has no vtau,
  so it is left unchanged.
* `lschps_m`, `lschpsbar_m` (pseudo-potential solvers, start r^(l+1), no
  Coulomb singularity) and `lschkb_m` (projector-based series) have a
  different start, which does not depend on Z. They would need the P1 l/2
  term only if vtaumodps'(0) != 0 for l > 0, and are not changed.

### Before/after unit test: `tests/unit_fixes/`

`test_nr_start.f90` calls the new routines and unmodified copies of the old
ones (`lschfb_m_orig.f90`, `lschfs_m_orig.f90`, renamed `_orig`) on the
metapsp mesh (amesh = 1.003, rr1 = 5e-4/Z; rmax = 200 for Z = 3 and 200/Z for
Z = 50, as in U4 of `tests/unit/test_dirac_mgga.f90` on `relativistic-mgga`).
Build and run with `cd tests/unit_fixes && make run`, after `make all` in
`src/`. Cases:

* **A0**: hydrogen, vtau = 0, E = -Z^2/(2n^2).
* **A**: hydrogen, vtau = 0.3, E = -Z^2/(2n^2(1+vtau)).
* **B**: P = 1.3 + 0.4 r e^-r, so vtau'(0) = 0.4. v is constructed so that
  u = r^(l+1) e^(-kap r) is the exact n = l+1 state with E = -P0 kap^2/2
  (kap = Z/(P0(l+1)); v = -Zeff/r + regular, Zeff = Z - P1 l/2).
* **S**: `lschfs_m` at the exact energy of case B; relative error of the log
  derivative up/(al r u) at r = (l+1)/(2 kap).

Pass criterion: new relative error <= 1e-9. Result: 34 passed, 0 failed. The
3s state with vtau = 0.3 is skipped because `lschfb_m` returns ierr = -1 from
the 0.9 E guess (no turning point during the energy search), with the old and
the new start alike: this is not related to the start.

| case | Z | old max rel. error | new max rel. error |
|---|---|---|---|
| A0 (vtau=0), l>0 | 3 | 7.1e-11 | 7.1e-11 |
| A0 (vtau=0), l>0 | 50 | 7.7e-11 | 7.1e-11 |
| A (vtau=0.3) 1s | 3 | **1.63e-8** | 9.1e-12 |
| A 2s | 3 | 8.2e-9 | 3.0e-11 |
| A 1s | 50 | **1.81e-7** | 2.4e-10 |
| A 2s | 50 | 9.1e-8 | 1.2e-10 |
| A l>0 | 3, 50 | 9e-12 to 7.4e-11 | 9e-12 to 7.1e-11 |
| B l=0 (vtau'(0)=0.4) | 3 / 50 | 1.6e-8 / 1.8e-7 | 9.5e-12 / 2.4e-10 |
| B l=1,2 | 3 / 50 | 8e-12 to 1.8e-11 | 8e-12 to 1.8e-11 |
| S l=0 log-derivative | 3 / 50 | 4.2e-8 / 4.9e-7 | 6.8e-12 / 6.2e-10 |
| S l=1,2 | 3 / 50 | 3e-12 to 3.7e-11 | 2.3e-11 to 3.7e-11 |

This reproduces the numbers quoted from `relativistic-mgga` (1.6e-8 at Z=3 and
1.8e-7 at Z=50). The wrong l > 0 exponent of the old start costs almost
nothing: the restart repairs it, and it shows at most as 1.7e-11 -> 9e-12
(2p, Z=50). The vtau(0) error of the l = 0 start is the significant part.

### Numerical comparison on the reference tests (old = commit O3, new = O8)

Full-precision quantities (HP builds):

| mode | test | Etot old (Ha) | dEtot (Ha) | rel | max dE_AE eig (state) | rel | Epseudo old (Ha) | dEpseudo (Ha) | max d eps_PS (state) | max d ghost E_basis | max d diag e_in |
|---|---|---|---|---|---|---|---|---|---|---|---|
| NR | 06_C_ae | -37.7557612011 | -1.8e-11 | 4.7e-13 | 2.3e-08 (1s) | 2.3e-09 | -27.0075297845 | 4.9e-08 | 2.3e-08 (1s) | 0e+00 | 0e+00 |
| NR | 14_Si | -289.3126349588 | -4.7e-11 | 1.6e-13 | 1.9e-07 (1s) | 2.9e-09 | -2.5830164398 | 2.7e-09 | 8.2e-10 (1s) | 0e+00 | 0e+00 |
| NR | 19_K_st | -599.8887305403 | 1.6e-10 | 2.7e-13 | 2.7e-07 (1s) | 2.1e-09 | -15.3739247673 | 4.5e-09 | 2.2e-09 (1s) | 0e+00 | 0e+00 |
| NR | 20_Ca2 | -677.5359056185 | 2.3e-10 | 3.4e-13 | 2.9e-07 (1s) | 2.0e-09 | -17.7146958088 | 2.8e-09 | 2.5e-09 (1s) | 0e+00 | 0e+00 |
| NR | 29_Cu | -1640.5216656905 | 1.0e-09 | 6.3e-13 | 4.3e-07 (1s) | 1.3e-09 | -51.8132977439 | 8.5e-09 | 5.8e-09 (1s) | 0e+00 | 0e+00 |
| NR | 38_Sr | -3133.3812874945 | 2.4e-09 | 7.8e-13 | 5.8e-07 (1s) | 1.0e-09 | -16.0564838690 | 2.5e-09 | 1.1e-09 (1s) | 0e+00 | 0e+00 |
| NR | 44_Ru | -4443.6252706235 | 3.7e-09 | 8.3e-13 | 6.8e-07 (1s) | 8.6e-10 | -35.1043688066 | 3.1e-09 | 2.1e-09 (1s) | 0e+00 | 0e+00 |
| NR | 52_Te2 | -6614.3627218567 | 5.8e-09 | 8.8e-13 | 8.1e-07 (1s) | 7.2e-10 | -39.3860409296 | -2.4e-09 | 3.1e-10 (1s) | 0e+00 | 0e+00 |
| NR | 56_Ba | -7886.3352132502 | 7.1e-09 | 9.0e-13 | 8.7e-07 (1s) | 6.7e-10 | -14.0606365387 | 1.9e-09 | 5.2e-10 (1s) | 0e+00 | 1e-07 |
| NR | 60_Nd_new | -9286.7395088341 | 8.5e-09 | 9.2e-13 | 9.4e-07 (1s) | 6.2e-10 | -16.3155615914 | 1.4e-09 | 6.7e-10 (1s) | 0e+00 | 0e+00 |
| NR | 74_W_d1 | -15291.7182401024 | 1.4e-08 | 9.3e-13 | 1.2e-06 (1s) | 5.0e-10 | -369.3343788520 | -1.9e-09 | 6.5e-09 (1s) | 0e+00 | 0e+00 |
| NR | 83_Bi_d1 | -20099.9787391176 | 1.9e-08 | 9.4e-13 | 1.3e-06 (1s) | 4.4e-10 | -654.4840592277 | 1.6e-08 | 8.1e-09 (1s) | 0e+00 | 0e+00 |
| SR | 06_C_ae | -37.7556979539 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -27.0191030704 | 1.1e-14 | -1.8e-15 (1s) | 0e+00 | 0e+00 |
| SR | 14_Si | -289.3007468797 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -2.5869656941 | 8.9e-16 | 0.0 | 0e+00 | 0e+00 |
| SR | 19_K_st | -599.8088924508 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -15.4365371190 | 0.0e+00 | 0.0 | 0e+00 | 0e+00 |
| SR | 20_Ca2 | -677.4257930936 | 1.1e-13 | 1.7e-16 | 2.8e-13 (1s) | 1.9e-15 | -17.7626346342 | 9.7e-12 | 2.5e-14 (2p) | 0e+00 | 0e+00 |
| SR | 29_Cu | -1639.3905858766 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -52.1837937213 | 1.4e-13 | -1.9e-15 (3d) | 0e+00 | 0e+00 |
| SR | 38_Sr | -3127.0498911419 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -16.2869118396 | 8.0e-11 | 2.2e-16 (1s) | 0e+00 | 0e+00 |
| SR | 44_Ru | -4427.2204069674 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -35.8991433273 | 3.6e-14 | -4.4e-16 (1s) | 0e+00 | 0e+00 |
| SR | 52_Te2 | -6564.5625253813 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -38.5999284187 | -1.4e-14 | 4.4e-16 (1s) | 0e+00 | 0e+00 |
| SR | 56_Ba | -7803.7856295321 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -14.5042279347 | 1.8e-15 | 4.4e-16 (1s) | 0e+00 | 0e+00 |
| SR | 60_Nd_new | -9153.4132824831 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -17.1253518328 | -1.1e-14 | 2.2e-16 (1s) | 0e+00 | 0e+00 |
| SR | 74_W_d1 | -14670.7078028723 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -389.2532398106 | 0.0e+00 | 0.0 | 0e+00 | 0e+00 |
| SR | 83_Bi_d1 | -18526.7586047331 | 0.0e+00 | 0.0e+00 | 0.0 | 0.0e+00 | -666.2789562091 | 6.6e-10 | -6.0e-14 (2p) | 0e+00 | 0e+00 |

* **NR.** All s AE eigenvalues move up by a nearly uniform relative 3-4e-10
  (Bi: 1s +1.3e-6 Ha, 2s +1.4e-7, ..., 6s +1.7e-10). The largest shift is
  always 1s: 2.3e-8 Ha (C) to 1.3e-6 Ha (Bi), relative 4e-10 to 3e-9. l > 0
  eigenvalues move by <= 2e-9 Ha (relative 1e-12 to 1e-10). The AE total
  energy changes by <= 1.9e-8 Ha (Bi), relative <= 9.4e-13 (stationarity). The
  pseudoatom energy changes by <= 4.9e-8 Ha (C), valence pseudo-eigenvalues
  by <= 2.3e-8 Ha. These relative errors are consistent with the unit test
  (1.6e-8 for vtau(0) = 0.3) and the small vtau(0) of the AE r2SCAN atoms.
* **Printed NR outputs:** all checked quantities are within tolerance.
  Energies and eigenvalues print identically except for last-digit flips:
  Epseudo of 06_C_ae (-2.70075298 -> -2.70075297E+01) and one `e in` of the
  56_Ba diagnostic test (1e-7). Other last-digit changes (1e-6 to 1e-7)
  appear in the constraint-consistency tables, `!r`, `!p`, `!J`, `!L`, `!C`,
  and the UPF/psp8/PSML dumps.
* **SR.** The SR start is not changed. 11 of the 12 SR outputs are
  identical to O3 in the main output (dumps differ only by run-to-run noise
  and PSML uuid/date). 20_Ca2 SR
  differs at roundoff level (AE energy 1e-13, eigenvalues 3e-13, but up to
  1e-7 in the printed constraint-consistency derivatives at rc and in
  `!r`/`!p`). A variant with only the `sqrt(max(.,0))` guard (gamma bitwise
  identical) reproduces exactly this output. So the change comes from
  different code generation of the edited routines under `-O3 -ffast-math`,
  not from a change of algorithm. The constraint-consistency output of Ca SR
  is that sensitive to roundoff.

**Refs.** `tests/refs/*` (the 12 NR refs) are regenerated from the O8 outputs
of this machine. Same line counts except 20_Ca2 and 60_Nd_new, whose PSML
section comes from the current PSML writer (uuid/date, "20." number format,
line breaks). That change already exists between the old refs and current
`main` and is not part of the fix. Per test, the number of changed lines
"old ref -> new ref" is similar to "old ref -> this machine before O8", so the
regenerated refs also absorb the machine/compiler roundoff and that PSML
formatting. `tests/refs_sr/*` are **not** regenerated: SR results change only
by the roundoff described above.

| test (NR ref) | lines changed old ref -> new ref | old ref vs this machine before O8 | O3 -> O8 on this machine |
|---|---|---|---|
| 06_C_ae | 180 | 175 | 141 |
| 14_Si | 2734 | 2738 | 2734 |
| 19_K_st | 4518 | 1754 | 4532 |
| 20_Ca2 | 3321 | 3476 | 3118 |
| 29_Cu | 146 | 88 | 111 |
| 38_Sr | 219 | 108 | 190 |
| 44_Ru | 174 | 141 | 71 |
| 52_Te2 | 2952 | 2962 | 2964 |
| 56_Ba | 4032 | 3415 | 4160 |
| 60_Nd_new | 4212 | 3902 | 3962 |
| 74_W_d1 | 181 | 134 | 178 |
| 83_Bi_d1 | 389 | 252 | 359 |

## Summary of largest effects

| fix | quantity | largest change (Ha) | relative |
|---|---|---|---|
| O6 | none (error messages only) | 0 | 0 |
| O3 | model tau (taudiff) | 5e-10 (4 pi units) | n/a |
| O3 | model rho (rhodiff) | 2e-16 | roundoff |
| O3 | Epseudo, eps_PS | 1.3e-10, 7e-12 | 5e-12 (roundoff level) |
| O8 | AE 1s eigenvalue | 1.3e-6 (Bi) | 4.4e-10 (Bi), 2.9e-9 (Si) |
| O8 | AE total energy | 1.9e-8 (Bi) | 9.4e-13 |
| O8 | Epseudo | 4.9e-8 (C) | 1.8e-9 |
| O8 | valence pseudo-eigenvalue | 2.3e-8 (C, 1s) | 2.3e-9 |
| O8 (unit test) | NR hydrogen vtau=0.3, 1s | | 1.6e-8 (Z=3), 1.8e-7 (Z=50) -> 1e-11, 2e-10 |
