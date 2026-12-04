# Finding uninitialized reals: the signalling-NaN heap

gfortran's `-finit-real=snan` starts *local* real variables as signalling
NaNs, so with `-ffpe-trap=invalid` their first arithmetic use before
assignment traps. Allocatable arrays are not covered: `allocate` returns
whatever the heap holds, often zeros or harmless leftovers, so a missing
initialization can go unnoticed for years. The tools here close that gap:

| file | what it does |
|---|---|
| `snanheap.c` | preload library: fills every `malloc` block with signalling NaNs (`0x7FF4000000000000`). On macOS it also prints the exact trap address (see below) |
| `snan_wrap.sh on\|off` | builds the library and replaces `src/oncvpspm.x` with a wrapper that preloads it, so the test scripts run unchanged; `off` restores the executable |
| `where.sh ERRFILE [EXE]` | turns a trap report into `file:line` of the trap and its callers |

The weekly CI workflow (`.github/workflows/weekly.yml`, job `snan-debug`) runs
all test suites this way on Linux.

## Usage

1. Build without optimization and with all checks, e.g. with these `FFLAGS`
   in `make.inc` (as in `.github/ci/make.inc.ubuntu.debug`):

       FFLAGS = -O0 -g -fbacktrace -ffree-line-length-0 -fcheck=all \
                -ffpe-trap=invalid,zero,overflow -finit-real=snan -finit-integer=-999999999

   `-O0` matters: optimized code can drop, reorder or short-circuit the
   reads (an uninitialized read in `qroots.f90` was invisible at `-O3`).
   Leave `underflow` out of `-ffpe-trap`: underflow is a legitimate result of
   the exponentials in the meta-GGA functionals.

2. Wrap the executable and run any test script:

       make -C src all
       sh scripts/debug/snan_wrap.sh on
       sh scripts/run_tests.sh            # or run_psml_libxc.sh, run_libxc_*.sh
       sh scripts/debug/snan_wrap.sh off  # before rebuilding

   A single input: `src/oncvpspm.x < in.dat > out 2> err` (the wrapper), or
   by hand `LD_PRELOAD=$PWD/scripts/debug/snanheap.so src/oncvpspm.bin < in.dat`
   on Linux.

3. If a run traps, find the line:

       sh scripts/debug/where.sh tests/run/nonrel/14_Si_m.err

   `run_tests.sh` keeps stderr in `tests/run/<mode>/<name>_m.err`.

`SNAN_HEAP=0` keeps the library loaded but leaves the heap unfilled, to tell
"depends on uninitialized data" from "depends on the memory layout".

## Platform notes

- **Linux:** `LD_PRELOAD`; gfortran's `-fbacktrace` output is complete
  (`file:line` for every frame), and `where.sh` just prints it.
- **macOS:** `DYLD_INSERT_LIBRARIES`. System Integrity Protection removes
  `DYLD_*` variables when `/bin/sh` and other system binaries start, so setting
  the variable around a test script does not reach the executable; the
  wrapper sets it on the command that starts the executable. On Apple Silicon
  floating-point traps arrive as `SIGILL`, and gfortran's backtrace there has no
  line numbers and drops the frame that trapped (callers then look off by
  one). The library therefore installs its own `SIGILL`/`SIGFPE` handler,
  which writes `LOADADDR`, `PC` and `RET` lines to stderr, and `where.sh`
  resolves them with `atos`.

## What it found (December 2026)

- `vout_m.f90`: `gauss_smooth` sets only the first `nsm2+20` points of
  `vxcsm`/`vtausm`; the crossover beyond them multiplied the undefined rest by
  zero (NaN × 0 = NaN).
- `oncvpsp_m.f90`, `oncvpsp_mx.f90`: `tautae` was accumulated without ever
  being zeroed, and never used.
- `qroots.f90`: `dlgd*dlgd_last` evaluated at the first iteration, before
  `dlgd_last` is set (Fortran does not short-circuit `.and.`).
- `upfout_m.f90`: the third projector was written without being interpolated
  (fixed separately, PR #9).
