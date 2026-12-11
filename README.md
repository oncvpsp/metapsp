# metapsp
MetaGGA version of the oncvpsp package to generate pseudopotentials, from Don Hamann

Certain xc functionals are available hard-coded in metapsp, for positive values of the 
iexc input variable. The [Libxc library](http://www.tddft.org/programs/octopus/wiki/index.php/Libxc)
is now supported to provide all other functionals: use a negative value of iexc, combining
the correlation and exchange codes from Libxc, e.g. -001009 for LDA,  -101130 for GGA-PBE,
or -642645 for R2SCAN01.

## Installation

### With CMake

not enabled yet. Should be easy to import from oncvpsp normal repo

### With make

1. Edit `make.inc` (or copy it from older oncvpsp-3*)

2. `make all >& make.log`

3. `cd tests/data; evaluate TEST.report`

The code provided here is intended for a Linux or Unix system with a Fortran compiler.
Your system must have LAPACK and BLAS installed to compile ONCVPSP, and
gnuplot installed and in your `$PATH` to run it as recommended.  If these are
not already on your system, they are available from <www.netlib.org/lapack>
and <www.gnuplot.info>. 

To take advantage of the improved graphics in release 3.1.1, gnuplot
version 4.6 (or later) is required (see [release_notes.md](doc/release_notes.md)
for a workaround if this is not available).

To compile, edit the `make.inc` file in this directory appropriately for your
libraries, compiler, and optimization flags. 
You should add flags for the Libxc library linking, e.g.:

```
LIBXC_ROOT = /Users/username/CODES/LIBXC/libxc

LIBS   += -L$(LIBXC_ROOT)/src/.libs -lxcf03 -lxc
FFLAGS += -I$(LIBXC_ROOT)/src
FCCPPFLAGS += -I$(LIBXC_ROOT)/include
CPPFLAGS += -I$(LIBXC_ROOT)/include
```

and for PSML format output you can use the internal patch in the src/wxml directory, 
or install your own XMLF90 library for xml file format reading/writing:

```
XMLF90_ROOT = /Users/username/CODES/XMLF90/1.6.3/

LIBS += -L$(XMLF90_ROOT)/lib -lxmlf90
FFLAGS += -I$(XMLF90_ROOT)/include
```


Then in the src directory,

    make all >& make.log

and the executables `oncvpspm.x` should be created. Be sure to change the paths to this executable in the scripts `scripts/runm.sh` and `scripts/runmsr.sh`.

To test the executable, you can go to `tests/data` and run the `runm.sh` script for each `<prefix>.dat` file. This produces a `<prefix>.out` file which is compared the `tests/ref/<prefix>.out` files to those in the `refs` and `refs_sr` directories.

## Usage

`oncvpspm.x` is designed to be run by the script `runm.sh` found in `scripts`.
You will probably want to create a new directory in the oncvpsp main
directory for your own psp input data and results. The input should be
named `<prefix>.dat`, and the output will be `<prefix>_m.out`. The command
in your new directory

    ../scripts/runm.sh <prefix>

should run the code (5-10 seconds?), create `<prefix>_m.out` in your directory,
and start gnuplot to lead you through a series of plots ("hit enter to
continue") to evaluate your results.
The command

    ../scripts/replot.sh <prefix>

will do the obvious, and the command

    ../scripts/extract.sh <prefix> <pspdirectory>

will copy the ABINIT-readable pseudopotential file in the psp8 format, the
Quantum ESPRESSO-readable pseudopotential in the UPF format, or the PSML file
to `~/<pspdirectory>` (`<prefix>` is the radix of the output file, e.g. `Si_m`).
The last input datum on the first data line (psfile: psp8, upf, psml, all or
none) determines which formats are produced by METAPSP.

The pseudopotential files are written separately when the radix is given on
the command line:

    oncvpspm.x -o <radix> < <prefix>.dat > <radix>.out

writes `<radix>.psp8`, `<radix>.upf` and `<radix>.psml` (as requested by psfile)
and notes each file in the output ("psp8 file written: ..."); `runm.sh` and
`runmsr.sh` pass `-o <prefix>_m`.  Without `-o` the files are written to the
standard output as before, between "Begin PSPCODE8" or "Begin PSP_UPF" and
"END_PSP" (PSML: from "<?xml" to "</psml>"), and `extract.sh` extracts them
from there.  The plotting data are saved in the `<prefix>_m.out` file.  A copy of the input data is also
saved at the head of the `<prefix>_m.out` file. The remaining text above the
"DATA FOR PLOTTING" line reports a variety of consistency checks, information
about the pseudo wave functions, diagnostic checks, and convergence
information (now also plotted).

The executable `src/oncvpspm.x` is run in non-relativistic mode by `scripts/runm.sh`,
and in scalar-relativistic mode using the same executable but with `scripts/runmsr.sh`.
Please see the files in `doc` directory for details on the code, input file format, etc.

## Documentation

Documentation may one day be available at [https://oncvpsp.github.io/metapsp/](https://oncvpsp.github.io/metapsp/)

## How to cite metapsp

The meta-GGA version of the code has not yet been written up (Feb 2026) but should be soon. It builds on the previous semilocal functional version, oncvpsp. If you use oncvpsp in your research, please consider citing the
[following work](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.88.085117):

> Optimized norm-conserving Vanderbilt pseudopotentials
    D. R. Hamann
    Phys. Rev. B 88, 085117 (2013)
    10.1103/PhysRevB.88.085117

```
@article{PhysRevB.88.085117,
  title = {Optimized norm-conserving Vanderbilt pseudopotentials},
  author = {Hamann, D. R.},
  journal = {Phys. Rev. B},
  volume = {88},
  issue = {8},
  pages = {085117},
  numpages = {10},
  year = {2013},
  month = {Aug},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevB.88.085117},
  url = {https://link.aps.org/doi/10.1103/PhysRevB.88.085117}
}
```

## License

See the [License File](./COPYING).

