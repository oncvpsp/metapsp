# System-dependent makefile options for ONCVPSP / METAPSP
# This must be carefully edited before executing "make" in src
#
# Copyright (c) 1989-2024 by D. R. Hamann, Mat-Sim Research LLC and Rutgers
# University
 
##### Edit the following lines to correspond to your compilers ####

F77        = /opt/homebrew/bin/gfortran
F90        = /opt/homebrew/bin/gfortran
FLINKER    = $(F90)
CC         = /opt/homebrew/bin/gcc-16
CPP        = /opt/homebrew/bin/cpp-16 -E -C
FCCPP      = /opt/homebrew/bin/cpp-16 -E -C

#FCCPPFLAGS = -ansi -DLIBXC_VERSION=301  #Use this for versions <301
#FCCPPFLAGS = -ansi -DLIBXC_VERSION=400  #Use this for versions >400

CPPFLAGS   = -P -std=c99 -DHAVE_FC_ISO_C_BINDING=1 #-ansi 
FCCPPFLAGS = -P -std=c99 -DHAVE_FC_ISO_C_BINDING=1 #-ansi 


##### Edit the following optimization flags for your system ####

#FFLAGS  = -ffpe-trap=invalid,zero,overflow -g -static
#FFLAGS     = -O1 -funroll-loops  -g -Wall -Wextra -Wno-unused -Wsurprising -fbacktrace -ffree-line-length-0 -fcheck=all -ffpe-trap=invalid,zero,overflow,underflow -finit-real=snan
FFLAGS     = -O3 -ffast-math -funroll-loops  -g -Wall -Wextra -Wno-unused -Wsurprising -fbacktrace -ffree-line-length-0 -fcheck=all -ffpe-trap=invalid,zero,overflow,underflow -finit-real=snan -finit-integer=-999999999

CFLAGS     = -O3		

##### Edit the following LAPACK and BLAS library paths for your system ####

LIBS = -L/Users/mverstra/CODES/LAPACK/ -llapack -lblas

##### libxc library (optional) #####
# To enable libxc support, uncomment LIBXC_ROOT and point it to your
# libxc installation (version 6.x).  Comment it out to build without libxc.
# Run "make clean" in src/ after changing this setting.

LIBXC_ROOT = /Users/mverstra/CODES/LIBXC/6.0.0

##### xmlf90 wxml library (bundled in src/xmlf90-wxml/) #####
#XMLF90_ROOT = /Users/mverstra/CODES/XMLF90/1.6.3/
#LIBS += -L$(XMLF90_ROOT)/lib -lxmlf90
#FFLAGS += -I$(XMLF90_ROOT)/include



