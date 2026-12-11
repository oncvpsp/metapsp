# Makefile for ONCVPSP
#
# Copyright (c) 1989-2026 by D. R. Hamann, Mat-Sim Research LLC and Rutgers University
# Copyright (c) 2015-2017 by Alberto Garcia (PSML part)
# Copyright (c) 2026 by Matthieu Verstraete (refactoring, libxc interface)
#

include ../make.inc

# xmlf90 (XML writing, for PSML output). By default the bundled wxml
# subset in xmlf90-wxml/ is built and used. Set XMLF90_ROOT in make.inc
# to link an external xmlf90 installation instead; if its .mod files are
# not in $(XMLF90_ROOT)/include, also set XMLF90_INCDIR.
# Run "make clean" in src/ after changing this setting.
WXML_DIR  = xmlf90-wxml
ifdef XMLF90_ROOT
  XMLF90_INCDIR ?= $(XMLF90_ROOT)/include
  WXML_LIB  =
  WXML_LIBS = -L$(XMLF90_ROOT)/lib -lxmlf90
  WXML_INC  = -I$(XMLF90_INCDIR)
else
  WXML_LIB  = $(WXML_DIR)/libwxml.a
  WXML_LIBS = -L$(WXML_DIR) -lwxml
  WXML_INC  = -I$(WXML_DIR)
endif

# libxc: optional, controlled by LIBXC_ROOT in make.inc
ifdef LIBXC_ROOT
  LIBXC_OBJ  = exc_libxc.o
  LIBS      += -L$(LIBXC_ROOT)/src/.libs -L$(LIBXC_ROOT)/lib -lxc
  FFLAGS    += -I$(LIBXC_ROOT)/src
  FCCPPFLAGS += -I$(LIBXC_ROOT)/include
  CPPFLAGS  += -I$(LIBXC_ROOT)/include
else
  LIBXC_OBJ  = exc_libxc_stub.o
endif

OBJS_ALLM =	globalmath_loc.o r2scanmod.o derivs.o \
		$(LIBXC_OBJ) fcrossover.o fphsft_m.o gnu_script_m.o \
		lschfb_m.o lschfs_m.o lschkb_m.o lschps_m.o \
		lschvkbbe_m.o lschvkbb_m.o lschvkbs_m.o polysmooth.o \
                gauss_smooth.o \
		pspot_m.o rtloc_m.o run_diag_m.o excr2scan01_m.o upfout_m.o \
		run_optimize_m.o run_phsft_m.o run_plot_m.o run_vkb_m.o \
		sratom_m.o vkboutwf_m.o vkbphsft_m.o vout_m.o wellstate_m.o \
		run_ghosts_m.o lschpsbar_m.o psatom_m.o run_config_m.o

OBJS_ALL =	m_getopts.o m_pspfiles.o \
		aeo.o check_data.o const_basis.o dpnint.o \
		eresid.o exchdl.o exc_off_pbe.f excpzca.o excwig.o \
		fpovlp.o linout.o lschfb.o \
		optimize.o \
		qroots.o sbf8.o sbf_basis_con.o \
		sbf_basis.o sbf_rc_der.o sratom.o tfapot.o \
		vout.o vpinteg.o vploc.o wf_rc_der.o

OBJS_M =	oncvpsp_m.o

OBJS_MX =	oncvpsp_mx.o

OBJS_PSML = 	m_uuid.o m_psmlout_m.o


OBJS_OPSPM =	$(OBJS_ALL) $(OBJS_ALLM) $(OBJS_PSML) $(OBJS_M)

OBJS_OPSPMX =	$(OBJS_ALL) $(OBJS_ALLM) $(OBJS_PSML) $(OBJS_MX)

all: oncvpspm oncvpspmx

ifndef XMLF90_ROOT
# Build the bundled wxml library
$(WXML_LIB):
	$(MAKE) -C $(WXML_DIR) module
endif

oncvpspm:	$(WXML_LIB) $(OBJS_OPSPM)
		$(FLINKER) -o oncvpspm.x $(OBJS_OPSPM) $(WXML_LIBS) $(LIBS)

oncvpspmx:	$(WXML_LIB) $(OBJS_OPSPMX)
		$(FLINKER) -o oncvpspmx.x $(OBJS_OPSPMX) $(WXML_LIBS) $(LIBS)

# m_psmlout_m needs the wxml .mod files (bundled library only)
ifndef XMLF90_ROOT
m_psmlout_m.o: $(WXML_LIB)
endif

#
# This file might need to be compiled without optimization
#
exc_off_pbe.o: FFLAGS=$(FFLAGS_NOCHECKS)

# -o <radix>: separate pseudopotential files (m_pspfiles)
m_pspfiles.o: m_getopts.o
linout.o upfout_m.o m_psmlout_m.o oncvpsp_m.o oncvpsp_mx.o: m_pspfiles.o

# Clear the default suffix list first: otherwise make's built-in Modula-2
# rule (.mod.o) takes a Fortran module file such as r2scanmod.mod as the
# source of r2scanmod.o, and edits to r2scanmod.F90 are never recompiled.
.SUFFIXES:
.SUFFIXES: .c .o .f .f90 .F90

.F90.o:
	$(FCCPP) $(FCCPPFLAGS) $*.F90  > $*_cpp.f90
	$(F90) $(FFLAGS) $(WXML_INC) $(INC) -o $*.o -c $*_cpp.f90

.f90.o:
	$(F90) $(FFLAGS) $(WXML_INC) $(INC) -c $*.f90

.f.o:
	$(F90) $(FFLAGS) $(INC) -c $*.f

.c.o:
	$(CC) $(CFLAGS) $(INC) -c $*.c

clean:
	 /bin/rm -f *.o  *.d  *.mod *.log *_cpp.f90
	 $(MAKE) -C $(WXML_DIR) clean
