# Before/after test of the NR series start of lschfb_m / lschfs_m (fix O8).
# Usage (after "make all" in src/):   cd tests/unit_fixes && make run
include ../../make.inc

SRC  = ../../src
OBJS = $(SRC)/lschfb_m.o $(SRC)/lschfs_m.o $(SRC)/aeo.o $(SRC)/fcrossover.o
ORIG = lschfb_m_orig.o lschfs_m_orig.o

all: test_nr_start.x

%.o: %.f90
	$(F90) $(FFLAGS) -c $<

test_nr_start.x: test_nr_start.f90 $(ORIG) $(OBJS)
	$(F90) $(FFLAGS) -o $@ test_nr_start.f90 $(ORIG) $(OBJS)

run: test_nr_start.x
	./test_nr_start.x

clean:
	/bin/rm -f *.o *.mod *.x
	/bin/rm -rf *.dSYM
