# arch to compile for; min. required for SLEEF is haswell (AVX2+FMA)
ARCH = cascadelake

# SIMD = [AVX2, AVX512, NONE] ; explicit optimizations with SIMD instructions.
# SIMD=NONE implies usege of sincos function, otherwise the SLEEF library is used.
# It does not affect SIMD optimizations by the compiler and FFTW3 dispatchers.
SIMD = AVX2
# legacy option: USE_AVX2_SINCOS

# PREC = [FLOAT, DOUBLE] precission used in the spindown loop and for output
PREC = FLOAT

#FFTW_DIR = $(CONDA_PREFIX)
FFTW_DIR = /opt/fftw/3.3.10-gcc11-mvapich2/
HDF5_DIR = /opt/hdf/hdf-1.14.5/

#-------------------- EDIT BELOW WITH CAUTION --------------

INIPARSER_DIR = ../../../utils/iniparser

ifeq ($(strip $(SIMD)), NONE)
	PERF = sincos-${PREC}
	SINCOS = GNUSINCOS
	VCFLAGS =
	VLDFLAGS =
	VLIBS =
else
	PERF = ${SIMD}-${PREC}
	SINCOS = SLEEF
	SPATH = lib/sleef-3.6
	VCFLAGS  = -DUSE_${SIMD} -I$(SPATH)/include
	VLDFLAGS = -L$(SPATH)/lib64
	VLIBS = -lsleef
endif

ifeq ($(strip $(PREC)), FLOAT)
	FFTW_FLOAT_LIBS = -lfftw3f -lfftw3f_omp
else
	FFTW_FLOAT_LIBS =
endif


#TARGET = gwsearch-${ARCH}-$(shell echo $(PERF) | tr A-Z a-z)-oldtrig
TARGET = gwsearch-${ARCH}-$(shell echo $(PERF) | tr A-Z a-z)

VER := "\"$(shell git rev-parse HEAD)\""

CC = gcc -std=gnu17 -static-libgcc -fopenmp #-flto

# TIMERS=1 measure total time, TIMERS=3 measure spindown loop time
# PREFIX is the default output directory
CFLAGS = -DPREFIX="./candidates" -DCODEVER=$(VER) -DTIMERS=3 -D$(SINCOS) -UUSE_LOCKING  -DCOMP_${PREC} -DSCI_RUN=${SCI_RUN} ${VCFLAGS} #-DVERBOSE
CFLAGS += -I$(FFTW_DIR)/include -I$(HDF5_DIR)/include -I$(INIPARSER_DIR)/src
CFLAGS += -g -Wall -Wno-unused \
	  -O3 -ffast-math  -funsafe-loop-optimizations -funroll-loops \
	  -march=$(ARCH) -mtune=$(ARCH)


LDFLAGS = -L$(FFTW_DIR)/lib -L $(HDF5_DIR)/lib ${VLDFLAGS} -L$(INIPARSER_DIR)
LDLIBS = -Wl,--dynamic-linker=/lib64/ld-linux-x86-64.so.2 \
	 -static -lfftw3 -lfftw3_omp $(FFTW_FLOAT_LIBS) ${VLIBS} \
	 -lgsl -lgslcblas -liniparser \
	 -Wl,-Bdynamic,-rpath=$(HDF5_DIR)/lib -lc -lm -lrt -lhdf5 -lhdf5_hl


all: veclib $(TARGET)

ifeq ($(strip $(SINCOS)),SLEEF)
veclib:
	@echo -e "\nUsing prebuild SLEEF library from: $(SPATH)\n"
endif

SRC = main.c jobcore.c auxi.c settings.c init.c  timer.c spinmod.c io.c common.c
INC = jobcore.h settings.h auxi.h timer.h init.h struct.h io.h common.h
DEPS = $(SRC) $(INC) Makefile

$(TARGET): $(DEPS)
	$(CC) $(LDFLAGS) -o $@ $(SRC) $(CFLAGS) $(LDLIBS)

clean:
	rm -f *.o

uninstall: clean
	rm -f $(TARGET)

.PHONY: all $(TARGET) veclib clean uninstall

#----------------------------------------------

# Standalone tool: reads a search .ini file ([search], [injections] and [sigen] sections)
# and writes injection files for read_injection(); fpo() and get_fdot_range() are
# taken from common.c, so the band and spindown range are the same as in the search.
SIGEN_SRC = sigen.c auxi.c common.c

sigen: $(SIGEN_SRC) struct.h auxi.h common.h Makefile
	$(CC) $(VLG_CFLAGS) -o $@ $(SIGEN_SRC) $(VLG_LIBS)

#----------------------------------------------

# Standalone tool: reads a search .ini file and writes out vlines.dat
# (veto lines found in the given band). vlinegen.c holds only main(); the veto
# line code it uses - extract_band_vlines(), line_in_band(), narrow_down_band(),
# lines_veto_fraction() and compared2c() - lives in common.c and is shared with
# the search, so no search code is duplicated and the same sources are linked
# as for the search itself (minus main.c, jobcore.c, spinmod.c, io.c, timer.c).
VLG_CFLAGS = -DCOMP_FLOAT -I$(FFTW_DIR)/include -I$(INIPARSER_DIR)/src
VLG_LIBS = -L$(FFTW_DIR)/lib -L$(INIPARSER_DIR) \
	   -Wl,-Bdynamic -lc -liniparser -lgsl -lgslcblas \
	   -lfftw3 -lfftw3_omp -lfftw3f -lfftw3f_omp -lhdf5 -lhdf5_hl -lm -lrt

VLG_SRC = vlinegen.c auxi.c init.c settings.c common.c

vlinegen: $(VLG_SRC) settings.h struct.h auxi.h init.h common.h Makefile
	$(CC) $(VLG_CFLAGS) -o $@ $(VLG_SRC) $(VLG_LIBS)
