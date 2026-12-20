#Makefile for 2-1/2D Electromagnetic Kokkos-MPI PIC codes

# Uses an installed Kokkos (CMake install) with the CUDA backend, which
# is needed for cuFFT.  The C++ files are compiled with Kokkos'
# nvcc_wrapper, and all programs are linked with it, with mpicxx as its
# host compiler.  FLIBS adds the MPI Fortran libraries.  Set KOKKOS_HOME,
# CUDA_ARCH and CUDAHOME below, or on the make command line, e.g.:
#   make KOKKOS_HOME=$HOME/kokkos-install CUDA_ARCH=sm_80
# CUDA_ARCH must match the Kokkos_ARCH_... Kokkos was built with.

# Makefile gfortran compiler with Linux

#KOKKOS_HOME = $(HOME)/kokkos-install
#CUDA_ARCH = sm_80
#CUDA_ARCH = sm_70
#CUDA_ARCH = sm_90
#CUDAHOME = /usr/local/cuda
#export NVCC_WRAPPER_DEFAULT_COMPILER = mpicxx

# OpenMPI
#MPIFC = mpif90
#MPICC = mpicc
#FLIBS = $(shell mpif90 --showme:link) $(shell $(MPIFC) -print-file-name=libgfortran.so)
# MPICH
#FLIBS = -lmpifort $(shell $(MPIFC) -print-file-name=libgfortran.so)

#CC = gcc

#OPTS90 = -O3 -fallow-argument-mismatch
#OPTS90 = -O3 -fallow-argument-mismatch -fdefault-real-8 -fdefault-double-8

#OPTS03 = -O3 -fallow-argument-mismatch
#OPTS03 = -O3 -fallow-argument-mismatch -fdefault-real-8 -fdefault-double-8

#CCOPTS = -O3 -Wall -std=c99
#CXXOPTS = -O3
#FF03 =

#LOPTS =
#CULIBS = -L$(CUDAHOME)/lib64 -lcufft

#TP12
# Makefile gfortran/gcc + OpenMPI + Kokkos 5 (CUDA + OpenMP backends) on TP12
# (Ubuntu, GeForce RTX 2060 = Turing75/sm_75, CUDA 12.6)
# Kokkos is installed in ~/software/kokkos-install and was built with
# g++-13 (CUDA 12.6 does not support gcc 15), so nvcc_wrapper uses mpicxx
# with g++-13 underneath (OMPI_CXX for OpenMPI, MPICH_CXX for MPICH).

KOKKOS_HOME ?= $(HOME)/software/kokkos-install
CUDA_ARCH ?= sm_75
CUDAHOME = /usr/local/cuda-12.6
export NVCC_WRAPPER_DEFAULT_COMPILER = mpicxx
export OMPI_CXX = g++-13
export MPICH_CXX = g++-13

# OpenMPI
MPIFC = mpif90
MPICC = mpicc
FLIBS = $(shell mpif90 --showme:link) $(shell $(MPIFC) -print-file-name=libgfortran.so)
# MPICH
#FLIBS = -lmpifort $(shell $(MPIFC) -print-file-name=libgfortran.so)

CC = gcc

OPTS90 = -O3 -fallow-argument-mismatch
#OPTS90 = -O3 -fallow-argument-mismatch -fdefault-real-8 -fdefault-double-8
#OPTS90 = -O3 -fallow-argument-mismatch -fcheck=bounds -fdefault-real-8 -fdefault-double-8 -Wall -std=f95

OPTS03 = -O3 -fallow-argument-mismatch
#OPTS03 = -O3 -fallow-argument-mismatch -fdefault-real-8 -fdefault-double-8
#OPTS03 = -O3 -fallow-argument-mismatch -fcheck=bounds -fdefault-real-8 -fdefault-double-8 -Wall -std=f2003

CCOPTS = -O3 -Wall -std=c99
CXXOPTS = -O3
FF03 =

LOPTS =
CULIBS = -L$(CUDAHOME)/lib64 -lcufft

# Kokkos settings: these match how Kokkos was configured.  Check
# $(KOKKOS_HOME)/lib/cmake/Kokkos/KokkosTargets.cmake (INTERFACE_COMPILE_OPTIONS)
# and $(KOKKOS_HOME)/include/KokkosCore_config.h if Kokkos is rebuilt.
# -fopenmp is needed because Kokkos was built with the OpenMP backend too.

CXX = $(KOKKOS_HOME)/bin/nvcc_wrapper
KKFLAGS = -std=c++20 -extended-lambda -Wext-lambda-captures-this \
-arch=$(CUDA_ARCH) -fopenmp -DKOKKOS_DEPENDENCE -I$(KOKKOS_HOME)/include
KKLDFLAGS = -arch=$(CUDA_ARCH) -fopenmp
KKLIBS = -L$(KOKKOS_HOME)/lib -lkokkoscore -L$(CUDAHOME)/lib64 -lcudart -lcuda -ldl

#

# Linkage rules

all : fkkpbpic2 ckkpbpic2 f03kkpbpic2

KKOBJS = kklib2.o kkpbpush2.o kkpfft2.o

fkkpbpic2 : fkkpbpic2.o $(KKOBJS) fpbpush2.o fpplib2.o fgpplib2.o dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o fkkpbpic2 fkkpbpic2.o \
	$(KKOBJS) fpbpush2.o fpplib2.o fgpplib2.o \
	gpulib2_h.o gpupbpush2_h.o gpupfft2_h.o pbpush2_h.o dtimer.o \
	$(KKLIBS) $(CULIBS) $(FLIBS)

ckkpbpic2 : ckkpbpic2.o $(KKOBJS) cpbpush2.o cpplib2.o cgpplib2.o dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o ckkpbpic2 ckkpbpic2.o \
	$(KKOBJS) cpbpush2.o cpplib2.o cgpplib2.o dtimer.o \
	$(KKLIBS) $(CULIBS) -lm

f03kkpbpic2 : f03kkpbpic2.o $(KKOBJS) fpbpush2.o fpplib2.o f03gpplib2.o \
             dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o f03kkpbpic2 f03kkpbpic2.o \
	$(KKOBJS) fpbpush2.o fpplib2.o f03gpplib2.o \
	gpulib2_c.o gpupbpush2_c.o gpupfft2_c.o pbpush2_h.o dtimer_c.o dtimer.o \
	$(KKLIBS) $(CULIBS) $(FLIBS)

# Compilation rules

dtimer.o : dtimer.c
	$(CC) $(CCOPTS) -c dtimer.c

dtimer_c.o : dtimer_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) dtimer_c.f03

kklib2.o : kklib2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kklib2.cpp

kkpbpush2.o : kkpbpush2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kkpbpush2.cpp

kkpfft2.o : kkpfft2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kkpfft2.cpp

fgpplib2.o : gpplib2.f90 gpulib2_h.o gpupbpush2_h.o gpupfft2_h.o fpplib2.o
	$(MPIFC) $(OPTS90) -o fgpplib2.o -c gpplib2.f90

cgpplib2.o : gpplib2.c
	$(MPICC) $(CCOPTS) -o cgpplib2.o -c gpplib2.c

f03gpplib2.o : gpplib2.f03 gpulib2_c.o gpupbpush2_c.o gpupfft2_c.o fpplib2.o \
               dtimer_c.o
	$(MPIFC) $(OPTS03) -o f03gpplib2.o -c $(FF03) gpplib2.f03

fpplib2.o : pplib2.f90
	$(MPIFC) $(OPTS90) -o fpplib2.o -c pplib2.f90

cpplib2.o : pplib2.c
	$(MPICC) $(CCOPTS) -o cpplib2.o -c pplib2.c

gpulib2_h.o : gpulib2_h.f90
	$(MPIFC) $(OPTS90) -c gpulib2_h.f90

gpupbpush2_h.o : gpupbpush2_h.f90
	$(MPIFC) $(OPTS90) -c gpupbpush2_h.f90

gpupfft2_h.o : gpupfft2_h.f90
	$(MPIFC) $(OPTS90) -c gpupfft2_h.f90

gpulib2_c.o : gpulib2_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) gpulib2_c.f03

gpupbpush2_c.o : gpupbpush2_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) gpupbpush2_c.f03

gpupfft2_c.o : gpupfft2_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) gpupfft2_c.f03

fpbpush2.o : pbpush2.f
	$(MPIFC) $(OPTS90) -o fpbpush2.o -c pbpush2.f

pbpush2_h.o : pbpush2_h.f90
	$(MPIFC) $(OPTS90) -o pbpush2_h.o -c pbpush2_h.f90

cpbpush2.o : pbpush2.c
	$(MPICC) $(CCOPTS) -o cpbpush2.o -c pbpush2.c

fkkpbpic2.o : kkpbpic2.f90 fgpplib2.o gpulib2_h.o gpupbpush2_h.o gpupfft2_h.o \
             pbpush2_h.o fpplib2.o
	$(MPIFC) $(OPTS90) -o fkkpbpic2.o -c kkpbpic2.f90

ckkpbpic2.o : kkpbpic2.c
	$(MPICC) $(CCOPTS) -o ckkpbpic2.o -c kkpbpic2.c

f03kkpbpic2.o : kkpbpic2.f03 f03gpplib2.o gpulib2_c.o gpupbpush2_c.o \
               gpupfft2_c.o pbpush2_h.o fpplib2.o
	$(MPIFC) $(OPTS03) -o f03kkpbpic2.o -c $(FF03) kkpbpic2.f03

clean :
	rm -f *.o *.mod

clobber: clean
	rm -f fkkpbpic2 ckkpbpic2 f03kkpbpic2
