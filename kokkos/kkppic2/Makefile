#Makefile for 2D Electrostatic Kokkos-MPI PIC codes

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

KOKKOS_HOME = $(HOME)/software/kokkos-install
CUDA_ARCH = sm_75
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

all : fkkppic2 ckkppic2 f03kkppic2

KKOBJS = kklib2.o kkppush2.o kkpfft2.o

fkkppic2 : fkkppic2.o $(KKOBJS) fppush2.o fpplib2.o fgpplib2.o dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o fkkppic2 fkkppic2.o \
	$(KKOBJS) fppush2.o fpplib2.o fgpplib2.o \
	gpulib2_h.o gpuppush2_h.o gpupfft2_h.o ppush2_h.o dtimer.o \
	$(KKLIBS) $(CULIBS) $(FLIBS)

ckkppic2 : ckkppic2.o $(KKOBJS) cppush2.o cpplib2.o cgpplib2.o dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o ckkppic2 ckkppic2.o \
	$(KKOBJS) cppush2.o cpplib2.o cgpplib2.o dtimer.o \
	$(KKLIBS) $(CULIBS) -lm

f03kkppic2 : f03kkppic2.o $(KKOBJS) fppush2.o fpplib2.o f03gpplib2.o \
             dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o f03kkppic2 f03kkppic2.o \
	$(KKOBJS) fppush2.o fpplib2.o f03gpplib2.o \
	gpulib2_c.o gpuppush2_c.o gpupfft2_c.o ppush2_h.o dtimer_c.o dtimer.o \
	$(KKLIBS) $(CULIBS) $(FLIBS)

# Compilation rules

dtimer.o : dtimer.c
	$(CC) $(CCOPTS) -c dtimer.c

dtimer_c.o : dtimer_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) dtimer_c.f03

kklib2.o : kklib2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kklib2.cpp

kkppush2.o : kkppush2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kkppush2.cpp

kkpfft2.o : kkpfft2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kkpfft2.cpp

fgpplib2.o : gpplib2.f90 gpulib2_h.o gpuppush2_h.o gpupfft2_h.o fpplib2.o
	$(MPIFC) $(OPTS90) -o fgpplib2.o -c gpplib2.f90

cgpplib2.o : gpplib2.c
	$(MPICC) $(CCOPTS) -o cgpplib2.o -c gpplib2.c

f03gpplib2.o : gpplib2.f03 gpulib2_c.o gpuppush2_c.o gpupfft2_c.o fpplib2.o \
               dtimer_c.o
	$(MPIFC) $(OPTS03) -o f03gpplib2.o -c $(FF03) gpplib2.f03

fpplib2.o : pplib2.f90
	$(MPIFC) $(OPTS90) -o fpplib2.o -c pplib2.f90

cpplib2.o : pplib2.c
	$(MPICC) $(CCOPTS) -o cpplib2.o -c pplib2.c

gpulib2_h.o : gpulib2_h.f90
	$(MPIFC) $(OPTS90) -c gpulib2_h.f90

gpuppush2_h.o : gpuppush2_h.f90
	$(MPIFC) $(OPTS90) -c gpuppush2_h.f90

gpupfft2_h.o : gpupfft2_h.f90
	$(MPIFC) $(OPTS90) -c gpupfft2_h.f90

gpulib2_c.o : gpulib2_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) gpulib2_c.f03

gpuppush2_c.o : gpuppush2_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) gpuppush2_c.f03

gpupfft2_c.o : gpupfft2_c.f03
	$(MPIFC) $(OPTS03) -c $(FF03) gpupfft2_c.f03

fppush2.o : ppush2.f
	$(MPIFC) $(OPTS90) -o fppush2.o -c ppush2.f

ppush2_h.o : ppush2_h.f90
	$(MPIFC) $(OPTS90) -o ppush2_h.o -c ppush2_h.f90

cppush2.o : ppush2.c
	$(MPICC) $(CCOPTS) -o cppush2.o -c ppush2.c

fkkppic2.o : kkppic2.f90 fgpplib2.o gpulib2_h.o gpuppush2_h.o gpupfft2_h.o \
             ppush2_h.o fpplib2.o
	$(MPIFC) $(OPTS90) -o fkkppic2.o -c kkppic2.f90

ckkppic2.o : kkppic2.c
	$(MPICC) $(CCOPTS) -o ckkppic2.o -c kkppic2.c

f03kkppic2.o : kkppic2.f03 f03gpplib2.o gpulib2_c.o gpuppush2_c.o \
               gpupfft2_c.o ppush2_h.o fpplib2.o
	$(MPIFC) $(OPTS03) -o f03kkppic2.o -c $(FF03) kkppic2.f03

clean :
	rm -f *.o *.mod

clobber: clean
	rm -f fkkppic2 ckkppic2 f03kkppic2
