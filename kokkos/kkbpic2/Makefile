#Makefile for 2-1/2D Electromagnetic Kokkos PIC codes

# Uses an installed Kokkos (CMake install) with the CUDA backend, which
# is needed for cuFFT.  The C++ files are compiled with Kokkos'
# nvcc_wrapper, and all programs are linked with it.  Set KOKKOS_HOME,
# CUDA_ARCH and CUDAHOME below, or on the make command line, e.g.:
#   make KOKKOS_HOME=$HOME/kokkos-install CUDA_ARCH=sm_80
# CUDA_ARCH must match the Kokkos_ARCH_... Kokkos was built with.

# Makefile gfortran compiler with Linux

#KOKKOS_HOME = $(HOME)/kokkos-install
#CUDA_ARCH = sm_80
#CUDA_ARCH = sm_70
#CUDA_ARCH = sm_90
#CUDAHOME = /usr/local/cuda
#export NVCC_WRAPPER_DEFAULT_COMPILER = g++

#FC90 = gfortran
#FC03 = gfortran
#CC = gcc

#OPTS90 = -O3
#OPTS90 = -O3 -fdefault-real-8 -fdefault-double-8
#OPTS90 = -O3 -fcheck=bounds -fdefault-real-8 -fdefault-double-8 -Wall -std=f95

#OPTS03 = -O3
#OPTS03 = -O3 -fdefault-real-8 -fdefault-double-8
#OPTS03 = -O3 -fcheck=bounds -fdefault-real-8 -fdefault-double-8 -Wall -std=f2003

#CCOPTS = -O3 -Wall -std=c99
#CXXOPTS = -O3
#FF03 =

#LOPTS =
#CULIBS = -L$(CUDAHOME)/lib64 -lcufft
#FLIBS = $(shell $(FC90) -print-file-name=libgfortran.so)

#TP12
# Makefile gfortran/gcc + Kokkos 5 (CUDA + OpenMP backends) on TP12
# (Ubuntu, GeForce RTX 2060 = Turing75/sm_75, CUDA 12.6)
# Kokkos is installed in ~/software/kokkos-install and was built with
# g++-13 (CUDA 12.6 does not support gcc 15), so nvcc_wrapper uses g++-13.

KOKKOS_HOME ?= $(HOME)/software/kokkos-install
CUDA_ARCH ?= sm_75
CUDAHOME = /usr/local/cuda-12.6
export NVCC_WRAPPER_DEFAULT_COMPILER = g++-13

FC90 = gfortran
FC03 = gfortran
CC = gcc

OPTS90 = -O3
#OPTS90 = -O3 -fdefault-real-8 -fdefault-double-8
#OPTS90 = -O3 -fcheck=bounds -fdefault-real-8 -fdefault-double-8 -Wall -std=f95

OPTS03 = -O3
#OPTS03 = -O3 -fdefault-real-8 -fdefault-double-8
#OPTS03 = -O3 -fcheck=bounds -fdefault-real-8 -fdefault-double-8 -Wall -std=f2003

CCOPTS = -O3 -Wall -std=c99
CXXOPTS = -O3
FF03 =

LOPTS =
CULIBS = -L$(CUDAHOME)/lib64 -lcufft
FLIBS = $(shell $(FC90) -print-file-name=libgfortran.so)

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

all : fkkbpic2 ckkbpic2 f03kkbpic2

KKOBJS = kklib2.o kkbpush2.o kkfft2.o

fkkbpic2 : fkkbpic2.o $(KKOBJS) fbpush2.o dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o fkkbpic2 fkkbpic2.o \
	$(KKOBJS) fbpush2.o gpulib2_h.o gpubpush2_h.o gpufft2_h.o bpush2_h.o \
	dtimer.o $(KKLIBS) $(CULIBS) $(FLIBS)

ckkbpic2 : ckkbpic2.o $(KKOBJS) cbpush2.o dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o ckkbpic2 ckkbpic2.o \
	$(KKOBJS) cbpush2.o dtimer.o $(KKLIBS) $(CULIBS) -lm

f03kkbpic2 : f03kkbpic2.o $(KKOBJS) fbpush2.o dtimer.o
	$(CXX) $(KKLDFLAGS) $(LOPTS) -o f03kkbpic2 f03kkbpic2.o \
	$(KKOBJS) fbpush2.o gpulib2_c.o gpubpush2_c.o gpufft2_c.o bpush2_h.o \
	dtimer.o $(KKLIBS) $(CULIBS) $(FLIBS)

# Compilation rules

dtimer.o : dtimer.c
	$(CC) $(CCOPTS) -c dtimer.c

kklib2.o : kklib2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kklib2.cpp

kkbpush2.o : kkbpush2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kkbpush2.cpp

kkfft2.o : kkfft2.cpp kkdefs.h
	$(CXX) $(CXXOPTS) $(KKFLAGS) \
	-I$(CUDAHOME)/include -c kkfft2.cpp

gpulib2_h.o : gpulib2_h.f90
	$(FC90) $(OPTS90) -c gpulib2_h.f90

gpubpush2_h.o : gpubpush2_h.f90
	$(FC90) $(OPTS90) -c gpubpush2_h.f90

gpufft2_h.o : gpufft2_h.f90
	$(FC90) $(OPTS90) -c gpufft2_h.f90

gpulib2_c.o : gpulib2_c.f03
	$(FC03) $(OPTS03) -c $(FF03) gpulib2_c.f03

gpubpush2_c.o : gpubpush2_c.f03
	$(FC03) $(OPTS03) -c $(FF03) gpubpush2_c.f03

gpufft2_c.o : gpufft2_c.f03
	$(FC03) $(OPTS03) -c $(FF03) gpufft2_c.f03

fbpush2.o : bpush2.f
	$(FC90) $(OPTS90) -o fbpush2.o -c bpush2.f

bpush2_h.o : bpush2_h.f90
	$(FC90) $(OPTS90) -o bpush2_h.o -c bpush2_h.f90

cbpush2.o : bpush2.c
	$(CC) $(CCOPTS) -o cbpush2.o -c bpush2.c

fkkbpic2.o : kkbpic2.f90 gpulib2_h.o gpubpush2_h.o gpufft2_h.o bpush2_h.o
	$(FC90) $(OPTS90) -o fkkbpic2.o -c kkbpic2.f90

ckkbpic2.o : kkbpic2.c
	$(CC) $(CCOPTS) -o ckkbpic2.o -c kkbpic2.c

f03kkbpic2.o : kkbpic2.f03 gpulib2_c.o gpubpush2_c.o gpufft2_c.o bpush2_h.o
	$(FC03) $(OPTS03) -o f03kkbpic2.o -c $(FF03) kkbpic2.f03

clean :
	rm -f *.o *.mod

clobber: clean
	rm -f fkkbpic2 ckkbpic2 f03kkbpic2
