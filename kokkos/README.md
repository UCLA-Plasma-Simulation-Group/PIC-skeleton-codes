# PIC Skeleton Codes: Kokkos

Kokkos versions of the CUDA C skeleton codes in `../gpu`. The CUDA
kernels have been ported to Kokkos with the same algorithms: the same
tiles, the same shared-memory (team scratch) layouts and the same
thread loops. The main programs (C, Fortran 90 and Fortran 2003) and
the C and Fortran interfaces are the same as in the CUDA codes, so
these codes can be compared line by line with the originals.

The main programs use NVIDIA cuFFT for the FFTs. The hand-written GPU
FFT kernels have been ported too, and the calls to them are kept,
commented out, next to the cuFFT calls.

| Kokkos code | CUDA code | Description |
|---|---|---|
| `kkpic2` | `gpu/gpupic2` | 2D electrostatic, one GPU |
| `kkbpic2` | `gpu/gpubpic2` | 2-1/2D electromagnetic, one GPU |
| `kkppic2` | `gpu/gpuppic2` | 2D electrostatic, MPI with one GPU per rank |
| `kkpbpic2` | `gpu/gpupbpic2` | 2-1/2D electromagnetic, MPI with one GPU per rank |

Each `.cu` file is replaced by a Kokkos C++ file:

| CUDA file | Kokkos file |
|---|---|
| `gpulib2.cu` | `kklib2.cpp` |
| `gpupush2.cu`, `gpubpush2.cu` | `kkpush2.cpp`, `kkbpush2.cpp` |
| `gpuppush2.cu`, `gpupbpush2.cu` | `kkppush2.cpp`, `kkpbpush2.cpp` |
| `gpufft2.cu`, `gpupfft2.cu` | `kkfft2.cpp`, `kkpfft2.cpp` |
| (new) | `kkdefs.h`: Kokkos types and the `kk_launch` helper |

The main programs are `kkpic2.c`, `kkpic2.f90`, `kkpic2.f03` and so
on. All other files (headers, Fortran interface modules, host
libraries such as `push2.c`, `pplib2.c` and `gpplib2.c`) are copies of
the CUDA versions, unchanged.

## How the CUDA kernels map to Kokkos

| CUDA | Kokkos |
|---|---|
| thread block | team of a `Kokkos::TeamPolicy` |
| thread | team member |
| `threadIdx.x` | `team.team_rank()` |
| `blockDim.x` | `team.team_size()` |
| `blockIdx.x + gridDim.x*blockIdx.y` | `team.league_rank()` |
| dynamic `__shared__` memory | team scratch memory, level 0 |
| `__syncthreads()` | `team.team_barrier()` |
| `atomicAdd` | `Kokkos::atomic_fetch_add` |
| `kernel<<<grid,block,ns>>>(...)` | `kk_launch("kernel",grid,block,ns,...)` |
| `cudaMalloc`, `cudaMemcpy`, `cudaMemset` | `Kokkos::kokkos_malloc`, `Kokkos::deep_copy` |
| `cudaMallocHost` | `kokkos_malloc` in `CudaHostPinnedSpace` |
| CUDA streams | Kokkos execution space instances (`partition_space`) |
| `cudaThreadSynchronize()` | `Kokkos::fence()` |

Each `__global__` kernel became a `KOKKOS_INLINE_FUNCTION` that takes
the team handle and a pointer to its scratch memory. `kk_launch` in
`kkdefs.h` runs it once per team. Device memory is still passed around
as raw pointers, which is what keeps the C and Fortran interfaces
unchanged.

## Requirements

- Kokkos 4.x source tree. The Makefiles use Kokkos' Makefile build
  (`Makefile.kokkos`), which builds the Kokkos library in each code
  directory.
- CUDA toolkit with cuFFT. Because the FFTs use cuFFT, the Kokkos CUDA
  backend is required.
- gfortran (or another Fortran compiler) and a C compiler.
- MPI, with Fortran and C++ wrappers, for `kkppic2` and `kkpbpic2`.

## Building and running

In each code directory, set these in the Makefile (or on the `make`
command line):

- `KOKKOS_PATH`: the Kokkos source directory (default `$(HOME)/kokkos`).
- `KOKKOS_ARCH`: the GPU architecture, such as `Volta70`, `Ampere80`
  or `Hopper90`.
- `CUDAHOME`: the CUDA install, for cuFFT.

Then run `make`, for example:

```
cd kkpic2
make KOKKOS_PATH=$HOME/kokkos KOKKOS_ARCH=Ampere80
./ckkpic2        # C main program
./fkkpic2        # Fortran 90 main program
./f03kkpic2      # Fortran 2003 main program

cd ../kkppic2
make
mpirun -np 4 ./ckkppic2
```

The C++ files are compiled with Kokkos' `nvcc_wrapper`, and all
programs are linked with it. In the MPI codes, `nvcc_wrapper` uses
`mpicxx` as its host compiler. The `FLIBS` line in the MPI Makefiles
gets the MPI Fortran libraries, and has a version for Open MPI and one
for MPICH.

The reference results are in the `output` file of each CUDA code in
`../gpu`.

## Changes compared with the CUDA versions

Most of the port is a direct translation. These are the places where
the Kokkos code differs:

1. **Team size.** The main programs ask for 128 threads per team, as
   the CUDA versions do. `init_cu` reduces this to the largest power of
   2 that the Kokkos backend allows, and stops with an error if fewer
   than 8 are available (several sort kernels need at least 8 threads).
2. **Tiled transposes.** The CUDA transposes used a 16x16 thread block.
   In Kokkos, each team transposes one 16x16 tile and its members loop
   over the elements of the tile, so any team size works. The tile size
   and the number of tiles in each grid dimension are passed as extra
   arguments.
3. **Barrier added in the particle sort.** In `gpuppord2l` and
   `gpupppord2l`, one thread could overwrite the shared value `sj[nths-1]`
   in the next loop iteration while other threads were still reading
   it. The CUDA code relied on threads running in step and did not hit
   this race, but a CPU backend deadlocked on it. A `team_barrier()`
   after the read fixes it.
4. **cuFFT runs on the Kokkos stream.** Each cuFFT plan is set to run on
   the stream of the default Kokkos execution space, so FFTs and
   kernels stay in order.
5. **Streams in the MPI codes.** Each stream is a Kokkos execution
   space instance. Before an asynchronous copy, the default instance is
   fenced. This matches the CUDA default stream, where earlier kernels
   finish before the copy starts.
6. **Compute capability.** `getmmcc()` returns -1 when the Kokkos device
   is not a CUDA device, and the main programs skip the check in that
   case.
7. **Cache preference.** `gpu_set_cache_size` uses
   `cudaDeviceSetCacheConfig`, because `cudaThreadSetCacheConfig` was
   removed in CUDA 12.
8. **Captured variables.** `KOKKOS_LAMBDA` cannot capture static
   variables, so wrappers that had `static int mx = 16` now use plain
   locals. Static device scratch arrays are copied to a local pointer
   before launch, and are freed when Kokkos is finalized.
9. **gfortran 10 and later** need `-fallow-argument-mismatch` to compile
   the MPI Fortran main programs. This is set in those Makefiles.

## Testing

These codes have not yet been run on a GPU. They were checked in two
ways:

- **CUDA build.** All 12 programs (C, Fortran 90 and Fortran 2003 for
  each code) compile and link with the Kokkos CUDA backend (Kokkos
  4.5, CUDA 12.0, `KOKKOS_ARCH=Ampere80`).
- **Results on a CPU backend.** All 12 programs were run with the
  Kokkos OpenMP backend, using a host stand-in for the cuFFT calls,
  on a reduced problem (64x64 grid, 36,864 particles). The MPI codes
  ran on 2 ranks. The initial and final energies agreed with the
  serial skeleton codes in `../serial` to about 6 significant digits.
  The hand-written GPU FFT kernels and the alternative push and sort
  routines (`cgpuppushf2l`, `cgpuppordf2l`) were also checked for
  `kkpic2`.

Before relying on these codes, run the full-size problem on a GPU and
compare with the `output` files in `../gpu`.
