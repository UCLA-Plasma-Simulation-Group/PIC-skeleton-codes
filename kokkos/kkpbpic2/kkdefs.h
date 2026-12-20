/* Kokkos definitions for the Kokkos skeleton PIC codes */
/* Kokkos port of the CUDA skeleton codes written by Viktor K. Decyk */
/*                                                                    */
/* The CUDA kernels are ported to Kokkos hierarchical parallelism,   */
/* keeping the CUDA algorithms unchanged:                            */
/*    CUDA thread block        -> Kokkos team (TeamPolicy)           */
/*    CUDA thread              -> team member                        */
/*    threadIdx.x              -> team.team_rank()                   */
/*    blockDim.x               -> team.team_size()                   */
/*    blockIdx.x+gridDim.x*blockIdx.y -> team.league_rank()          */
/*    dynamic __shared__ array -> team scratch memory (level 0)      */
/*    __syncthreads()          -> team.team_barrier()                */
/*    atomicAdd()              -> Kokkos::atomic_fetch_add()         */
/*    kernel<<<grid,block,ns>>>(...) -> kk_launch(...)               */
/*    cudaMalloc/cudaMemcpy    -> Kokkos::kokkos_malloc/deep_copy    */
/* Device memory is still handled through raw pointers, so the C and */
/* Fortran interfaces of the CUDA library are unchanged.             */

#ifndef KKDEFS_H
#define KKDEFS_H

#include <stdio.h>
#include <stdlib.h>
#include <Kokkos_Core.hpp>

typedef Kokkos::DefaultExecutionSpace kk_exec;
typedef kk_exec::memory_space kk_mem;
typedef Kokkos::TeamPolicy<kk_exec> kk_policy;
typedef kk_policy::member_type kk_team;

#if !defined(KOKKOS_ENABLE_CUDA) && !defined(KOKKOS_ENABLE_HIP)
/* CUDA and HIP already define float2 and dim3 */
struct float2 {
   float x, y;
};
struct dim3 {
   unsigned int x, y, z;
   dim3(unsigned int vx = 1, unsigned int vy = 1, unsigned int vz = 1)
      : x(vx), y(vy), z(vz) {}
};
#endif

/* functor which runs a CUDA-style kernel body once per team,  */
/* with kk_shm pointing to ns bytes of team scratch memory     */
template <class Body>
struct kk_kernel {
   Body body;
   size_t ns;
   KOKKOS_INLINE_FUNCTION void operator()(const kk_team &team) const {
      char *kk_shm = (char *) team.team_scratch(0).get_shmem(ns);
      body(team,kk_shm);
   }
};

/*--------------------------------------------------------------------*/
template <class Body>
void kk_launch(const char *name, dim3 grid, dim3 block, size_t ns,
               const Body &body) {
/* launch grid.x*grid.y*grid.z teams of block.x*block.y*block.z team */
/* members, each team with ns bytes of team scratch memory.          */
/* equivalent to the CUDA launch kernel<<<grid,block,ns>>>(...)      */
/* local data */
   int nteams, nths, nmax;
   kk_kernel<Body> kernel = {body,ns};
   nteams = grid.x*grid.y*grid.z;
   nths = block.x*block.y*block.z;
/* check team size before creating the policy */
   kk_policy qpolicy(nteams,1);
   qpolicy.set_scratch_size(0,Kokkos::PerTeam(ns));
   nmax = qpolicy.team_size_max(kernel,Kokkos::ParallelForTag());
   if (nths > nmax) {
      printf("%s error: team size %d requested, maximum is %d\n",
             name,nths,nmax);
      exit(1);
   }
   kk_policy policy(nteams,nths);
   policy.set_scratch_size(0,Kokkos::PerTeam(ns));
   Kokkos::parallel_for(name,policy,kernel);
   return;
}

/* returns the smaller of nths and the largest team size allowed */
int kk_team_max(int nths);

#endif
