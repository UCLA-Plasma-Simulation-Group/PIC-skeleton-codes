/*--------------------------------------------------------------------*/
/* Kokkos utility Library */
/* Kokkos port of gpulib2.cu, CUDA utility Library */
/* written by Viktor K. Decyk, UCLA */

#include <stdlib.h>
#include <stdio.h>
#include <new>
#include "kkdefs.h"

typedef Kokkos::View<float*,kk_mem,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged> > kk_dfview;
typedef Kokkos::View<float*,Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged> > kk_hfview;
typedef Kokkos::View<int*,kk_mem,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged> > kk_diview;
typedef Kokkos::View<int*,Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged> > kk_hiview;

int nblock_size = 64;
int ngrid_size = 1;
int maxgsx = 65535;
int mmcc = 0;
static int devid;

/* functor with an empty body, used to start up the device */
/* and to find the largest allowed team size               */
struct kk_empty {
   KOKKOS_INLINE_FUNCTION void operator()(const kk_team &) const {}
};

/*--------------------------------------------------------------------*/
static void *kk_allocate(size_t nbytes, const char *type, int nsize,
                         int *irc) {
/* allocate global memory in the default Kokkos memory space */
   void *gptr = NULL;
   try {
      gptr = Kokkos::kokkos_malloc<kk_mem>("gpu_allocate",nbytes);
   }
   catch (std::exception &e) {
      printf("kokkos_malloc %s Error=%s,l=%d\n",type,e.what(),nsize);
      gptr = NULL;
      *irc = 1;
   }
   return gptr;
}

/*--------------------------------------------------------------------*/
int kk_team_max(int nths) {
/* returns the smaller of nths and the largest team size allowed */
   kk_policy policy(1,1);
   int nmax = policy.team_size_max(kk_empty(),Kokkos::ParallelForTag());
   return nths < nmax ? nths : nmax;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_setgbsize(int nblock) {
/* set blocksize = number of threads in a team */
   nblock_size = nblock;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" int getmmcc() {
/* get major and minor computer capability */
/* returns -1 if the Kokkos device is not a CUDA device */
   return mmcc;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_fallocate(float **g_f, int nsize, int *irc) {
/* allocate global float memory on GPU, return pointer to C */
   *g_f = (float *)kk_allocate(sizeof(float)*nsize,"float",nsize,irc);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_iallocate(int **g_i, int nsize, int *irc) {
/* allocate global integer memory on GPU, return pointer to C */
   *g_i = (int *)kk_allocate(sizeof(int)*nsize,"int",nsize,irc);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_callocate(float2 **g_c, int nsize, int *irc) {
/* allocate global float2 memory on GPU, return pointer to C */
   *g_c = (float2 *)kk_allocate(sizeof(float2)*nsize,"float2",nsize,
                                irc);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_deallocate(void *g_d, int *irc) {
/* deallocate global memory on GPU */
   if (g_d==NULL)
      return;
   try {
      Kokkos::kokkos_free<kk_mem>(g_d);
   }
   catch (std::exception &e) {
      printf("kokkos_free Error=%s\n",e.what());
      *irc = 1;
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_fcopyin(float *f, float *g_f, int nsize) {
/* copy float array from host memory to global GPU memory */
   Kokkos::deep_copy(kk_dfview(g_f,nsize),kk_hfview(f,nsize));
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_fcopyout(float *f, float *g_f, int nsize) {
/* copy float array from global GPU memory to host memory */
   Kokkos::deep_copy(kk_hfview(f,nsize),kk_dfview(g_f,nsize));
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_icopyin(int *f, int *g_f, int nsize) {
/* copy int array from host memory to global GPU memory */
   Kokkos::deep_copy(kk_diview(g_f,nsize),kk_hiview(f,nsize));
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_icopyout(int *f, int *g_f, int nsize) {
/* copy int array from global GPU memory to host memory */
   Kokkos::deep_copy(kk_hiview(f,nsize),kk_diview(g_f,nsize));
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_ccopyin(float2 *f, float2 *g_f, int nsize) {
/* copy float2 array from host memory to global GPU memory */
   Kokkos::deep_copy(kk_dfview((float *)g_f,2*nsize),
                     kk_hfview((float *)f,2*nsize));
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_ccopyout(float2 *f, float2 *g_f, int nsize) {
/* copy float2 array from global GPU memory to host memory */
   Kokkos::deep_copy(kk_hfview((float *)f,2*nsize),
                     kk_dfview((float *)g_f,2*nsize));
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_zfmem(float *g_f, int nsize) {
/* initialize float array in global GPU memory to zero */
   Kokkos::deep_copy(kk_dfview(g_f,nsize),0.0f);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_zcmem(float2 *g_f, int nsize) {
/* initialize float2 array in global GPU memory to zero */
   Kokkos::deep_copy(kk_dfview((float *)g_f,2*nsize),0.0f);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_set_cache_size(int nscache) {
/* request preferred cache size, used only with CUDA backend */
/* nscache = (0,1,2) = (no,small,big) cache size */
#if defined(KOKKOS_ENABLE_CUDA)
   cudaFuncCache cpref;
   cudaError_t crc;
   if ((nscache < 0) || (nscache > 2))
      return;
   if (nscache==0)
      cpref = cudaFuncCachePreferNone;
   else if (nscache==1)
      cpref = cudaFuncCachePreferShared;
   else
      cpref = cudaFuncCachePreferL1;
   crc = cudaDeviceSetCacheConfig(cpref);
   if (crc) {
      printf("cudaDeviceSetCacheConfig error=%d:%s\n",crc,
             cudaGetErrorString(crc));
   }
#endif
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void emptykernel() {
   int ngx, ngy;
   ngx  = nblock_size < 32768 ? nblock_size : 32768;
   ngy = (ngrid_size - 1)/ngx + 1;
   dim3 dimBlock(nblock_size,1);
   dim3 dimGrid(ngx,ngy);
   kk_launch("emptykernel",dimGrid,dimBlock,0,
             KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {});
   Kokkos::fence();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void init_cu(int dev, int *irc) {
/* initialize Kokkos with device dev or selects best GPU available     */
/* for the CUDA backend, searches throughs devices, selects the device */
/* with the most compute units, and saves the device id devid          */
/* if dev is a valid device, it is used, otherwise the GPU with the    */
/* most multi-processors is selected                                   */
/* also checks that the requested team size nblock_size is allowed     */
/* error code is modified only if there is an error */
   int nmax, nblock;
#if defined(KOKKOS_ENABLE_CUDA)
   int maxcpus = 0, jm = -1;
   int j, ndevs, maxunits;
   unsigned long msize;
   double z;
   struct cudaDeviceProp prop;
   cudaError_t crc;
/* returns number of device */
   crc = cudaGetDeviceCount(&ndevs);
   if (crc) {
      printf("cudaGetDeviceCount Error=%i:%s\n",crc,
             cudaGetErrorString(crc));
      *irc = 1;
      return;
   }
/* get information about devices */
   for (j = 0; j < ndevs; j++) {
      crc = cudaGetDeviceProperties(&prop,j);
      if (crc) {
         printf("cudaGetDeviceProperties Error=%i:%s\n",crc,
                cudaGetErrorString(crc));
         prop.name[0] = 0;
      }
      maxunits = prop.multiProcessorCount;
      if (dev <= 0) {
         printf("j=%i:CUDA_DEVICE_NAME=%s,CUDA_MULTIPROCESSOR_COUNT=%i\n",
                j,prop.name,maxunits);
         msize = prop.totalGlobalMem;
         z = ((double) msize)/1073741824.0;
         mmcc = 10*prop.major + prop.minor;
         printf("    CUDA_GLOBAL_MEM_SIZE=%lu(%f GB),Capability=%d\n",
                msize,(float) z,mmcc);
         if (maxunits > maxcpus) {
            maxcpus = maxunits;
            jm = j;
         }
      }
   }
   devid = jm;
   if (dev >= 0)
      devid = dev % ndevs;
   printf("using device j=%i\n",devid);
/* get properties for this device */
   crc = cudaGetDeviceProperties(&prop,devid);
   mmcc = 10*prop.major + prop.minor;
#else
/* not a CUDA device */
   devid = dev > 0 ? dev : 0;
   mmcc = -1;
#endif
/* initialize Kokkos on device devid */
   if (!Kokkos::is_initialized()) {
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP) || \
    defined(KOKKOS_ENABLE_SYCL)
      Kokkos::initialize(Kokkos::InitializationSettings()
                         .set_device_id(devid));
#else
      Kokkos::initialize();
#endif
   }
   printf("Kokkos execution space = %s, concurrency = %d\n",
          kk_exec::name(),kk_exec().concurrency());
/* Kokkos teams have no limit on number of teams in league */
   maxgsx = 2147483647;
/* check team size, must be a power of 2 */
   nmax = kk_team_max(nblock_size);
   if (nmax < nblock_size) {
      nblock = 1;
      while ((2*nblock) <= nmax)
         nblock += nblock;
      printf("team size reduced from %d to %d\n",nblock_size,nblock);
      nblock_size = nblock;
   }
   if (nblock_size < 8) {
      printf("team size=%d too small, at least 8 required\n",
             nblock_size);
      *irc = 1;
      return;
   }
/* run empty kernel */
   emptykernel();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void end_cu() {
/* terminate Kokkos */
   if (Kokkos::is_initialized())
      Kokkos::finalize();
   return;
}

/* Interfaces to Fortran */

/*--------------------------------------------------------------------*/
extern "C" void gpu_setgbsize_(int *nblock) {
   gpu_setgbsize(*nblock);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" int getmmcc_() {
/* get major and minor computer capability */
   return getmmcc();
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_fallocate_(unsigned long *gp_f, int *nsize,
                               int *irc) {
/* allocate global float memory on GPU, return pointer to Fortran */
   float *fptr;
   gpu_fallocate(&fptr,*nsize,irc);
   *gp_f = (long )fptr;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_iallocate_(unsigned long *gp_i, int *nsize,
                               int *irc) {
/* allocate global integer memory on GPU, return pointer to Fortran */
   int *iptr;
   gpu_iallocate(&iptr,*nsize,irc);
   *gp_i = (long )iptr;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_callocate_(unsigned long *gp_f, int *nsize,
                               int *irc) {
/* allocate global float2 memory on GPU, return pointer */
/* to Fortran */
   float2 *fptr;
   gpu_callocate(&fptr,*nsize,irc);
   *gp_f = (long )fptr;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_deallocate_(unsigned long *gp_d, int *irc) {
/* deallocate global memory on GPU, return pointer to Fortran */
   void *d;
   d = (void *)*gp_d;
   gpu_deallocate(d,irc);
   *gp_d = 0;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_fcopyin_(float *f, unsigned long *gp_f,
                             int *nsize) {
/* copy float array from main memory to global GPU memory */
   float *g_f;
   g_f = (float *)*gp_f;
   gpu_fcopyin(f,g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_fcopyout_(float *f, unsigned long *gp_f,
                              int *nsize) {
/* copy float array from global GPU memory to main memory */
   float *g_f;
   g_f = (float *)*gp_f;
   gpu_fcopyout(f,g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_icopyin_(int *f, unsigned long *gp_f, int *nsize) {
/* copy int array from main memory to global GPU memory */
   int *g_f;
   g_f = (int *)*gp_f;
   gpu_icopyin(f,g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_icopyout_(int *f, unsigned long *gp_f, int *nsize) {
/* copy int array from global GPU memory to main memory */
   int *g_f;
   g_f = (int *)*gp_f;
   gpu_icopyout(f,g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_ccopyin_(float2 *f, unsigned long *gp_f,
                             int *nsize) {
/* copy float2 array from main memory to global GPU memory */
   float2 *g_f;
   g_f = (float2 *)*gp_f;
   gpu_ccopyin(f,g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_ccopyout_(float2 *f, unsigned long *gp_f,
                              int *nsize) {
/* copy float2 array from global GPU memory to main memory */
   float2 *g_f;
   g_f = (float2 *)*gp_f;
   gpu_ccopyout(f,g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_zfmem_(unsigned long *gp_f, int *nsize) {
   float *g_f;
   g_f = (float *)*gp_f;
   gpu_zfmem(g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_zcmem_(unsigned long *gp_f, int *nsize) {
   float2 *g_f;
   g_f = (float2 *)*gp_f;
   gpu_zcmem(g_f,*nsize);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_set_cache_size_(int *nscache) {
   gpu_set_cache_size(*nscache);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void emptykernel_() {
   emptykernel();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void init_cu_(int *dev, int *irc) {
   init_cu(*dev,irc);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void end_cu_() {
   end_cu();
   return;
}

