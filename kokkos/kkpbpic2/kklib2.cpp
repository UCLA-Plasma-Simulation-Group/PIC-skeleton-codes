/*--------------------------------------------------------------------*/
/* Kokkos utility Library */
/* Kokkos port of gpulib2.cu, CUDA utility Library */
/* written by Viktor K. Decyk, UCLA */

#include <stdlib.h>
#include <stdio.h>
#include <new>
#include <vector>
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

/* memory space for page-locked host memory */
#if defined(KOKKOS_ENABLE_CUDA)
typedef Kokkos::CudaHostPinnedSpace kk_pinned;
#elif defined(KOKKOS_ENABLE_HIP)
typedef Kokkos::HIPHostPinnedSpace kk_pinned;
#else
typedef Kokkos::HostSpace kk_pinned;
#endif

/* Kokkos execution space instances, used in place of CUDA streams */
#define MAXSTREAMS             4
static kk_exec *streams[MAXSTREAMS] = {NULL,NULL,NULL,NULL};

/* Prototypes for Fortran function called by C */
extern "C" void getfcptr_(unsigned long *carrayref, float *carray,
                          int *nx);

extern "C" void getf2cptr_(unsigned long *carrayref, float *carray,
                           int *nx, int *ny);

extern "C" void getc2cptr_(unsigned long *carrayref, float2 *carray,
                           int *nx, int *ny);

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
extern "C" void hpl_fallocate(float **h_f, int nsize, int *irc) {
/* allocate page-locked float memory on host, return pointer to C */
   void *hptr = NULL;
   try {
      hptr = Kokkos::kokkos_malloc<kk_pinned>("hpl_allocate",
                                              sizeof(float)*nsize);
   }
   catch (std::exception &e) {
      printf("kokkos_malloc page-locked float Error=%s,l=%d\n",e.what(),
             nsize);
      hptr = NULL;
      *irc = 1;
   }
   *h_f = (float *)hptr;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void hpl_callocate(float2 **h_c, int nsize, int *irc) {
/* allocate page-locked float2 memory on host, return pointer to C */
   void *hptr = NULL;
   try {
      hptr = Kokkos::kokkos_malloc<kk_pinned>("hpl_allocate",
                                              sizeof(float2)*nsize);
   }
   catch (std::exception &e) {
      printf("kokkos_malloc page-locked float2 Error=%s,l=%d\n",
             e.what(),nsize);
      hptr = NULL;
      *irc = 1;
   }
   *h_c = (float2 *)hptr;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void hpl_deallocate(void *h_d, int *irc) {
/* deallocate page-locked on host */
   if (h_d==NULL)
      return;
   try {
      Kokkos::kokkos_free<kk_pinned>(h_d);
   }
   catch (std::exception &e) {
      printf("kokkos_free page-locked Error=%s\n",e.what());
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
static kk_exec kk_stream(int nstream, const char *name) {
/* returns execution space instance for stream identifier nstream */
/* nstream = 0 refers to the default execution space instance     */
   if ((nstream < 0) || (nstream > MAXSTREAMS)) {
      printf("%s: nstream undefined = %d\n",name,nstream);
      exit(1);
   }
   if (nstream==0)
      return kk_exec();
   if (streams[nstream-1]==NULL) {
      printf("%s: nstream not allocated = %d\n",name,nstream);
      exit(1);
   }
   return *streams[nstream-1];
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_initstream(int nstream) {
/* Create Stream for requested identifier nstream       */
/* a stream is a separate Kokkos execution space instance */
/* nstream should be between 1 and MAXSTREAMS inclusive */
   if ((nstream < 1) || (nstream > MAXSTREAMS)) {
      printf("gpu_initstream: nstream out of bounds = %d\n",nstream);
      exit(1);
   }
   if (streams[nstream-1] != NULL) {
      printf("gpu_initstream: nstream already used = %d\n",nstream);
      exit(1);
   }
   auto instances
      = Kokkos::Experimental::partition_space(kk_exec(),1);
   streams[nstream-1] = new kk_exec(instances[0]);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_delstream(int nstream) {
/* Destroy Stream for requested identifier nstream      */
/* nstream should be between 1 and MAXSTREAMS inclusive */
   if ((nstream < 1) || (nstream > MAXSTREAMS)) {
      printf("gpu_delstream: nstream out of bounds = %d\n",nstream);
      return;
   }
   if (streams[nstream-1] == NULL) {
      printf("gpu_delstream: nstream not allocated = %d\n",nstream);
      return;
   }
   streams[nstream-1]->fence();
   delete streams[nstream-1];
   streams[nstream-1] = NULL;
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_waitstream(int nstream) {
/* Synchronize Stream for requested identifier nstream  */
/* nstream should be between 0 and MAXSTREAMS inclusive */
   kk_stream(nstream,"gpu_waitstream").fence();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_cascopyin(float2 *f, float2 *g_f, int noff, 
                              int nsize, int nstream) {
/* copy float2 array segment from host memory to global GPU memory */
/* asynchronous copy */
   float2 *cptr;
   kk_exec stream = kk_stream(nstream,"gpu_cascopyin");
   cptr = &g_f[noff];
/* as with the CUDA default stream, previous kernels finish first */
   kk_exec().fence();
   Kokkos::deep_copy(stream,kk_dfview((float *)cptr,2*nsize),
                     kk_hfview((float *)f,2*nsize));
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_cascopyout(float2 *f, float2 *g_f, int noff,
                               int nsize, int nstream) {
/* copy float2 array segment from global GPU memory to host memory */
/* asynchronous copy */
   float2 *cptr;
   kk_exec stream = kk_stream(nstream,"gpu_cascopyout");
   cptr = &g_f[noff];
/* as with the CUDA default stream, previous kernels finish first */
   kk_exec().fence();
   Kokkos::deep_copy(stream,kk_hfview((float *)f,2*nsize),
                     kk_dfview((float *)cptr,2*nsize));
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
   int j;
   for (j = 0; j < MAXSTREAMS; j++) {
      if (streams[j] != NULL)
         gpu_delstream(j+1);
   }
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
extern "C" void hpl_f1allocate_(unsigned long *hp_f, int *nx,
                                int *irc) {
/* allocate page-locked 1d real memory on host, assign */
/* data pointer to Fortran pointer object hp_f         */ 
/* This procedure needs an interface in Fortran90      */
/* interface                                 */
/*    subroutine hpl_f1allocate(hp_f,nx,irc) */
/*    implicit none                          */
/*    integer :: nx, irc                     */
/*    real, dimension(:), pointer :: hp_f    */
/*    end subroutine                         */
/* end interface                             */
   int nsize;
   float *fptr;
   nsize = *nx;
/* allocate data on host */
   hpl_fallocate(&fptr,nsize,irc);
/* set reference to C data in real Fortran pointer object */
   getfcptr_(hp_f,fptr,nx);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void hpl_f2allocate_(unsigned long *hp_f, int *nx, int *ny,
                                int *irc) {
/* allocate page-locked 2d real memory on host, assign */
/* data pointer to Fortran pointer object hp_f         */ 
/* This procedure needs an interface in Fortran90      */
/* interface                                    */
/*    subroutine hpl_f2allocate(hp_f,nx,ny,irc) */
/*    implicit none                             */
/*    integer :: nx, ny, irc                    */
/*    real, dimension(:,:), pointer :: hp_f     */
/*    end subroutine                            */
/* end interface                                */
   int nsize;
   float *fptr;
   nsize = (*nx)*(*ny);
/* allocate data on host */
   hpl_fallocate(&fptr,nsize,irc);
/* set reference to C data in real Fortran pointer object */
   getf2cptr_(hp_f,fptr,nx,ny);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void hpl_c2allocate_(unsigned long *hp_f, int *nx, int *ny,
                                int *irc) {
/* allocate page-locked 2d complex memory on host, assign */
/* data pointer to Fortran pointer object hp_f            */ 
/* This procedure needs an interface in Fortran90         */
/* interface                                    */
/*    subroutine hpl_c2allocate(hp_f,nx,ny,irc) */
/*    implicit none                             */
/*    integer :: nx, ny, irc                    */
/*    complex, dimension(:,:), pointer :: hp_f  */
/*    end subroutine                            */
/* end interface                                */
   int nsize;
   float2 *cptr;
   nsize = (*nx)*(*ny);
/* allocate data on host */
   hpl_callocate(&cptr,nsize,irc);
/* set reference to C data in complex Fortran pointer object */
   getc2cptr_(hp_f,cptr,nx,ny);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void hpl_deallocate_(void *h_d, int *irc) {
/* deallocate page-locked memory on host                  */
/* pointer in Fortran should also be nullified            */
   hpl_deallocate(h_d,irc);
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
extern "C" void gpu_initstream_(int *nstream) {
   gpu_initstream(*nstream);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_delstream_(int *nstream) {
   gpu_delstream(*nstream);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_waitstream_(int *nstream) {
   gpu_waitstream(*nstream);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_cascopyin_(float2 *f, unsigned long *gp_f,
                               int *noff, int *nsize, int *nstream) {
/* copy float2 array segment from main memory to global GPU memory */
/* asynchronous copy */
   float2 *g_f;
   g_f = (float2 *)*gp_f;
   gpu_cascopyin(f,g_f,*noff,*nsize,*nstream);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpu_cascopyout_(float2 *f, unsigned long *gp_f,
                                int *noff, int *nsize, int *nstream) {
/* copy float2 array segment from global GPU memory to main memory */
/* asynchronous copy */
   float2 *g_f;
   g_f = (float2 *)*gp_f;
   gpu_cascopyout(f,g_f,*noff,*nsize,*nstream);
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

