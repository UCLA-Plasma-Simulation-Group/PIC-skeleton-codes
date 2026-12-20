/* Kokkos FFT Library */
/* Kokkos port of gpufft2.cu */
/* written by Viktor K. Decyk, UCLA */

#include <stdlib.h>
#include <stdio.h>
#include "kkdefs.h"
#include <cufft.h>

extern int nblock_size;
extern int maxgsx;

static cufftResult cfrc;
static cufftHandle planrx, planxr, planrxn, planxrn;
static cufftHandle plany, planyn;

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuctpose4(const kk_team &team,
                                       char *kk_shm, float2 f[],
                                       float2 g[], int nx, int ny,
                                       int nxv, int nyv, int mx,
                                       int ngx) {
/* complex transpose using blocking algorithm with gaps */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx = number of tiles in x = (nx-1)/mx+1                         */
/* local data */
   int j, k, js, ks, joff, koff, mxv, ii;
/* The size of the shared memory array is as follows: */
/* float2 shm2[(mx + 1)*mx];                          */
   float2 *shm2 = (float2 *) kk_shm;
   mxv = mx + 1;
   joff = mx*(team.league_rank() % ngx);
   koff = mx*(team.league_rank()/ngx);
/* copy into block */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = js + joff;
      k = ks + koff;
      if ((j < nx) && (k < ny)) {
         shm2[js+mxv*ks] = f[j+nxv*k];
      }
      ii += team.team_size();
   }
   team.team_barrier();
/* copy out from block */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = ks + joff;
      k = js + koff;
      if ((j < nx) && (k < ny)) {
         g[k+nyv*j] = shm2[ks+mxv*js];
      }
      ii += team.team_size();
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuctpose4n(const kk_team &team,
                                        char *kk_shm, float2 fn[],
                                        float2 gn[], int nx, int ny,
                                        int ndim, int nxv, int nyv,
                                        int mx, int ngx) {
/* complex vector transpose using blocking algorithm with gaps */
/* ndim = vector dimension                                     */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx = number of tiles in x = (nx-1)/mx+1                         */
/* local data */
   int i, j, k, js, ks, joff, koff, mxv, nmxv, nnxv, nnyv, jj, kk, ii;
/* The size of the shared memory array is as follows: */
/* float2 shmn2[ndim*(mx + 1)*mx];                    */
   float2 *shmn2 = (float2 *) kk_shm;
   mxv = mx + 1;
   joff = mx*(team.league_rank() % ngx);
   koff = mx*(team.league_rank()/ngx);
   nmxv = ndim*mxv;
   nnxv = ndim*nxv;
   nnyv = ndim*nyv;
/* copy into block */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = js + joff;
      k = ks + koff;
      if ((j < nx) && (k < ny)) {
         jj = j + nnxv*k;
         kk = js + nmxv*ks;
         for (i = 0; i < ndim; i++) {
            shmn2[kk+mxv*i] = fn[jj+nxv*i];
         }
      }
      ii += team.team_size();
   }
   team.team_barrier();
/* copy out from block */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = ks + joff;
      k = js + koff;
      if ((j < nx) && (k < ny)) {
         kk = k + nnyv*j;
         jj = ks + nmxv*js;
         for (i = 0; i < ndim; i++) {
            gn[kk+nyv*i] = shmn2[jj+mxv*i];
         }
      }
      ii += team.team_size();
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpusctpose4(const kk_team &team,
                                        char *kk_shm, float2 f[],
                                        float2 g[], float ani, int nx,
                                        int ny, int nxv, int nyv,
                                        int mx, int ngx) {
/* scaled complex transpose using blocking algorithm with gaps */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx = number of tiles in x = (nx-1)/mx+1                         */
/* local data */
   int j, k, js, ks, joff, koff, mxv, ii;
   float2 a;
/* The size of the shared memory array is as follows: */
/* float2 shm2[(mx + 1)*mx];                          */
   float2 *shm2 = (float2 *) kk_shm;
   mxv = mx + 1;
   joff = mx*(team.league_rank() % ngx);
   koff = mx*(team.league_rank()/ngx);
/* copy into block */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = js + joff;
      k = ks + koff;
      if ((j < nx) && (k < ny)) {
         shm2[js+mxv*ks] = f[j+nxv*k];
      }
      ii += team.team_size();
   }
   team.team_barrier();
/* copy out from block with scaling */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = ks + joff;
      k = js + koff;
      if ((j < nx) && (k < ny)) {
         a = shm2[ks+mxv*js];
         a.x = ani*a.x;
         a.y = ani*a.y;
         g[k+nyv*j] = a;
      }
      ii += team.team_size();
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpusctpose4n(const kk_team &team,
                                         char *kk_shm, float2 fn[],
                                         float2 gn[], float ani,
                                         int nx, int ny, int ndim,
                                         int nxv, int nyv, int mx,
                                         int ngx) {
/* scaled complex vector transpose using blocking algorithm with gaps */
/* ndim = vector dimension                                     */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx = number of tiles in x = (nx-1)/mx+1                         */
/* local data */
   int i, j, k, js, ks, joff, koff, mxv, nmxv, nnxv, nnyv, jj, kk, ii;
   float2 a;
/* The size of the shared memory array is as follows: */
/* float2 shmn2[ndim*(mx + 1)*mx];                    */
   float2 *shmn2 = (float2 *) kk_shm;
   mxv = mx + 1;
   joff = mx*(team.league_rank() % ngx);
   koff = mx*(team.league_rank()/ngx);
   nmxv = ndim*mxv;
   nnxv = ndim*nxv;
   nnyv = ndim*nyv;
/* copy into block */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = js + joff;
      k = ks + koff;
      if ((j < nx) && (k < ny)) {
         jj = j + nnxv*k;
         kk = js + nmxv*ks;
         for (i = 0; i < ndim; i++) {
            shmn2[kk+mxv*i] = fn[jj+nxv*i];
         }
      }
      ii += team.team_size();
   }
   team.team_barrier();
/* copy out from block with scaling */
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = ks + joff;
      k = js + koff;
      if ((j < nx) && (k < ny)) {
         kk = k + nnyv*j;
         jj = ks + nmxv*js;
         for (i = 0; i < ndim; i++) {
            a = shmn2[jj+mxv*i];
            a.x = ani*a.x;
            a.y = ani*a.y;
            gn[kk+nyv*i] = a;
         }
      }
      ii += team.team_size();
   }
   return;
}

/*--------------------------------------------------------------------*/
static void kk_cufft_stream(cufftHandle plan) {
/* run cuFFT plan on the stream used by the Kokkos kernels */
#if defined(KOKKOS_ENABLE_CUDA)
   cfrc = cufftSetStream(plan,kk_exec().cuda_stream());
   if (cfrc) {
      printf("cufftSetStream error=%d\n",cfrc);
      exit(1);
   }
#endif
   return;
}

/*--------------------------------------------------------------------*/	
extern "C" void gpufft2rrcuinit(int nx, int ny, int ndim) {
   cfrc = cufftPlan1d(&planrx,nx,CUFFT_R2C,ny);
   if (cfrc) {
      printf("cufftPlan1d planrx error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planrx);
   cfrc = cufftPlan1d(&planxr,nx,CUFFT_C2R,ny);
   if (cfrc) {
      printf("cufftPlan1d planxr error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planxr);
   cfrc = cufftPlan1d(&planrxn,nx,CUFFT_R2C,ndim*ny);
   if (cfrc) {
      printf("cufftPlan1d planrxn error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planrxn);
   cfrc = cufftPlan1d(&planxrn,nx,CUFFT_C2R,ndim*ny);
   if (cfrc) {
      printf("cufftPlan1d planxrn error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planxrn);
   return;
}

/*--------------------------------------------------------------------*/	
extern "C" void gpufft2cuinit(int nx, int ny, int ndim) {
   int nxh1;
   nxh1 = nx/2 + 1;
   cfrc = cufftPlan1d(&plany,ny,CUFFT_C2C,nxh1);
   if (cfrc) {
      printf("cufftPlan1d plany error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(plany);
   cfrc = cufftPlan1d(&planyn,ny,CUFFT_C2C,ndim*nxh1);
   if (cfrc) {
      printf("cufftPlan1d planyn error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planyn);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2rrcudel() {
   cfrc = cufftDestroy(planrx);
   if (cfrc) {
      printf("cufftDestroy planrx error=%d\n",cfrc);
      exit(1);
   }
   cfrc = cufftDestroy(planxr);
   if (cfrc) {
      printf("cufftDestroy planxr error=%d\n",cfrc);
      exit(1);
   }
   cfrc = cufftDestroy(planrxn);
   if (cfrc) {
      printf("cufftDestroy planrxn error=%d\n",cfrc);
      exit(1);
   }
   cfrc = cufftDestroy(planxrn);
   if (cfrc) {
      printf("cufftDestroy planxrn error=%d\n",cfrc);
      exit(1);
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2cudel() {
   cfrc = cufftDestroy(plany);
   if (cfrc) {
      printf("cufftDestroy plany error=%d\n",cfrc);
      exit(1);
   }
   cfrc = cufftDestroy(planyn);
   if (cfrc) {
      printf("cufftDestroy planyn error=%d\n",cfrc);
      exit(1);
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2rrcu(float2 f[], float2 g[], int isign,
                            int indx, int indy, int nxh1d, int nyd) {
/* wrapper function for real to complex fft, without packed data */
/* uses 1D real to complex and complex to complex NVIDIA FFTs    */
/* nxh1d must be = nx/2+1                                        */
/* local data */
   int nx, nxh1, ny, ns, ngx;
   int mx = 16;
   float ani;
   dim3 dimBlock(nblock_size);
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   nx = 1L<<indx;
   nxh1 = nx/2 + 1;
   ny = 1L<<indy;
   dim3 dimGridtx((nxh1-1)/mx+1,(ny-1)/mx+1);
   dim3 dimGridty((ny-1)/mx+1,(nxh1-1)/mx+1);
   ns = (mx+1)*mx*sizeof(float2);
/* inverse fourier transform */
   if (isign < 0) {
/* perform x fft */
      cfrc = cufftExecR2C(planrx,(cufftReal *)f,(cufftComplex *)f);
/*    Kokkos::fence(); */
      if (cfrc) {
         printf("cufftExecR2C(-1) planrx error=%d\n",cfrc);
         exit(1);
      }
/* transpose f to g and normalize */
      ani = 1.0f/(((float) nx)*((float) ny));
      ngx = dimGridtx.x;
      kk_launch("gpusctpose4",dimGridtx,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpusctpose4(team,kk_shm,f,g,ani,nxh1,ny,nxh1d,nyd,mx,ngx);
      });
/*    Kokkos::fence(); */
/* perform y fft */
      cfrc = cufftExecC2C(plany,(cufftComplex *)g,(cufftComplex *)g,
                          CUFFT_FORWARD);
      Kokkos::fence();
      if (cfrc) {
         printf("cufftExecC2C(-1) plany error=%d\n",cfrc);
         exit(1);
      }
   }
/* forward fourier transform */
   else if (isign > 0) {
/* perform y fft */
      cfrc = cufftExecC2C(plany,(cufftComplex *)g,(cufftComplex *)g,
                          CUFFT_INVERSE);
/*    Kokkos::fence(); */
      if (cfrc) {
         printf("cufftExecC2C(1) plany error=%d\n",cfrc);
         exit(1);
      }
/* transpose g to f */
      ngx = dimGridty.x;
      kk_launch("gpuctpose4",dimGridty,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuctpose4(team,kk_shm,g,f,ny,nxh1,nyd,nxh1d,mx,ngx);
      });
/*    Kokkos::fence(); */
/* perform x fft */
      cfrc = cufftExecC2R(planxr,(cufftComplex *)f,(cufftReal *)f);
      Kokkos::fence();
      if (cfrc) {
         printf("cufftExecC2R(1) planxr error=%d\n",cfrc);
         exit(1);
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2rrcun(float2 fn[], float2 gn[], int isign,
                             int indx, int indy, int ndim, int nxh1d,
                             int nyd) {
/* wrapper function for real to complex fft, without packed data */
/* for vector data                                               */
/* uses 1D real to complex and complex to complex NVIDIA FFTs    */
/* ndim = vector dimension                                       */
/* nxh1d must be = nx/2+1                                        */
/* local data */
   int nx, nxh1, ny, ns, ngx;
   int mx = 16;
   float ani;
   dim3 dimBlock(nblock_size);
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   nx = 1L<<indx;
   nxh1 = nx/2 + 1;
   ny = 1L<<indy;
   dim3 dimGridtx((nxh1-1)/mx+1,(ny-1)/mx+1);
   dim3 dimGridty((ny-1)/mx+1,(nxh1-1)/mx+1);
   ns = ndim*(mx+1)*mx*sizeof(float2);
/* inverse fourier transform */
   if (isign < 0) {
/* perform x fft */
      cfrc = cufftExecR2C(planrxn,(cufftReal *)fn,(cufftComplex *)fn);
/*    Kokkos::fence(); */
      if (cfrc) {
         printf("cufftExecR2C(-1) planrxn error=%d\n",cfrc);
         exit(1);
      }
/* transpose f to g and normalize */
      ani = 1.0f/(((float) nx)*((float) ny));
      ngx = dimGridtx.x;
      kk_launch("gpusctpose4n",dimGridtx,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpusctpose4n(team,kk_shm,fn,gn,ani,nxh1,ny,ndim,nxh1d,nyd,mx,ngx);
      });
/*    Kokkos::fence(); */
/* perform y fft */
      cfrc = cufftExecC2C(planyn,(cufftComplex *)gn,(cufftComplex *)gn,
                          CUFFT_FORWARD);
      Kokkos::fence();
      if (cfrc) {
         printf("cufftExecC2C(-1) planyn error=%d\n",cfrc);
         exit(1);
      }
   }
/* forward fourier transform */
   else if (isign > 0) {
/* perform y fft */
      cfrc = cufftExecC2C(planyn,(cufftComplex *)gn,(cufftComplex *)gn,
                          CUFFT_INVERSE);
/*    Kokkos::fence(); */
      if (cfrc) {
         printf("cufftExecC2C(1) planyn error=%d\n",cfrc);
         exit(1);
      }
/* transpose g to f */
      ngx = dimGridty.x;
      kk_launch("gpuctpose4n",dimGridty,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuctpose4n(team,kk_shm,gn,fn,ny,nxh1,ndim,nyd,nxh1d,mx,ngx);
      });
/*    Kokkos::fence(); */
/* perform x fft */
      cfrc = cufftExecC2R(planxrn,(cufftComplex *)fn,(cufftReal *)fn);
      Kokkos::fence();
      if (cfrc) {
         printf("cufftExecC2R(1) planxrn error=%d\n",cfrc);
         exit(1);
      }
   }
   return;
}

/* Interfaces to Fortran */

/*--------------------------------------------------------------------*/	
extern "C" void gpufft2rrcuinit_(int *nx, int *ny, int *ndim) {
   gpufft2rrcuinit(*nx,*ny,*ndim);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2cuinit_(int *nx, int *ny, int *ndim) {
   gpufft2cuinit(*nx,*ny,*ndim);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2rrcudel_() {
   gpufft2rrcudel();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2cudel_() {
   gpufft2cudel();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2rrcu_(unsigned long *gp_f, unsigned long *gp_g,
                             int *isign, int *indx, int *indy,
                             int *nxh1d, int *nyd) {
   float2 *f, *g;
   f = (float2 *)*gp_f;
   g = (float2 *)*gp_g;
   gpufft2rrcu(f,g,*isign,*indx,*indy,*nxh1d,*nyd);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpufft2rrcun_(unsigned long *gp_fn,
                              unsigned long *gp_gn, int *isign,
                              int *indx, int *indy, int *ndim,
                              int *nxh1d, int *nyd) {
   float2 *fn, *gn;
   fn = (float2 *)*gp_fn;
   gn = (float2 *)*gp_gn;
   gpufft2rrcun(fn,gn,*isign,*indx,*indy,*ndim,*nxh1d,*nyd);
   return;
}

