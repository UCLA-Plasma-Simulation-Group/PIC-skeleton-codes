/* CUDA Parallel FFT Library */
/* Kokkos port of gpupfft2.cu */
/* written by Viktor K. Decyk, UCLA */

#include <stdlib.h>
#include <stdio.h>
#include "kkdefs.h"
#include <cufft.h>

extern int nblock_size;
extern int maxgsx;

static cufftResult cfrc = CUFFT_SUCCESS;
static cufftHandle planrx = 0, planxr = 0, planrxn = 0, planxrn = 0;
static cufftHandle plany = 0, planyn = 0;


                             

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppmtposes(const kk_team &team,
                                         char *kk_shm, float2 f[],
                                         float2 sm[], int nx, int kxp,
                                         int kyps, int kstrt, int nvp,
                                         int kxyp, int nxv, int kypd,
                                         int ngx) {
/* extract data to send */
/* ngx = first dimension of grid of teams */
/* local data */
   int ks, j, k, n, nn, id, joff, ld;
   ks = kstrt - 1;
/* for (n = 0; n < nvp; n++) { */
   n = team.league_rank()/ngx;
   if (n < nvp) {
      id = n - ks;
      if (id < 0)
         id += nvp;
/* find which node sends to itself */
      nn = 2*ks;
      if (nn >= nvp)
         nn -= nvp;
/* adjust counter */
      if (n > nn)
         n -= 1;
/* do not send local data */
      if (id != ks) {
         joff = kxp*id;
         ld = nx - joff;
         ld = 0 > ld ? 0 : ld;
         ld = kxp < ld ? kxp : ld;
/*       for (k = 0; k < kyps; k++) { */
         k = team.league_rank() % ngx;
         if (k < kyps) {
/*          for (j = 0; j < ld; j++) { */
            j = team.team_rank();
            while (j < ld) {
               sm[j+ld*k+kxyp*n] = f[j+joff+nxv*k];
               j += team.team_size();
            }
         }
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppmtposesn(const kk_team &team,
                                          char *kk_shm, float2 fn[],
                                          float2 sm[], int nx, int kxp,
                                          int kyps, int kstrt, int nvp,
                                          int ndim, int kxyp, int nxv,
                                          int kypd, int ngx) {
/* extract vector data to send */
/* ngx = first dimension of grid of teams */
/* local data */
   int ks, i, j, k, n, nn, id, joff, ld, nnxv, nkxyp;
   ks = kstrt - 1;
   nnxv = ndim*nxv;
   nkxyp = ndim*kxyp;
/* for (n = 0; n < nvp; n++) { */
   n = team.league_rank()/ngx;
   if (n < nvp) {
      id = n - ks;
      if (id < 0)
         id += nvp;
/* find which node sends to itself */
      nn = 2*ks;
      if (nn >= nvp)
         nn -= nvp;
/* adjust counter */
      if (n > nn)
         n -= 1;
/* do not send local data */
      if (id != ks) {
         joff = kxp*id;
         ld = nx - joff;
         ld = 0 > ld ? 0 : ld;
         ld = kxp < ld ? kxp : ld;
/*       for (k = 0; k < kyps; k++) { */
         k = team.league_rank() % ngx;
         if (k < kyps) {
/*          for (j = 0; j < ld; j++) { */
            j = team.team_rank();
            while (j < ld) {
               for (i = 0; i < ndim; i++) {
                  sm[j+ld*(i+ndim*k)+nkxyp*n] = fn[j+joff+nxv*i+nnxv*k];
               }
               j += team.team_size();
            }
         }
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppmtposer(const kk_team &team,
                                         char *kk_shm, float2 g[],
                                         float2 tm[], int ny, int kyp,
                                         int kxps, int kstrt, int nvp,
                                         int kxyp, int nyv, int kxpd,
                                         int mx, int ngx, int ngy) {
/* transpose data received */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx/ngy = number of tiles in first/second grid dimension        */
/* local data */
   int kt, mxv, j, k, n, nn, id, koff, ld, js, ks, jj, kk, ii;
/* The size of the shared memory array is as follows: */
/* float2 s2[(mx + 1)*mx];                            */
   float2 *s2 = (float2 *) kk_shm;
   kt = kstrt - 1;
   mxv = mx + 1;
/* for (n = 0; n < nvp; n++) { */
   n = team.league_rank()/(ngx*ngy);
   if (n < nvp) {
      id = n - kt;
      if (id < 0)
         id += nvp;
/* find which node sends to itself */
      nn = 2*kt;
      if (nn >= nvp)
         nn -= nvp;
/* adjust counter */
      if (n > nn)
         n -= 1;
/* do not transpose local data */
      if (id != kt) {
         koff = kyp*id;
         ld = ny - koff;
         ld = 0 > ld ? 0 : ld;
         ld = kyp < ld ? kyp : ld;
         jj = mx*(team.league_rank() % ngx);
         kk = mx*((team.league_rank()/ngx) % ngy);
         ii = team.team_rank();
         while (ii < mx*mx) {
            ks = ii/mx;
            js = ii - mx*ks;
            j = js + jj;
            k = ks + kk;
            if ((j < kxps) && (k < ld)) {
               s2[js+mxv*ks] = tm[j+kxps*k+kxyp*n];
            }
            ii += team.team_size();
         }
/* synchronize threads */
         team.team_barrier();
         ii = team.team_rank();
         while (ii < mx*mx) {
            ks = ii/mx;
            js = ii - mx*ks;
            j = ks + jj;
            k = js + kk;
            if ((j < kxps) && (k < ld)) {
               g[k+koff+nyv*j] = s2[ks+mxv*js];
            }
            ii += team.team_size();
         }
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppmtposern(const kk_team &team,
                                          char *kk_shm, float2 gn[],
                                          float2 tm[], int ny, int kyp,
                                          int kxps, int kstrt, int nvp,
                                          int ndim, int kxyp, int nyv,
                                          int kxpd, int mx, int ngx,
                                          int ngy) {
/* transpose vector data received */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx/ngy = number of tiles in first/second grid dimension        */
/* local data */
   int kt, mxv, i, j, k, n, nn, id, koff, ld, js, ks, jj, kk, ii;
   int nnyv, nkxyp;
/* The size of the shared memory array is as follows: */
/* float2 s2n[ndim*(mx + 1)*mx];                      */
   float2 *s2n = (float2 *) kk_shm;
   kt = kstrt - 1;
   mxv = mx + 1;
   nnyv = ndim*nyv;
   nkxyp = ndim*kxyp;
/* for (n = 0; n < nvp; n++) { */
   n = team.league_rank()/(ngx*ngy);
   if (n < nvp) {
      id = n - kt;
      if (id < 0)
         id += nvp;
/* find which node sends to itself */
      nn = 2*kt;
      if (nn >= nvp)
         nn -= nvp;
/* adjust counter */
      if (n > nn)
         n -= 1;
/* do not transpose local data */
      if (id != kt) {
         koff = kyp*id;
         ld = ny - koff;
         ld = 0 > ld ? 0 : ld;
         ld = kyp < ld ? kyp : ld;
         jj = mx*(team.league_rank() % ngx);
         kk = mx*((team.league_rank()/ngx) % ngy);
         ii = team.team_rank();
         while (ii < mx*mx) {
            ks = ii/mx;
            js = ii - mx*ks;
            j = js + jj;
            k = ks + kk;
            if ((j < kxps) && (k < ld)) {
               for (i = 0; i < ndim; i++) {
                  s2n[js+mxv*(i+ndim*ks)] = tm[j+kxps*(i+ndim*k)+nkxyp*n];
               }
            }
            ii += team.team_size();
         }
/* synchronize threads */
         team.team_barrier();
         ii = team.team_rank();
         while (ii < mx*mx) {
            ks = ii/mx;
            js = ii - mx*ks;
            j = ks + jj;
            k = js + kk;
            if ((j < kxps) && (k < ld)) {
               for (i = 0; i < ndim; i++) {
                  gn[k+koff+nyv*i+nnyv*j] = s2n[ks+mxv*(i+ndim*js)];
               }
            }
            ii += team.team_size();
         }
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppsmtposes(const kk_team &team,
                                          char *kk_shm, float2 f[],
                                          float2 sm[], float ani,
                                          int nx, int kxp, int kyps,
                                          int kstrt, int nvp, int kxyp,
                                          int nxv, int kypd, int ngx) {
/* extract data to send and normalize */
/* ngx = first dimension of grid of teams */
/* local data */
   int ks, j, k, n, nn, id, joff, ld;
   float2 a;
   ks = kstrt - 1;
/* for (n = 0; n < nvp; n++) { */
   n = team.league_rank()/ngx;
   if (n < nvp) {
      id = n - ks;
      if (id < 0)
         id += nvp;
/* find which node sends to itself */
      nn = 2*ks;
      if (nn >= nvp)
         nn -= nvp;
/* adjust counter */
      if (n > nn)
         n -= 1;
/* do not send local data */
      if (id != ks) {
         joff = kxp*id;
         ld = nx - joff;
         ld = 0 > ld ? 0 : ld;
         ld = kxp < ld ? kxp : ld;
/*       for (k = 0; k < kyps; k++) { */
         k = team.league_rank() % ngx;
         if (k < kyps) {
/*          for (j = 0; j < ld; j++) { */
            j = team.team_rank();
            while (j < ld) {
               a = f[j+joff+nxv*k];
               a.x = ani*a.x;
               a.y = ani*a.y;
               sm[j+ld*k+kxyp*n] = a;
               j += team.team_size();
            }
         }
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppsmtposesn(const kk_team &team,
                                           char *kk_shm, float2 fn[],
                                           float2 sm[], float ani,
                                           int nx, int kxp, int kyps,
                                           int kstrt, int nvp,
                                           int ndim, int kxyp, int nxv,
                                           int kypd, int ngx) {
/* extract vector data to send and normalize */
/* ngx = first dimension of grid of teams */
/* local data */
   int ks, i, j, k, n, nn, id, joff, ld, nnxv, nkxyp;
   float2 a;
   ks = kstrt - 1;
   nnxv = ndim*nxv;
   nkxyp = ndim*kxyp;
/* for (n = 0; n < nvp; n++) { */
   n = team.league_rank()/ngx;
   if (n < nvp) {
      id = n - ks;
      if (id < 0)
         id += nvp;
/* find which node sends to itself */
      nn = 2*ks;
      if (nn >= nvp)
         nn -= nvp;
/* adjust counter */
      if (n > nn)
         n -= 1;
/* do not send local data */
      if (id != ks) {
         joff = kxp*id;
         ld = nx - joff;
         ld = 0 > ld ? 0 : ld;
         ld = kxp < ld ? kxp : ld;
/*       for (k = 0; k < kyps; k++) { */
         k = team.league_rank() % ngx;
         if (k < kyps) {
/*          for (j = 0; j < ld; j++) { */
            j = team.team_rank();
            while (j < ld) {
               for (i = 0; i < ndim; i++) {
                  a = fn[j+joff+nxv*i+nnxv*k];
                  a.x = ani*a.x;
                  a.y = ani*a.y;
                  sm[j+ld*(i+ndim*k)+nkxyp*n] = a;
               }
               j += team.team_size();
            }
         }
      }
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppsltpose(const kk_team &team,
                                         char *kk_shm, float2 f[],
                                         float2 g[], float ani, int nx,
                                         int ny, int kxp, int kyp,
                                         int kstrt, int nxv, int nyv,
                                         int mx, int ngx) {
/* transpose local data with scaling */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx/ngy = number of tiles in first/second grid dimension        */
/* local data */
   int mxv, j, k, ks, kxps, kyps, joff, koff, js, jj, kk, ii;
   float2 a;
/* The size of the shared memory array is as follows: */
/* float2 s2[(mx + 1)*mx];                            */
   float2 *s2 = (float2 *) kk_shm;
   mxv = mx + 1;
   ks = kstrt - 1;
   joff = kxp*ks;
   koff = kyp*ks;
   kxps = nx - joff;
   kxps = 0 > kxps ? 0 : kxps;
   kxps = kxp < kxps ? kxp : kxps;
   kyps = ny - koff;
   kyps = 0 > kyps ? 0 : kyps;
   kyps = kyp < kyps ? kyp : kyps;
   jj = mx*(team.league_rank() % ngx);
   kk = mx*(team.league_rank()/ngx);
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = js + jj;
      k = ks + kk;
      if ((j < kxps) && (k < kyps)) {
         s2[js+mxv*ks] = f[j+joff+nxv*k];
      }
      ii += team.team_size();
   }
/* synchronize threads */
   team.team_barrier();
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = ks + jj;
      k = js + kk;
      if ((j < kxps) && (k < kyps)) {
         a = s2[ks+mxv*js];
         a.x = ani*a.x;
         a.y = ani*a.y;
         g[k+koff+nyv*j] = a;
      }
      ii += team.team_size();
   }
   return;
}

/*--------------------------------------------------------------------*/
KOKKOS_INLINE_FUNCTION void gpuppsltposen(const kk_team &team,
                                          char *kk_shm, float2 fn[],
                                          float2 gn[], float ani,
                                          int nx, int ny, int kxp,
                                          int kyp, int kstrt, int ndim,
                                          int nxv, int nyv, int mx,
                                          int ngx) {
/* transpose local vector data with scaling */
/* each team transposes one mx*mx tile, the team members loop over */
/* the elements of the tile, so any team size can be used.         */
/* (the CUDA version used an mx*mx thread block)                   */
/* ngx/ngy = number of tiles in first/second grid dimension        */
/* local data */
   int mxv, i, j, k, ks, kxps, kyps, joff, koff, js, jj, kk, ii;
   int nnxv, nnyv;
   float2 a;
/* The size of the shared memory array is as follows: */
/* float2 s2n[ndim*(mx + 1)*mx];                      */
   float2 *s2n = (float2 *) kk_shm;
   mxv = mx + 1;
   ks = kstrt - 1;
   nnxv = ndim*nxv;
   nnyv = ndim*nyv;
   joff = kxp*ks;
   koff = kyp*ks;
   kxps = nx - joff;
   kxps = 0 > kxps ? 0 : kxps;
   kxps = kxp < kxps ? kxp : kxps;
   kyps = ny - koff;
   kyps = 0 > kyps ? 0 : kyps;
   kyps = kyp < kyps ? kyp : kyps;
   jj = mx*(team.league_rank() % ngx);
   kk = mx*(team.league_rank()/ngx);
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = js + jj;
      k = ks + kk;
      if ((j < kxps) && (k < kyps)) {
         for (i = 0; i < ndim; i++) {
            s2n[js+mxv*(i+ndim*ks)] = fn[j+joff+nxv*i+nnxv*k];
         }
      }
      ii += team.team_size();
   }
/* synchronize threads */
   team.team_barrier();
   ii = team.team_rank();
   while (ii < mx*mx) {
      ks = ii/mx;
      js = ii - mx*ks;
      j = ks + jj;
      k = js + kk;
      if ((j < kxps) && (k < kyps)) {
         for (i = 0; i < ndim; i++) {
            a = s2n[ks+mxv*(i+ndim*js)];
            a.x = ani*a.x;
            a.y = ani*a.y;
            gn[k+koff+nyv*i+nnyv*j] = a;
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
extern "C" void gpupfft2rrcuinit(int nx, int kypp, int ndim) {
   if (kypp <= 0)
      return;
   cfrc = cufftPlan1d(&planrx,nx,CUFFT_R2C,kypp);
   if (cfrc) {
      printf("cufftPlan1d planrx error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planrx);
   cfrc = cufftPlan1d(&planxr,nx,CUFFT_C2R,kypp);
   if (cfrc) {
      printf("cufftPlan1d planxr error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planxr);
   cfrc = cufftPlan1d(&planrxn,nx,CUFFT_R2C,ndim*kypp);
   if (cfrc) {
      printf("cufftPlan1d planrxn error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planrxn);
   cfrc = cufftPlan1d(&planxrn,nx,CUFFT_C2R,ndim*kypp);
   if (cfrc) {
      printf("cufftPlan1d planxrn error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planxrn);
   return;
}

/*--------------------------------------------------------------------*/	
extern "C" void gpupfft2cuinit(int kxpp, int ny, int ndim) {
   if (kxpp <= 0)
      return;
   cfrc = cufftPlan1d(&plany,ny,CUFFT_C2C,kxpp);
   if (cfrc) {
      printf("cufftPlan1d plany error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(plany);
   cfrc = cufftPlan1d(&planyn,ny,CUFFT_C2C,ndim*kxpp);
   if (cfrc) {
      printf("cufftPlan1d planyn error=%d\n",cfrc);
      exit(1);
   }
   kk_cufft_stream(planyn);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcudel() {
   if (planrx != 0)
      cfrc = cufftDestroy(planrx);
   if (cfrc) {
      printf("cufftPlan1d planrx error=%d\n",cfrc);
      exit(1);
   }
   if (planxr != 0)
      cfrc = cufftDestroy(planxr);
   if (cfrc) {
      printf("cufftPlan1d planxr error=%d\n",cfrc);
      exit(1);
   }
   if (planrxn != 0)
      cfrc = cufftDestroy(planrxn);
   if (cfrc) {
      printf("cufftPlan1d planrxn error=%d\n",cfrc);
      exit(1);
   }
   if (planxr != 0)
      cfrc = cufftDestroy(planxrn);
   if (cfrc) {
      printf("cufftPlan1d planxrn error=%d\n",cfrc);
      exit(1);
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2cudel() {
   if (plany != 0)
      cfrc = cufftDestroy(plany);
   if (cfrc) {
      printf("cufftPlan1d plany error=%d\n",cfrc);
      exit(1);
   }
   if (planyn != 0)
      cfrc = cufftDestroy(planyn);
   if (cfrc) {
      printf("cufftPlan1d planyn error=%d\n",cfrc);
      exit(1);
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcux(float2 *f, float2 *bsm, int isign, 
                              int indx, int indy, int kstrt, int nvp,
                              int kxp1, int kyp, int nxh1d, int kypd) {
/* wrapper function for real to complex fft in x,                */
/* without packed data                                           */
/* uses 1D real to complex and complex to complex NVIDIA FFTs    */
/* nxh1d must be = nx/2+1                                        */
/* local data */
   int nx, nxh1, ny, ks, kypp, kxyp, ns;
   int mx = 16;
   float ani;
   dim3 dimBlock(nblock_size);
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   nx = 1L<<indx;
   nxh1 = nx/2 + 1;
   ny = 1L<<indy;
   ks = kstrt - 1;
   kypp = ny - kyp*ks;
   kypp = 0 > kypp ? 0 : kypp;
   kypp = kyp < kypp ? kyp : kypp;
   if (kypp <= 0)
      return;
   kxyp = kxp1*kyp;
   dim3 dimGrids(kypp,nvp);
   dim3 dimGridty((kyp-1)/mx+1,(kxp1-1)/mx+1,nvp);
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
/* extract data to send and normalize */
      ani = 1.0f/(((float) nx)*((float) ny));
      kk_launch("gpuppsmtposes",dimGrids,dimBlock,0,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppsmtposes(team,kk_shm,f,bsm,ani,nxh1,kxp1,kypp,kstrt,nvp,
            kxyp,nxh1d,kypd,dimGrids.x);
      });
      Kokkos::fence();
   }
/* forward fourier transform */
   else if (isign > 0) {
/* transpose data received */
      kk_launch("gpuppmtposer",dimGridty,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppmtposer(team,kk_shm,f,bsm,nxh1,kxp1,kypp,kstrt,nvp,kxyp,
            nxh1d,kypd,mx,dimGridty.x,dimGridty.y);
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
extern "C" void gpupfft2rrcuy(float2 *g, float2 *brm, int isign,
                              int indx, int indy, int kstrt, int nvp, 
                              int kxp1, int kyp, int nyd) {
/* wrapper function for real to complex fft in y,                */
/* without packed data                                           */
/* uses 1D real to complex and complex to complex NVIDIA FFTs    */
/* local data */
   int nx, nxh1, ny, ks, kxpp, kxyp, ns;
   int mx = 16;
   dim3 dimBlock(nblock_size);
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   nx = 1L<<indx;
   nxh1 = nx/2 + 1;
   ny = 1L<<indy;
   ks = kstrt - 1;
   kxpp = nxh1 - kxp1*ks;
   kxpp = 0 > kxpp ? 0 : kxpp;
   kxpp = kxp1 < kxpp ? kxp1 : kxpp;
   if (kxpp <= 0)
      return;
   kxyp = kxp1*kyp;
   dim3 dimGrids(kxpp,nvp);
   dim3 dimGridtx((kxp1-1)/mx+1,(kyp-1)/mx+1,nvp);
   ns = (mx+1)*mx*sizeof(float2);
/* inverse fourier transform */
   if (isign < 0) {
/* transpose data received */
      kk_launch("gpuppmtposer",dimGridtx,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppmtposer(team,kk_shm,g,brm,ny,kyp,kxpp,kstrt,nvp,kxyp,nyd,
            kxp1,mx,dimGridtx.x,dimGridtx.y);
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
/* extract data to send */
      kk_launch("gpuppmtposes",dimGrids,dimBlock,0,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppmtposes(team,kk_shm,g,brm,ny,kyp,kxpp,kstrt,nvp,kxyp,nyd,
            kxp1,dimGrids.x);
      });
      Kokkos::fence();
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcuxn(float2 *fn, float2 *bsm, int isign, 
                               int indx, int indy, int ndim, int kstrt,
                               int nvp, int kxp1, int kyp, int nxh1d,
                               int kypd) {
/* wrapper function for real to complex fft in x,                */
/* without packed data                                           */
/* uses 1D real to complex and complex to complex NVIDIA FFTs    */
/* ndim = vector dimension                                       */
/* nxh1d must be = nx/2+1                                        */
/* local data */
   int nx, nxh1, ny, ks, kypp, kxyp, ns;
   int mx = 16;
   float ani;
   dim3 dimBlock(nblock_size);
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   nx = 1L<<indx;
   nxh1 = nx/2 + 1;
   ny = 1L<<indy;
   ks = kstrt - 1;
   kypp = ny - kyp*ks;
   kypp = 0 > kypp ? 0 : kypp;
   kypp = kyp < kypp ? kyp : kypp;
   if (kypp <= 0)
      return;
   kxyp = kxp1*kyp;
   dim3 dimGrids(kypp,nvp);
   dim3 dimGridty((kyp-1)/mx+1,(kxp1-1)/mx+1,nvp);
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
/* extract data to send and normalize */
      ani = 1.0f/(((float) nx)*((float) ny));
      kk_launch("gpuppsmtposesn",dimGrids,dimBlock,0,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppsmtposesn(team,kk_shm,fn,bsm,ani,nxh1,kxp1,kypp,kstrt,nvp,
            ndim,kxyp,nxh1d,kypd,dimGrids.x);
      });
      Kokkos::fence();
   }
/* forward fourier transform */
   else if (isign > 0) {
/* transpose data received */
      kk_launch("gpuppmtposern",dimGridty,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppmtposern(team,kk_shm,fn,bsm,nxh1,kxp1,kypp,kstrt,nvp,ndim,
            kxyp,nxh1d,kypd,mx,dimGridty.x,dimGridty.y);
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

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcuyn(float2 *gn, float2 *brm, int isign,
                               int indx, int indy, int ndim, int kstrt,
                               int nvp, int kxp1, int kyp, int nyd) {
/* wrapper function for real to complex fft in y,                */
/* without packed data                                           */
/* uses 1D real to complex and complex to complex NVIDIA FFTs    */
/* ndim = vector dimension                                       */
/* local data */
   int nx, nxh1, ny, ks, kxpp, kxyp, ns;
   int mx = 16;
   dim3 dimBlock(nblock_size);
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   nx = 1L<<indx;
   nxh1 = nx/2 + 1;
   ny = 1L<<indy;
   ks = kstrt - 1;
   kxpp = nxh1 - kxp1*ks;
   kxpp = 0 > kxpp ? 0 : kxpp;
   kxpp = kxp1 < kxpp ? kxp1 : kxpp;
   if (kxpp <= 0)
      return;
   kxyp = kxp1*kyp;
   dim3 dimGrids(kxpp,nvp);
   dim3 dimGridtx((kxp1-1)/mx+1,(kyp-1)/mx+1,nvp);
   ns = ndim*(mx+1)*mx*sizeof(float2);
/* inverse fourier transform */
   if (isign < 0) {
/* transpose data received */
      kk_launch("gpuppmtposern",dimGridtx,dimBlockt,ns,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppmtposern(team,kk_shm,gn,brm,ny,kyp,kxpp,kstrt,nvp,ndim,
            kxyp,nyd,kxp1,mx,dimGridtx.x,dimGridtx.y);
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
/* extract data to send */
      kk_launch("gpuppmtposesn",dimGrids,dimBlock,0,
                KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
         gpuppmtposesn(team,kk_shm,gn,brm,ny,kyp,kxpp,kstrt,nvp,ndim,
            kxyp,nyd,kxp1,dimGrids.x);
      });
      Kokkos::fence();
   }
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpuppsltpose(float2 *f, float2 *g, float ani, int nx,
                              int ny, int kxp, int kyp, int kstrt,
                              int nxv, int nyv) {
/* local complex transpose with scaling */
/* input = f, output = g                */
/* local data */
   int ns;
   int mx = 16;
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   dim3 dimGridtx((kxp-1)/mx+1,(kyp-1)/mx+1);
   ns = (mx+1)*mx*sizeof(float2);
/* local transpose f to g */
   kk_launch("gpuppsltpose",dimGridtx,dimBlockt,ns,
             KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpuppsltpose(team,kk_shm,f,g,ani,nx,ny,kxp,kyp,kstrt,nxv,nyv,mx,
         dimGridtx.x);
   });
   Kokkos::fence();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpuppsltposen(float2 *fn, float2 *gn, float ani,
                               int nx, int ny, int kxp, int kyp,
                               int kstrt, int ndim, int nxv, int nyv) {
/* local complex vector transpose with scaling */
/* input = fn, output = gn                     */
/* local data */
   int ns;
   int mx = 16;
   dim3 dimBlockt(kk_team_max(mx*mx));
/* calculate range of indices */
   dim3 dimGridtx((kxp-1)/mx+1,(kyp-1)/mx+1);
   ns = ndim*(mx+1)*mx*sizeof(float2);
/* local transpose f to g */
   kk_launch("gpuppsltposen",dimGridtx,dimBlockt,ns,
             KOKKOS_LAMBDA(const kk_team &team, char *kk_shm) {
      gpuppsltposen(team,kk_shm,fn,gn,ani,nx,ny,kxp,kyp,kstrt,ndim,nxv,
         nyv,mx,dimGridtx.x);
   });
   Kokkos::fence();
   return;
}

/* Interfaces to Fortran */

/*--------------------------------------------------------------------*/	
extern "C" void gpupfft2rrcuinit_(int *nx, int *kypp, int *ndim) {
   gpupfft2rrcuinit(*nx,*kypp,*ndim);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2cuinit_(int *nx, int *ny, int *ndim) {
   gpupfft2cuinit(*nx,*ny,*ndim);
   return;
}


/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcudel_() {
   gpupfft2rrcudel();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2cudel_() {
   gpupfft2cudel();
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcux_(unsigned long *gp_f, 
                               unsigned long *gp_bsm, int *isign,
                               int *indx, int *indy, int *kstrt,
                               int *nvp, int *kxp1, int *kyp,
                               int *nxh1d, int *kypd) {
   float2 *f, *bsm;
   f = (float2 *)*gp_f;
   bsm = (float2 *)*gp_bsm;
   gpupfft2rrcux(f,bsm,*isign,*indx,*indy,*kstrt,*nvp,*kxp1,*kyp,*nxh1d,
                *kypd);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcuy_(unsigned long *gp_g, 
                               unsigned long *gp_brm, int *isign,
                               int *indx, int *indy, int *kstrt,
                               int *nvp, int *kxp1, int *kyp,
                               int *nyd) {
   float2 *g, *brm;
   g = (float2 *)*gp_g;
   brm = (float2 *)*gp_brm;
   gpupfft2rrcuy(g,brm,*isign,*indx,*indy,*kstrt,*nvp, *kxp1,*kyp,*nyd);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcuxn_(unsigned long *gp_fn, 
                                unsigned long *gp_bsm, int *isign,

                               int *indx, int *indy, int *ndim, int *kstrt,
                               int *nvp, int *kxp1, int *kyp, int *nxh1d,
                               int *kypd) {
   float2 *fn, *bsm;
   fn = (float2 *)*gp_fn;
   bsm = (float2 *)*gp_bsm;
   gpupfft2rrcuxn(fn,bsm,*isign,*indx,*indy,*ndim,*kstrt,*nvp,*kxp1,
                  *kyp,*nxh1d,*kypd);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void gpupfft2rrcuyn_(unsigned long *gp_gn, 
                                unsigned long *gp_brm, int *isign,
                                int *indx, int *indy, int *ndim,
                                int *kstrt, int *nvp, int *kxp1,
                                int *kyp, int *nyd) {
   float2 *gn, *brm;
   gn = (float2 *)*gp_gn;
   brm = (float2 *)*gp_brm;
   gpupfft2rrcuyn(gn,brm,*isign,*indx,*indy,*ndim,*kstrt,*nvp,*kxp1,
                  *kyp,*nyd);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpuppsltpose_(unsigned long *gp_f, unsigned long *gp_g,
                               float *ani, int *nx, int *ny, int *kxp,
                               int *kyp, int *kstrt, int *nxv,
                               int *nyv) {
   float2 *f, *g;
   f = (float2 *)*gp_f;
   g = (float2 *)*gp_g;
   cgpuppsltpose(f,g,*ani,*nx,*ny,*kxp,*kyp,*kstrt,*nxv,*nyv);
   return;
}

/*--------------------------------------------------------------------*/
extern "C" void cgpuppsltposen_(unsigned long *gp_fn,
                                unsigned long *gp_gn, float *ani,
                                int *nx, int *ny, int *kxp, int *kyp,
                                int *kstrt, int *ndim, int *nxv,
                                int *nyv) {
   float2 *fn, *gn;
   fn = (float2 *)*gp_fn;
   gn = (float2 *)*gp_gn;
   cgpuppsltposen(fn,gn,*ani,*nx,*ny,*kxp,*kyp,*kstrt,*ndim,*nxv,*nyv);
   return;
}