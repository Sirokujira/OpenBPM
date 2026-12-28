/********************************************
 * FDBPMpropagator.cu, in the C programming language, written for MATLAB MEX function generation
 * 
 ** Compiling on Windows
 * Can be compiled with GCC using
 * "mex COPTIMFLAGS='$COPTIMFLAGS -Ofast -fopenmp -std=c11 -Wall' LDOPTIMFLAGS='$LDOPTIMFLAGS -Ofast -fopenmp -std=c11 -Wall' -outdir +BPMmatlab\@model\private .\src\FDBPMpropagator.c ".\src\libut.lib" -R2018a"
 * ... or the Microsoft Visual C++ compiler (MSVC) with
 * "copyfile ./src/FDBPMpropagator.c ./src/FDBPMpropagator.cpp; mex COMPFLAGS='/Zp8 /GR /EHs /nologo /MD /openmp /W4 /WX /wd4204 /wd4100' -outdir +BPMmatlab\@model\private .\src\FDBPMpropagator.cpp ".\src\libut.lib" -R2018a"
 * 
 * The source code in this file is written is such a way that it is
 * compilable by either C or C++ compilers, either with GCC, MSVC or
 * the Nvidia CUDA compiler called NVCC, which is based on MSVC. To
 * compile with CUDA GPU acceleration support, you must have MSVC
 * installed. As of January 2020, mexcuda does not work with MSVC 2019,
 * so I'd recommend MSVC 2017. You also need the Parallel Computing
 * Toolbox, which you will find in the MATLAB addon manager. To compile, run:
 * "copyfile ./src/FDBPMpropagator.c ./src/FDBPMpropagator_CUDA.cu; mexcuda -llibut COMPFLAGS='-use_fast_math -res-usage $COMPFLAGS' -outdir +BPMmatlab\@model\private .\src\FDBPMpropagator_CUDA.cu -R2018a"
 *
 ** Compiling on macOS
 * As of March 2021, the macOS compiler doesn't support libut (for ctrl+c 
 * breaking) or openmp (for multithreading).
 * "mex COPTIMFLAGS='$COPTIMFLAGS -Ofast -std=c11 -Wall' LDOPTIMFLAGS='$LDOPTIMFLAGS -Ofast -std=c11 -Wall' -outdir +BPMmatlab/@model/private ./src/FDBPMpropagator.c -R2018a"
 *
 * To get the MATLAB C compiler to work, try this:
 * 1. Install XCode from the App Store
 * 2. Type "mex -setup" in the MATLAB command window
 *
 ** Compiling on Linux
 * "mex COPTIMFLAGS='$COPTIMFLAGS -Ofast -fopenmp -std=c11 -Wall' LDOPTIMFLAGS='$LDOPTIMFLAGS -Ofast -fopenmp -std=c11 -Wall' -outdir +BPMmatlab/@model/private ./src/FDBPMpropagator.c -R2018a -lut"
 *
 * To get the MATLAB C compiler to work, try this:
 * 1. Use a package manager like apt to install GCC (on Ubuntu, part of the build-essential package)
 * 2. Type "mex -setup" in the MATLAB command window
 ********************************************/
// printf("Reached line %d...\n",__LINE__);mexEvalString("drawnow; pause(.001);");mexEvalString("drawnow; pause(.001);");mexEvalString("drawnow; pause(.001);"); // For inserting into code for debugging purposes

#include <math.h>
#include <stdint.h>
#include <stdbool.h>
#include <float.h>
//#include "mex.h"
#include "obpm.h"
//#define FLT_EPSILON 
//#define PI acosf(-1.0f)
#ifdef _OPENMP
  #include "omp.h"
#endif
#ifndef __clang__
  #ifdef __cplusplus
  extern "C"
  #endif
  //extern bool utIsInterruptPending(); // Allows catching ctrl+c while executing the mex function
#endif

#include "bpm/bpm_prototype.h"

__host__ __device__
float sqrf(float x) {return x*x;}
// |E|^2 (倍精度 : 界が小さくても 0 に丸まらない)
__host__ __device__
double normsqr(floatcomplex e) {return (double)CREALF(e)*CREALF(e) + (double)CIMAGF(e)*CIMAGF(e);}

// PML (複素座標伸長) 使用時の面ごとの ADI 係数 (CPU 版 FDBPMpropagator.c と同一)。
// P->pml* が NULL (PML 無効) なら ax/ay をそのまま返す。
__device__ __forceinline__
static floatcomplex axm_of(struct parameters *P, long ix) {
  return P->pmlxm? P->ax*P->pmlxm[ix]: P->ax;
}
__device__ __forceinline__
static floatcomplex axp_of(struct parameters *P, long ix) {
  return P->pmlxp? P->ax*P->pmlxp[ix]: P->ax;
}
__device__ __forceinline__
static floatcomplex aym_of(struct parameters *P, long iy) {
  return P->pmlym? P->ay*P->pmlym[iy]: P->ay;
}
__device__ __forceinline__
static floatcomplex ayp_of(struct parameters *P, long iy) {
  return P->pmlyp? P->ay*P->pmlyp[iy]: P->ay;
}

// PML 使用時の三重対角解法。E : 行の先頭、s : 隣の要素までの間隔。係数は倍精度 (bpm_pml_pivots)
__device__
static void pml_solve(floatcomplex *E, long s, long n, floatcomplex a, const floatcomplex *gp,
                      const double *w, const double *r) {
  double er = 0, ei = 0;
  for(long i = 0; i < n; i++) {
    const double tr = CREALF(E[i*s]) - (w[2*i]*er - w[2*i+1]*ei);
    const double ti = CIMAGF(E[i*s]) - (w[2*i]*ei + w[2*i+1]*er);
    er = tr;
    ei = ti;
    E[i*s] = (float)er + (float)ei*I;
  }
  for(long i = n-1; i >= 0; i--) {
    double tr = CREALF(E[i*s]), ti = CIMAGF(E[i*s]);
    if(i < n-1) {
      const floatcomplex ap = a*gp[i];
      tr += CREALF(ap)*er - CIMAGF(ap)*ei;
      ti += CREALF(ap)*ei + CIMAGF(ap)*er;
    }
    er = tr*r[2*i] - ti*r[2*i+1];
    ei = tr*r[2*i+1] + ti*r[2*i];
    E[i*s] = (float)er + (float)ei*I;
  }
}

// #if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 600
// __device__ double atomicAdd(double* address, double val) {
//   unsigned long long int* address_as_ull = (unsigned long long int*)address;
//   unsigned long long int old = *address_as_ull, assumed;
// 
//   do {
//     assumed = old;
//     old = atomicCAS(address_as_ull, assumed,__double_as_longlong(val + __longlong_as_double(assumed)));
//   } while (assumed != old);
//   return __longlong_as_double(old);
// }
// #endif

__global__
void substep1a(struct parameters *P_global) {
  // Explicit part of substep 1 out of 2
  // 反対称境界 (AntiSymmetry) の鏡像面は、対称境界と同じくセル 0 の外側の面 (ix = -1/2) に置く
  // (E[-1] = -E[0])。上流はセル 0 自体を節 (E = 0) とするが、本ソルバーの格子はセル中心なので半セルずれる

  __shared__ char Pdummy[sizeof(struct parameters)];
  struct parameters *P = (struct parameters *)Pdummy;
  if(!threadIdx.x && !threadIdx.y) *P = *P_global; // Only let one thread per block do the copying. 
  __syncthreads(); // All threads in the block wait for the copy to have finished

  bool xAntiSymm = P->xSymmetry == 2;
  bool yAntiSymm = P->ySymmetry == 2;

  __shared__ double tiledummy[TILE_DIM][TILE_DIM+1]; // We declare with double because a double is the same size as a float complex. +1 is to avoid memory bank conflicts
  floatcomplex *tile = (floatcomplex *)tiledummy;
  
  long xTiles = (P->Nx + TILE_DIM - 1)/TILE_DIM;
  long yTiles = (P->Ny + TILE_DIM - 1)/TILE_DIM;
  for(long tileNum=blockIdx.x; tileNum<xTiles*yTiles; tileNum += gridDim.x) {
    long tilexoffset = TILE_DIM*(tileNum%xTiles);
    long tileyoffset = TILE_DIM*(tileNum/xTiles);
    long ix = tilexoffset + threadIdx.x;
    long iy = tileyoffset + threadIdx.y;

    if(ix<P->Nx && iy<P->Ny) {
      long i = ix + iy*P->Nx;
      tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] = P->E1[i];
      if(ix != 0                                 ) tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] += (P->E1[i-1]     - P->E1[i])*axm_of(P,ix);
      if(ix == 0 && yAntiSymm                    ) tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] -= P->E1[i]*axm_of(P,ix)*2.0f;
      if(ix != P->Nx-1                           ) tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] += (P->E1[i+1]     - P->E1[i])*axp_of(P,ix);
      if(iy != 0                                 ) tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] += (P->E1[i-P->Nx] - P->E1[i])*aym_of(P,iy)*2;
      if(iy == 0 && xAntiSymm                    ) tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] -= P->E1[i]*aym_of(P,iy)*4.0f;
      if(iy != P->Ny-1                           ) tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] += (P->E1[i+P->Nx] - P->E1[i])*ayp_of(P,iy)*2;
    }
    __syncthreads();
    // Save transposed xy -> yx
    ix = tilexoffset + threadIdx.y;
    iy = tileyoffset + threadIdx.x;
    if(ix<P->Nx && iy<P->Ny) P->Eyx[iy + ix*P->Ny] = tile[threadIdx.y + threadIdx.x*(TILE_DIM+1)];
    __syncthreads();
  }
}

__global__
void substep1b(struct parameters *P_global) {
  // Implicit part of substep 1 out of 2
  long threadNum = threadIdx.x + threadIdx.y*blockDim.x + blockIdx.x*blockDim.x*blockDim.y;
  __shared__ char Pdummy[sizeof(struct parameters)];
  struct parameters *P = (struct parameters *)Pdummy;
  if(!threadIdx.x && !threadIdx.y) *P = *P_global; // Only let one thread per block do the copying. 
  __syncthreads(); // All threads in the block wait for the copy to have finished
  bool yAntiSymm = P->ySymmetry == 2;
  for(long iy=threadNum;iy<P->Ny;iy+=gridDim.x*blockDim.x*blockDim.y){
    if(P->pmlxm) {
      pml_solve(&P->Eyx[iy], P->Ny, P->Nx, P->ax, P->pmlxp, P->pmlxw, P->pmlxr);
      continue;
    }
    for(long ix=0; ix<P->Nx; ix++) {
      long i = iy + ix*P->Ny;
      if     (ix == 0 && yAntiSymm) P->b[i] = 1 + axm_of(P,ix)*2.0f + axp_of(P,ix);
      else if(ix == 0             ) P->b[i] = 1 + axp_of(P,ix);
      else if(ix < P->Nx-1        ) P->b[i] = 1 + axm_of(P,ix) + axp_of(P,ix);
      else                          P->b[i] = 1 + axm_of(P,ix);

      if(ix > 0) {
        floatcomplex w   = -axm_of(P,ix)/P->b[i-P->Ny];
        P->b[i]         += w*axp_of(P,ix-1);
        P->Eyx[i]       -= w*P->Eyx[i-P->Ny];
      }
    }

    for(long ix=P->Nx-1; ix>=0; ix--) {
      long i = iy + ix*P->Ny;
      P->Eyx[i] = (P->Eyx[i] + (ix == P->Nx-1? 0: axp_of(P,ix)*P->Eyx[i+P->Ny]))/P->b[i];
    }
  }
}

__global__
void substep2a(struct parameters *P_global) {
  // Explicit part of substep 2 out of 2
  __shared__ char Pdummy[sizeof(struct parameters)];
  struct parameters *P = (struct parameters *)Pdummy;
  if(!threadIdx.x && !threadIdx.y) *P = *P_global; // Only let one thread per block do the copying. 
  __syncthreads(); // All threads in the block wait for the copy to have finished
  __shared__ double tiledummy[TILE_DIM][TILE_DIM+1]; // We declare with double because a double is the same size as a float complex. +1 is to avoid memory bank conflicts
  floatcomplex *tile = (floatcomplex *)tiledummy;

  bool xAntiSymm = P->xSymmetry == 2;

  long xTiles = (P->Nx + TILE_DIM - 1)/TILE_DIM;
  long yTiles = (P->Ny + TILE_DIM - 1)/TILE_DIM;
  for(long tileNum=blockIdx.x; tileNum<xTiles*yTiles; tileNum += gridDim.x) {
    long tilexoffset = TILE_DIM*(tileNum%xTiles);
    long tileyoffset = TILE_DIM*(tileNum/xTiles);
    long ix = tilexoffset + threadIdx.y;
    long iy = tileyoffset + threadIdx.x;

    __syncthreads(); // All threads in the block wait for any previous tile usage to have completed
    if(ix<P->Nx && iy<P->Ny) tile[threadIdx.y + threadIdx.x*(TILE_DIM+1)] = P->Eyx[ix*P->Ny + iy]; // load yx data and store in shared memory in tile, which is xy
    __syncthreads(); // All threads in the block wait for the copy to have finished

    ix = tilexoffset + threadIdx.x;
    iy = tileyoffset + threadIdx.y;
    if(ix<P->Nx && iy<P->Ny) {
      long i = ix + iy*P->Nx;

      floatcomplex deltaE = 0;
      if(iy != 0                                 ) deltaE -= (P->E1[i-P->Nx] - P->E1[i])*aym_of(P,iy);
      if(iy == 0 && xAntiSymm                    ) deltaE += P->E1[i]*aym_of(P,iy)*2.0f;
      if(iy != P->Ny-1                           ) deltaE -= (P->E1[i+P->Nx] - P->E1[i])*ayp_of(P,iy);
      P->E2[i] = tile[threadIdx.x + threadIdx.y*(TILE_DIM+1)] + deltaE;
    }
  }
}

__global__
void substep2b(struct parameters *P_global) {
  // Implicit part of substep 2 out of 2
  double EfieldPowerThread = 0;  // 単精度で足すと、セル数が多いとき電力を小さく見積もる
  long threadNum = threadIdx.x + threadIdx.y*blockDim.x + blockIdx.x*blockDim.x*blockDim.y;
  __shared__ char Pdummy[sizeof(struct parameters)];
  struct parameters *P = (struct parameters *)Pdummy;
  if(!threadIdx.x && !threadIdx.y) *P = *P_global; // Only let one thread per block do the copying. 
  __syncthreads(); // All threads in the block wait for the copy to have finished
  bool xAntiSymm = P->xSymmetry == 2;
  for(long ix=threadNum;ix<P->Nx;ix+=gridDim.x*blockDim.x*blockDim.y) {
    if(P->pmlxm) {
      pml_solve(&P->E2[ix], P->Nx, P->Ny, P->ay, P->pmlyp, P->pmlyw, P->pmlyr);
      for(long iy=P->Ny-1; iy>=0; iy--) EfieldPowerThread += normsqr(P->E2[ix + iy*P->Nx]);
      continue;
    }
    for(long iy=0; iy<P->Ny; iy++) {
      long i = ix + iy*P->Nx;
      if     (iy == 0 && xAntiSymm) P->b[i] = 1 + aym_of(P,iy)*2.0f + ayp_of(P,iy);
      else if(iy == 0             ) P->b[i] = 1 + ayp_of(P,iy);
      else if(iy < P->Ny-1        ) P->b[i] = 1 + aym_of(P,iy) + ayp_of(P,iy);
      else                          P->b[i] = 1 + aym_of(P,iy);

      if(iy > 0) {
        floatcomplex w   = -aym_of(P,iy)/P->b[i-P->Nx];
        P->b[i]         += w*ayp_of(P,iy-1);
        P->E2[i]        -= w*P->E2[i-P->Nx];
      }
    }

    for(long iy=P->Ny-1; iy>=0; iy--) {
      long i = ix + iy*P->Nx;
      P->E2[i] = (P->E2[i] + (iy == P->Ny-1? 0: ayp_of(P,iy)*P->E2[i+P->Nx]))/P->b[i];
      EfieldPowerThread += normsqr(P->E2[i]);
    }
  }

  atomicAdd(&P_global->EfieldPower,EfieldPowerThread);
}

__global__
void applyMultiplier(struct parameters *P_global, long iz, struct debug *D) {
  double powerBeforeThread = 0, powerAfterThread = 0;
  long threadNum = threadIdx.x + threadIdx.y*blockDim.x + blockIdx.x*blockDim.x*blockDim.y;
  __shared__ char Pdummy[sizeof(struct parameters)];
  struct parameters *P = (struct parameters *)Pdummy;
  if(!threadIdx.x && !threadIdx.y) *P = *P_global; // Only let one thread per block do the copying
  __syncthreads(); // All threads in the block wait for the copy to have finished
  // PML 使用時 : ADI 演算子自体が境界で電力を吸収するため、電力簿記
  // precisePower を実際の場の電力へ同期させる (そうしないと fieldCorrection が
  // PML の吸収をそのまま打ち消してしまい、境界で反射したのと同じ結果になる)。
  // TPA で precisePower を同率で減らしているのと同じ理由。
  // P はブロック内のコピーなので、デバイス上の本体は syncPmlPower で同期する。
  if(P->pmlxm) P->precisePower = P->EfieldPower;
  float fieldCorrection = (P->EfieldPower != 0) ? (float)sqrt(P->precisePower/P->EfieldPower) : 0.0f;
  float cosvalue = cosf(-P->twistPerStep*iz); // Minus is because we go from the rotated frame to the source frame
  float sinvalue = sinf(-P->twistPerStep*iz);
  // 座標原点のセル番号 : 領域中心。対称境界がある軸では鏡像面 (セル 0 の外側の面)
  const float ix0 = (P->ySymmetry == 0) ? (P->Nx - 1)/2.0f : -0.5f;
  const float iy0 = (P->xSymmetry == 0) ? (P->Ny - 1)/2.0f : -0.5f;
  float scaling = 1/(1 - P->taperPerStep*iz); // Take reciprocal because we go from scaled frame to unscaled frame
  for(long i=threadNum;i<P->Nx*P->Ny;i+=gridDim.x*blockDim.x*blockDim.y) {
    long ix = i%P->Nx;
    float x = P->dx*(ix - ix0);
    long iy = i/P->Nx;
    float y = P->dy*(iy - iy0);
    floatcomplex n = 0;
    if(P->taperPerStep || P->twistPerStep) { // Rotate, scale, interpolate. If we are tapering or twisting, we know that the RIP is 2D
      float x_src = scaling*(cosvalue*x - sinvalue*y);
      float y_src = scaling*(sinvalue*x + cosvalue*y);
      float ix_src = MIN(MAX(0.0f,x_src/P->dx + ix0),(P->Nx - 1)*(1-FLT_EPSILON)); // Fractional index, coerced to be within the source window
      float iy_src = MIN(MAX(0.0f,y_src/P->dy + iy0),(P->Ny - 1)*(1-FLT_EPSILON));
      long ix_low = (long)FLOORF(ix_src);
      long iy_low = (long)FLOORF(iy_src);
      long ix_high = MIN(ix_low + 1,P->Nx - 1);  // 1 セルしかない軸で配列の外を読まない
      long iy_high = MIN(iy_low + 1,P->Ny - 1);
      float ix_frac = ix_src - FLOORF(ix_src);
      float iy_frac = iy_src - FLOORF(iy_src);
      n = P->n_in[ix_low     + P->Nx*(iy_low    )]*(1 - ix_frac)*(1 - iy_frac) +
          P->n_in[ix_high    + P->Nx*(iy_low    )]*(    ix_frac)*(1 - iy_frac) +
          P->n_in[ix_low     + P->Nx*(iy_high   )]*(1 - ix_frac)*(    iy_frac) +
          P->n_in[ix_high    + P->Nx*(iy_high   )]*(    ix_frac)*(    iy_frac); // Bilinear interpolation
    } else if(P->Nz_n == 1) { // 2D RIP
      n = P->n_in[i];
    } else { // 3D RIP
      float z = iz*P->dz;
      long ix_n = MIN(MAX(0L,ix - (P->Nx - P->Nx_n)/2),P->Nx_n-1);
      long iy_n = MIN(MAX(0L,iy - (P->Ny - P->Ny_n)/2),P->Ny_n-1);
      float iz_n = MIN(MAX(0.0f,z/P->dz_n),(P->Nz_n - 1)*(1-FLT_EPSILON)); // Fractional index, coerced to be within the n window
      long iz_n_low = (long)FLOORF(iz_n);
      float iz_n_frac = iz_n - FLOORF(iz_n);
      n = P->n_in[ix_n + P->Nx_n*iy_n + P->Ny_n*P->Nx_n*(iz_n_low    )]*(1 - iz_n_frac) +
          P->n_in[ix_n + P->Nx_n*iy_n + P->Ny_n*P->Nx_n*(iz_n_low + 1)]*(    iz_n_frac); // Linear interpolation in z
    }
    if(iz == P->iz_end-1) P->n_out[i] = n;
    float n_bend = CREALF(n)*(1-(sqrf(CREALF(n))*(x*P->cosBendDirection+y*P->sinBendDirection)/2/P->RoC*P->rho_e))*exp((x*P->cosBendDirection+y*P->sinBendDirection)/P->RoC);
    // 近軸方程式 dE/dz = -i*k0*(n^2 - n_0^2)/(2*n_0)*E に複素屈折率 n - i*ni を入れた式 (wabpm と同じ)。
    //   位相 : n^2 - ni^2 - n_0^2、吸収 : n*ni/n_0
    // 上流 BPM-Matlab は弱導波を仮定し、位相の ni^2 を省き、吸収を ni としている。金属では界が深く入り、
    // 屈折率差の大きい導波路では吸収が neff/n 倍になる
    float ni = CIMAGF(n);
    float loss = (ni != 0) ? n_bend*ni/P->n_0 : 0.0f;
    floatcomplex a = P->multiplier[i]*CEXPF(P->d*(loss + (sqrf(n_bend) - sqrf(ni) - sqrf(P->n_0))*I/(2*P->n_0))); // Multiplier includes only the edge absorber
    // 吸収の前後の電力。減衰率は倍精度で別に求める (|a|^2 は単精度なので、弱い吸収では 1 に丸まり、
    // 強い吸収では 0 になる)
    double e2 = normsqr(P->E2[i]);
    double mult = P->multiplier[i];
    powerBeforeThread += e2;
    powerAfterThread += ((loss != 0) || (mult != 1)) ? e2*mult*mult*exp(2.0*P->d*loss) : e2;
    if(P->pmlxm) {
      // PML 使用時は電力を補正しないので、毎ステップ同じ値の因子を倍精度で掛ける (丸めが溜まるのを防ぐ)
      const double ph = P->d*((double)n_bend*n_bend - (double)ni*ni - (double)P->n_0*P->n_0)/(2.0*P->n_0);
      const double am = mult*exp((double)P->d*loss);
      const double c = am*cos(ph), s = am*sin(ph);
      const double er = CREALF(P->E2[i]), ei = CIMAGF(P->E2[i]);
      P->E2[i] = (float)(er*c - ei*s) + (float)(er*s + ei*c)*I;
    } else {
      P->E2[i] *= fieldCorrection*a;
    }
  }

  atomicAdd(&P_global->powerBefore,powerBeforeThread);
  atomicAdd(&P_global->powerAfter,powerAfterThread);
}

// PML 使用時の precisePower の同期 (本体側)。applyMultiplier の直前に呼ぶ。
// これが無いと最終的な precisePower (出力電力) に PML の吸収が反映されない
__global__
void syncPmlPower(struct parameters *P) {
  if(P->pmlxm) P->precisePower = P->EfieldPower;
}

__global__
void updatePrecisePower(struct parameters *P) {
// 吸収の前後の電力の比を掛ける (吸収が無ければ比は 1)
if(P->powerBefore != 0) P->precisePower *= P->powerAfter/P->powerBefore;
P->powerBefore = 0;
P->powerAfter = 0;
}

// 二光子吸収 (TPA) : E2 *= exp(-(beta/2)*I*dz), I = |E2|^2 [W/m^2]
// (CPU 版 sol/solve_bpm.cpp と同一。物理スケーリング済みの界を仮定し、
//  強度の減衰率 alpha = beta*I に対し界には alpha/2 を適用する)
// sums[0] に適用前、sums[1] に適用後の電力和を積算する (電力簿記の補正用)。
__global__
void applyTPA(struct parameters *P, const float *beta, double dz, double *sums) {
  double pb = 0, pa = 0;
  for(long i = blockIdx.x*(long)blockDim.x + threadIdx.x; i < P->Nx*P->Ny; i += gridDim.x*(long)blockDim.x) {
    const floatcomplex e = P->E2[i];
    const double i2 = ((double)CREALF(e)*CREALF(e)) + ((double)CIMAGF(e)*CIMAGF(e));
    const double b = beta[i];
    pb += i2;
    if(b > 0) {
      // CPU 版 (sol/solve_bpm.cpp) と同一 : 倍精度で exp を評価してから float 化する
      const float g = (float)exp(-0.5*b*i2*dz);
      P->E2[i] = e*g;
      pa += i2*(double)g*g;
    } else {
      pa += i2;
    }
  }
  atomicAdd(&sums[0], pb);
  atomicAdd(&sums[1], pa);
}

// TPA による電力簿記の補正 : precisePower *= (適用後 / 適用前)
// (次ステップの fieldCorrection が TPA 減衰を打ち消さないようにする)
__global__
void scalePrecisePowerByTPA(struct parameters *P, const double *sums) {
  if(sums[0] > 0) P->precisePower *= sums[1]/sums[0];
}


// z 断面の統計量 (GUI 表示用の /trace) をデバイス上で集計する
// acc[0..4] = sum|E|^2, sum x|E|^2, sum y|E|^2, sum x^2|E|^2, sum y^2|E|^2
// acc[5]    = |E|^2 の最大値 (非負 double は IEEE ビット列の大小と順序が一致するため
//             unsigned long long の atomicMax で求められる)
__global__
void fieldTrace(struct parameters *P, const double *xc, const double *yc, double *acc) {
  double s = 0, sx = 0, sy = 0, sxx = 0, syy = 0, pk = 0;
  for(long i = blockIdx.x*(long)blockDim.x + threadIdx.x; i < P->Nx*P->Ny; i += gridDim.x*(long)blockDim.x) {
    const long ix = i % P->Nx;
    const long iy = i / P->Nx;
    const floatcomplex e = P->E2[i];
    const double iv = ((double)CREALF(e)*CREALF(e)) + ((double)CIMAGF(e)*CIMAGF(e));
    s   += iv;
    sx  += xc[ix]*iv;
    sy  += yc[iy]*iv;
    sxx += xc[ix]*xc[ix]*iv;
    syy += yc[iy]*yc[iy]*iv;
    if(iv > pk) pk = iv;
  }
  atomicAdd(&acc[0], s);
  atomicAdd(&acc[1], sx);
  atomicAdd(&acc[2], sy);
  atomicAdd(&acc[3], sxx);
  atomicAdd(&acc[4], syy);
  atomicMax((unsigned long long *)&acc[5], (unsigned long long)__double_as_longlong(pk));
}

__global__
void swapEPointers(struct parameters *P, long iz) {
  P->EfieldPower = 0;
  floatcomplex *temp = P->E1;
  P->E1 = P->E2;
  P->E2 = temp;
}

#define gpuErrchk(ans) { gpuAssert((ans), __FILE__, __LINE__); }
inline void gpuAssert(cudaError_t code, const char *file, int line) {
  if (code != cudaSuccess) {
    // 上流 (MEX) はここで無限に待つ。単独のプログラムなので、内容を表示して終わる
    fprintf(stderr, "*** CUDA error : %s (%s:%d)\n", cudaGetErrorString(code), file, line);
    exit(1);
  }
}

void createDeviceStructs(struct parameters *P, struct parameters **P_devptr,
                         struct debug *D, struct debug **D_devptr) {
  long N = P->Nx*P->Ny;
  long N_n = P->Nx_n*P->Ny_n*P->Nz_n;
  struct parameters P_tempvar = *P;

  gpuErrchk(cudaMalloc(&P_tempvar.E1,N*sizeof(floatcomplex)));
  gpuErrchk(cudaMemcpy(P_tempvar.E1,P->E1,N*sizeof(floatcomplex),cudaMemcpyHostToDevice));
  gpuErrchk(cudaMalloc(&P_tempvar.E2,N*sizeof(floatcomplex)));
  gpuErrchk(cudaMalloc(&P_tempvar.Eyx,N*sizeof(floatcomplex)));

  gpuErrchk(cudaMalloc(&P_tempvar.n_out,N*sizeof(floatcomplex)));

  gpuErrchk(cudaMalloc(&P_tempvar.b,N*sizeof(floatcomplex)));
  gpuErrchk(cudaMalloc(&P_tempvar.multiplier,N*sizeof(float)));
  gpuErrchk(cudaMemcpy(P_tempvar.multiplier,P->multiplier,N*sizeof(float),cudaMemcpyHostToDevice));
  gpuErrchk(cudaMalloc(&P_tempvar.n_in,N_n*sizeof(floatcomplex)));
  gpuErrchk(cudaMemcpy(P_tempvar.n_in,P->n_in,N_n*sizeof(floatcomplex),cudaMemcpyHostToDevice));

  // PML (複素座標伸長) の面係数 (ホスト側が NULL なら PML 無効のまま)
  if(P->pmlxm) {
    gpuErrchk(cudaMalloc(&P_tempvar.pmlxm,P->Nx*sizeof(floatcomplex)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlxm,P->pmlxm,P->Nx*sizeof(floatcomplex),cudaMemcpyHostToDevice));
    gpuErrchk(cudaMalloc(&P_tempvar.pmlxp,P->Nx*sizeof(floatcomplex)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlxp,P->pmlxp,P->Nx*sizeof(floatcomplex),cudaMemcpyHostToDevice));
    gpuErrchk(cudaMalloc(&P_tempvar.pmlym,P->Ny*sizeof(floatcomplex)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlym,P->pmlym,P->Ny*sizeof(floatcomplex),cudaMemcpyHostToDevice));
    gpuErrchk(cudaMalloc(&P_tempvar.pmlyp,P->Ny*sizeof(floatcomplex)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlyp,P->pmlyp,P->Ny*sizeof(floatcomplex),cudaMemcpyHostToDevice));
    gpuErrchk(cudaMalloc(&P_tempvar.pmlxw,P->Nx*2*sizeof(double)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlxw,P->pmlxw,P->Nx*2*sizeof(double),cudaMemcpyHostToDevice));
    gpuErrchk(cudaMalloc(&P_tempvar.pmlxr,P->Nx*2*sizeof(double)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlxr,P->pmlxr,P->Nx*2*sizeof(double),cudaMemcpyHostToDevice));
    gpuErrchk(cudaMalloc(&P_tempvar.pmlyw,P->Ny*2*sizeof(double)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlyw,P->pmlyw,P->Ny*2*sizeof(double),cudaMemcpyHostToDevice));
    gpuErrchk(cudaMalloc(&P_tempvar.pmlyr,P->Ny*2*sizeof(double)));
    gpuErrchk(cudaMemcpy(P_tempvar.pmlyr,P->pmlyr,P->Ny*2*sizeof(double),cudaMemcpyHostToDevice));
  }

  gpuErrchk(cudaMalloc(P_devptr, sizeof(struct parameters)));
  gpuErrchk(cudaMemcpy(*P_devptr,&P_tempvar,sizeof(struct parameters),cudaMemcpyHostToDevice));

  // Allocate and copy debug struct
  struct debug D_tempvar = *D;
  gpuErrchk(cudaMalloc(D_devptr, sizeof(struct debug)));
  gpuErrchk(cudaMemcpy(*D_devptr,&D_tempvar,sizeof(struct debug),cudaMemcpyHostToDevice));
}

void retrieveAndFreeDeviceStructs(struct parameters *P, struct parameters *P_dev,
                                  struct debug *D, struct debug *D_dev) {
  long N = P->Nx*P->Ny;
  struct parameters P_temp; gpuErrchk(cudaMemcpy(&P_temp,P_dev,sizeof(struct parameters),cudaMemcpyDeviceToHost));
  gpuErrchk(cudaMemcpy(P->Efinal,P_temp.E2,N*sizeof(floatcomplex),cudaMemcpyDeviceToHost));
  gpuErrchk(cudaMemcpy(P->n_out,P_temp.n_out,N*sizeof(floatcomplex),cudaMemcpyDeviceToHost));
  gpuErrchk(cudaFree(P_temp.n_out));
  P->precisePower = P_temp.precisePower;

  gpuErrchk(cudaFree(P_temp.E1));
  gpuErrchk(cudaFree(P_temp.E2));
  gpuErrchk(cudaFree(P_temp.Eyx));
  gpuErrchk(cudaFree(P_temp.b));
  gpuErrchk(cudaFree(P_temp.multiplier));
  gpuErrchk(cudaFree(P_temp.n_in));
  if(P_temp.pmlxm) {
    gpuErrchk(cudaFree(P_temp.pmlxm));
    gpuErrchk(cudaFree(P_temp.pmlxp));
    gpuErrchk(cudaFree(P_temp.pmlym));
    gpuErrchk(cudaFree(P_temp.pmlyp));
    gpuErrchk(cudaFree(P_temp.pmlxw));
    gpuErrchk(cudaFree(P_temp.pmlxr));
    gpuErrchk(cudaFree(P_temp.pmlyw));
    gpuErrchk(cudaFree(P_temp.pmlyr));
  }
  gpuErrchk(cudaFree(P_dev));


  gpuErrchk(cudaMemcpy(D, D_dev, sizeof(struct debug),cudaMemcpyDeviceToHost));
  gpuErrchk(cudaFree(D_dev));
}

/*
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, mxArray const *prhs[]) {
  struct parameters P_var;
  struct parameters *P = &P_var;
  P->Nx = (long)mxGetM(prhs[0]);
  P->Ny = (long)mxGetN(prhs[0]);
  P->dx = *(float *)mxGetData(mxGetField(prhs[1],0,"dx"));
  P->dy = *(float *)mxGetData(mxGetField(prhs[1],0,"dy"));
  P->dz = *(float *)mxGetData(mxGetField(prhs[1],0,"dz"));
  P->iz_start = *(long *)mxGetData(mxGetField(prhs[1],0,"iz_start"));
  P->iz_end = *(long *)mxGetData(mxGetField(prhs[1],0,"iz_end"));
  P->taperPerStep = *(float *)mxGetData(mxGetField(prhs[1],0,"taperPerStep"));
  P->twistPerStep = *(float *)mxGetData(mxGetField(prhs[1],0,"twistPerStep"));
  P->xSymmetry = *(unsigned char *)mxGetData(mxGetField(prhs[1],0,"xSymmetry"));
  P->ySymmetry = *(unsigned char *)mxGetData(mxGetField(prhs[1],0,"ySymmetry"));
  P->d = *(float *)mxGetData(mxGetField(prhs[1],0,"d"));
  P->n_0 = *(float *)mxGetData(mxGetField(prhs[1],0,"n_0"));
  P->n_in = (floatcomplex *)mxGetData(mxGetField(prhs[1],0,"n_mat"));
  mwSize nDims = mxGetNumberOfDimensions(mxGetField(prhs[1],0,"n_mat"));
  mwSize const *dimPtr = mxGetDimensions(mxGetField(prhs[1],0,"n_mat"));
  P->Nx_n = (long)dimPtr[0];
  P->Ny_n = (long)dimPtr[1];
  P->Nz_n = nDims > 2? (long)dimPtr[2]: 1;
  P->dz_n = *(float *)mxGetData(mxGetField(prhs[1],0,"dz_n"));
  P->rho_e = *(float *)mxGetData(mxGetField(prhs[1],0,"rho_e"));
  P->RoC = *(float *)mxGetData(mxGetField(prhs[1],0,"RoC"));
  P->sinBendDirection = sin(*(float *)mxGetData(mxGetField(prhs[1],0,"bendDirection"))/180*PI);
  P->cosBendDirection = cos(*(float *)mxGetData(mxGetField(prhs[1],0,"bendDirection"))/180*PI);
  P->E1 = (floatcomplex *)mxGetData(prhs[0]); // Input E field
  dimPtr = mxGetDimensions(prhs[0]);
  P->Efinal = (floatcomplex *)mxGetData(plhs[0] = mxCreateNumericArray(2,dimPtr,mxSINGLE_CLASS,mxCOMPLEX)); // Output E field
  P->n_out = (floatcomplex *)mxGetData(plhs[1] = mxCreateNumericArray(2,dimPtr,mxSINGLE_CLASS,mxCOMPLEX)); // Output refractive index
  P->precisePower = (float)mxGetScalar(mxGetField(prhs[1],0,"inputPrecisePower"));
  #ifndef __NVCC__
  P->E2 = (floatcomplex *)((P->iz_end - P->iz_start)%2? P->Efinal: malloc(P->Nx*P->Ny*sizeof(floatcomplex)));
  #endif
  P->multiplier = (float *)mxGetData(mxGetField(prhs[1],0,"multiplier")); // Array of multiplier values to apply to the E field after each step, due to the edge absorber outside the main simulation window
  P->ax = *(floatcomplex *)mxGetData(mxGetField(prhs[1],0,"ax"));
  P->ay = *(floatcomplex *)mxGetData(mxGetField(prhs[1],0,"ay"));
  
  bool ctrlc_caught = false;      // Has a ctrl+c been passed from MATLAB?
  P->EfieldPower = 0;
  P->powerBefore = 0;
  P->powerAfter = 0;
  #ifdef __NVCC__
  int temp, nBlocks; gpuErrchk(cudaOccupancyMaxPotentialBlockSize(&nBlocks,&temp,&substep1a,0,0));
  dim3 blockDims(TILE_DIM,TILE_DIM,1);

  struct parameters *P_dev;
  struct debug D_var = {{0.0,0.0,0.0},{0,0,0}};
  struct debug *D = &D_var;
  struct debug *D_dev;
  createDeviceStructs(P,&P_dev,D,&D_dev);
  #else
  #ifdef _OPENMP
  bool useAllCPUs = mxIsLogicalScalarTrue(mxGetField(prhs[1],0,"useAllCPUs"));
  long numThreads = useAllCPUs || omp_get_num_procs() == 1? omp_get_num_procs(): omp_get_num_procs()-1;
  #else
  long numThreads = 1;
  #endif
  P->b = (floatcomplex *)malloc(numThreads*MAX(P->Nx,P->Ny)*sizeof(floatcomplex));
  #ifdef _OPENMP
  #pragma omp parallel num_threads(useAllCPUs || omp_get_num_procs() == 1? omp_get_num_procs(): omp_get_num_procs()-1)
  #endif
  #endif
  {
    for(long iz=P->iz_start; iz<P->iz_end; iz++) {
      if(ctrlc_caught) break;
      
      #ifdef __NVCC__
      substep1a<<<nBlocks, blockDims>>>(P_dev); // xy -> yx
      substep1b<<<nBlocks, blockDims>>>(P_dev); // yx -> yx
      substep2a<<<nBlocks, blockDims>>>(P_dev); // yx -> xy
      substep2b<<<nBlocks, blockDims>>>(P_dev); // xy -> xy
      syncPmlPower<<<1,1>>>(P_dev);
      applyMultiplier<<<nBlocks, blockDims>>>(P_dev,iz,D_dev); // xy -> xy
      #else
      substep1a(P);
      substep1b(P);
      substep2a(P);
      substep2b(P);
      applyMultiplier(P,iz,NULL);
      #endif

      #ifdef _OPENMP
      #pragma omp master
      #endif
      {
        #ifdef __NVCC__
        if(iz+1 < P->iz_end) swapEPointers<<<1,1>>>(P_dev,iz);
        updatePrecisePower<<<1,1>>>(P_dev);
        gpuErrchk(cudaDeviceSynchronize()); // Wait until all kernels have finished
        #else
        if(iz+1 < P->iz_end) swapEPointers(P,iz);
        updatePrecisePower(P);
        #endif
        
        #ifndef __clang__
        if(utIsInterruptPending()) {
          ctrlc_caught = true;
          printf("\nCtrl+C detected, stopping.\n");
        }
        #endif
      }
      #ifdef _OPENMP
      #pragma omp barrier
      #endif
    }
  }
  #ifdef __NVCC__
  gpuErrchk(cudaDeviceSynchronize()); // Wait until all kernels have finished
  retrieveAndFreeDeviceStructs(P,P_dev,D,D_dev);
//   printf("\nDebug: %.18e %.18e %.18e %llu %llu %llu\n          ",D->dbls[0],D->dbls[1],D->dbls[2],D->ulls[0],D->ulls[1],D->ulls[2]);
  #else
  if(P->E1 != mxGetData(prhs[0]) && P->E1 != P->Efinal) free(P->E1); // Part of the reason for checking this is to properly handle ctrl-c cases
  free(P->b);
  #endif
  double *outputPrecisePowerPtr = (double *)mxGetData(plhs[2] = mxCreateDoubleMatrix(1,1,mxREAL));
  *outputPrecisePowerPtr = P->precisePower;
  return;
}
*/



