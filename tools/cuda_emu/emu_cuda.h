// CUDA ランタイムの CPU 模擬 (GPU の無い環境で obpm_cuda の数値を確認するための検証専用)
//   カーネルは全スレッドを順番に実行する。使い方と限界は run.py の先頭を参照
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <type_traits>
#include "thrust/complex.h"   // nvcc と同じく、ソースの先頭より前に読み込んでおく
#define __global__
#define __device__
#define __host__
#define __forceinline__ inline
#define __constant__ static
#define __shared__ alignas(16) static
#define __syncthreads emu_sync
struct dim3 { unsigned x, y, z; dim3(unsigned a=1,unsigned b=1,unsigned c=1):x(a),y(b),z(c){} };
struct emu3 { int x, y, z; };
extern emu3 blockIdx, threadIdx, blockDim, gridDim;
typedef int cudaError_t; enum { cudaSuccess = 0 };
enum cudaMemcpyKind { cudaMemcpyHostToHost, cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost, cudaMemcpyDeviceToDevice };
struct cudaDeviceProp { char name[256]; size_t totalGlobalMem; int multiProcessorCount, major, minor; };
void emu_open(); void emu_close(); bool emu_isdev(const void *p, size_t n); void emu_sync();
void emu_run(dim3 g, dim3 b, void (*f)(void *), void *c, bool fiber);
cudaError_t emu_malloc(void **p, size_t n);
cudaError_t cudaFree(void *p);
cudaError_t cudaMemcpy(void *d, const void *s, size_t n, cudaMemcpyKind k);
cudaError_t cudaMemset(void *d, int c, size_t n);
template<class T> cudaError_t cudaMalloc(T **p, size_t n) { return emu_malloc((void **)p, n); }
template<class T> cudaError_t cudaMallocManaged(T **p, size_t n) { abort(); }
template<class T> cudaError_t cudaMemcpyToSymbol(T &d, const void *s, size_t n) { memcpy((void *)&d, s, n); return 0; }
inline cudaError_t cudaDeviceSynchronize() { return 0; }
inline cudaError_t cudaGetLastError() { return 0; }
inline const char *cudaGetErrorString(cudaError_t) { return "emu"; }
inline cudaError_t cudaGetDeviceCount(int *n) { *n = 1; return 0; }
inline cudaError_t cudaSetDevice(int) { return 0; }
inline cudaError_t cudaGetDeviceProperties(cudaDeviceProp *p, int) { strcpy(p->name, "CPU emulation"); p->totalGlobalMem = 1<<30; p->multiProcessorCount = 1; p->major = 6; p->minor = 0; return 0; }
template<class A, class B> A atomicAdd(A *p, B v) { A o = *p; *p += v; return o; }
template<class A> A atomicMax(A *p, A v) { A o = *p; if (v > o) *p = v; return o; }
inline long long __double_as_longlong(double d) { long long l; memcpy(&l, &d, 8); return l; }
template<class F, class G, class B> void emu_launch(G g, B b, bool fiber, F f) {
  emu_run(dim3(g), dim3(b), [](void *c) { (*(F *)c)(); }, &f, fiber);
}
#ifndef EMU_FIBER
#define EMU_FIBER false
#endif
template<class F> cudaError_t cudaOccupancyMaxPotentialBlockSize(int *g, int *b, F, size_t, int) { *g = 16; *b = 256; return 0; }
inline cudaError_t cudaMemcpy2D(void *d, size_t dp, const void *s, size_t sp, size_t w, size_t h, cudaMemcpyKind k) {
  for (size_t j = 0; j < h; j++) cudaMemcpy((char *)d + j * dp, (const char *)s + j * sp, w, k); return 0; }
