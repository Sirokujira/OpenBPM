// CUDA ランタイムの CPU 模擬 (実体)。
//   - デバイスメモリはカーネルと cudaMemcpy / cudaMemset の間だけアクセスを許可する。
//     ホストのコードが直接触れると SIGSEGV で落ちる (HDM の実機と同じ)
//   - 確保直後は NaN で埋める (未初期化の読み出しを検出)。末尾は保護ページに接する
//   - cudaMemcpy の向きと範囲を検査する
#include "emu_cuda.h"
#include <map>
#include <vector>
#include <sys/mman.h>
#include <ucontext.h>
emu3 blockIdx, threadIdx, blockDim, gridDim;
static std::map<char *, size_t> R; static int depth; static const size_t PG = 4096;
// 確保領域の末尾を保護ページに接して置く (範囲外アクセスを検出)
static size_t up(size_t n) { return (n + PG - 1) / PG * PG; }
static std::map<char *, char *> base;
void emu_open()  { if (depth++ == 0) for (auto &r : R) mprotect(r.first, r.second, PROT_READ | PROT_WRITE); }
void emu_close() { if (--depth == 0) for (auto &r : R) mprotect(r.first, r.second, PROT_NONE); }
cudaError_t emu_malloc(void **p, size_t n) {
  if (n == 0) { *p = NULL; return 0; }
  const size_t a = (n + 15) / 16 * 16, m = up(a);
  char *b = (char *)mmap(0, m + PG, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  mprotect(b, m, PROT_READ | PROT_WRITE); memset(b, 0xFF, m);   // NaN で埋める
  if (!depth) mprotect(b, m, PROT_NONE);
  R[b] = m; *p = b + (m - a); base[(char *)*p] = b; return 0;
}
cudaError_t cudaFree(void *p) {
  if (!p) return 0;
  auto it = base.find((char *)p); if (it == base.end()) { fprintf(stderr, "EMU: bad cudaFree\n"); abort(); }
  munmap(it->second, R[it->second] + PG); R.erase(it->second); base.erase(it); return 0;
}
bool emu_isdev(const void *p, size_t n) {
  auto it = R.upper_bound((char *)p); if (it == R.begin()) return false; --it;
  return (char *)p + n <= it->first + it->second;
}
cudaError_t cudaMemcpy(void *d, const void *s, size_t n, cudaMemcpyKind k) {
  if (!n) return 0;
  const bool dd = (k == cudaMemcpyHostToDevice || k == cudaMemcpyDeviceToDevice), sd = (k == cudaMemcpyDeviceToHost || k == cudaMemcpyDeviceToDevice);
  if (emu_isdev(d, n) != dd || emu_isdev(s, n) != sd) { fprintf(stderr, "EMU: cudaMemcpy direction/size error kind=%d n=%zu\n", k, n); abort(); }
  emu_open(); memmove(d, s, n); emu_close(); return 0;
}
cudaError_t cudaMemset(void *d, int c, size_t n) {
  if (!n) return 0;
  if (!emu_isdev(d, n)) { fprintf(stderr, "EMU: cudaMemset range error\n"); abort(); }
  emu_open(); memset(d, c, n); emu_close(); return 0;
}
// __syncthreads : 1 スレッド = 1 コルーチン。全スレッドが同期点に来るまで順に回す
static ucontext_t mainc; static std::vector<ucontext_t> ctx; static std::vector<char *> stk; static std::vector<int> done;
static int cur = -1; static void (*F)(void *); static void *C;
void emu_sync() { if (cur < 0) { fprintf(stderr, "EMU: barrier in non-fiber kernel\n"); abort(); } swapcontext(&ctx[cur], &mainc); }
static void tramp() { F(C); done[cur] = 1; swapcontext(&ctx[cur], &mainc); }
void emu_run(dim3 g, dim3 b, void (*f)(void *), void *c, bool fiber) {
  emu_open();
  gridDim = {(int)g.x, (int)g.y, (int)g.z}; blockDim = {(int)b.x, (int)b.y, (int)b.z};
  const int nt = b.x * b.y * b.z; F = f; C = c;
  for (int bz = 0; bz < gridDim.z; bz++) for (int by = 0; by < gridDim.y; by++) for (int bx = 0; bx < gridDim.x; bx++) {
    blockIdx = {bx, by, bz};
    auto T = [&](int t) { threadIdx = {t % blockDim.x, t / blockDim.x % blockDim.y, t / blockDim.x / blockDim.y}; };
    if (!fiber) { for (int t = 0; t < nt; t++) { T(t); f(c); } continue; }
    while ((int)stk.size() < nt) stk.push_back((char *)malloc(65536));
    if ((int)ctx.size() < nt) ctx.resize(nt);
    done.assign(nt, 0);
    for (int t = 0; t < nt; t++) { getcontext(&ctx[t]); ctx[t].uc_stack.ss_sp = stk[t]; ctx[t].uc_stack.ss_size = 65536; ctx[t].uc_link = 0; makecontext(&ctx[t], tramp, 0); }
    for (int left = nt; left > 0;) { int fin = 0; for (int t = 0; t < nt; t++) if (!done[t]) { T(t); cur = t; swapcontext(&mainc, &ctx[t]); fin += done[t]; } left -= fin;
      if (fin && left) { fprintf(stderr, "EMU: barrier divergence\n"); abort(); } }
    cur = -1;
  }
  emu_close();
}
