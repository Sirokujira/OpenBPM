---
paths:
  - "cuda/**"
  - "cuda_mpi/**"
  - "bpm/*.cu"
  - "src/cuda_Main.cu"
---

# CUDA 開発の規約

- **CI の開発環境に GPU 実機はない**。CUDA 変更の検証は
  `cmake -S . -B build-cuda -DWITH_CUDA=ON` でのコンパイル (CUDA 12.0) まで。
  実行検証が未実施であることをコミットメッセージとチェックリストに明記する。
  BPM の CUDA 変更では加えて `python3 tools/cuda_emu/run.py` を実行する。.cu を CPU 上で模擬実行して
  CPU 版と数値を比較する (式・添字・転送の向き・ホストからのデバイスメモリ参照・未初期化の読み出しを
  検出できる。スレッド間の競合・実機の丸め・性能は分からない)。機能を足したら `CASES` にも足す。
  伝搬の式を変えたら、独立な基準解とも比べる (`python3 tests/check_reference.py --bin <作業ディレクトリ>/obpm_emu`。CI でも実行)。
  `CASES` を足したら、丸めの違う CPU 版 (`-DCMAKE_C_FLAGS=-march=native -DCMAKE_CXX_FLAGS=-march=native` でビルド) とも
  `run.py --obpm <そのobpm>` で比べる。真の値が 0 の量は丸めの残りしか入らず、手元では差 0 でも CI の計算機で不合格になる。
  FDTD 側 (`cuda/` の update/pml/dft など、`cuda_mpi/`) の変更では `run.py --mpi` を実行する
  (`obpm_cuda_mpi` を模擬実行して `obpm_mpi` と比較する。要 `bin/obpm_mpi`)。
  (2026-08-21 に Windows + CUDA 13.1 + RTX 3060 で `obpm_cuda` の実行を確認。
  nvcc 13 は sm_60/70 を受けないので CMake は nvcc の版で既定 arch を切り替える。
  HDM (既定) では device メモリを host から読めない — OpenFDTD で HDF5
  スナップショットが実際に落ちた。`-cpu` / UM で出ないバグがある。)
- **CPU/CUDA パリティ**: CPU 版 (`sol/solve_bpm.cpp`) に機能を追加したら、
  CUDA 版 (`cuda/solve_bpm.cu`) にも同じ変更を反映する。すぐに実装できない場合は
  未対応の**実行時警告**を必ず入れる (サイレント無視は禁止)。
  現状、BPM のキーワードに既知の未対応は無い (`polarization = full` / `wideangle = 2` / `evdamp` は
  実装済み・実機未検証の note を表示)。
  `wlsweep` は実装済み・実機未検証の note を表示。
- **逆に「未対応」の警告を残したままにしない**: 実装したのに「無視される」と
  警告し続けると、正しい結果まで捨てられてしまう (過去に `tpa` / `powersweep` で
  発生)。実装済みだが実機未検証の場合は「無視される」ではなく
  「実機未検証」である旨の note にする。
- グローバル変数 (`NTpaB`, `PowerSweep`, `BPM` 等) は `obpm.h` の EXTERN パターン。
  実体は `#define MAIN` する `src/cuda_Main.cu` 側で確保される。
- 拡張パス (広角/半ベクトル) はデバイス常駐コンテキスト `wabpm_gpu_*` を使う。
  ホストへの全電界コピー (`wabpm_gpu_get_field`) は高コストなのでフレーム記録など
  必要時のみに限定する。
- CUDA エラーは `CUDA_CHECK()` マクロで検査する。
