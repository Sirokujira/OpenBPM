# OpenBPM エージェント向けガイド (Codex / その他 AI エージェント用)

このファイルは OpenAI Codex など AGENTS.md を読むエージェント向け。
Claude Code 向けの CLAUDE.md と内容を同期させている (人手で編集する場合は両方更新)。

OpenFDTD のコード構造を土台にしたビーム伝搬法 (BPM) 光導波路ソルバー (C/C++)。
伝搬カーネルは BPM-MATLAB の FDBPM (Douglas-Gunn ADI) 移植 + 独自拡張
(広角 Pade(1,1) / 半ベクトル / モードソルバ / TPA 非線形 / 波長掃引 /
テーパ・ツイスト / 対称境界)。
ドキュメント・コメント・コミットメッセージは**日本語**で書く。

## ビルド・テスト (まずこれが通ることを確認)

```sh
# 依存: cmake, gcc/g++, libhdf5-dev, libeigen3-dev (+ OpenMP, テストに h5py/numpy)
# ビルドタイプ未指定時は Release (最適化あり) が既定。デバッグは -DCMAKE_BUILD_TYPE=Debug
cmake -S . -B build -DWITH_CUDA=OFF -DWITH_MPI=OFF -DWITH_TESTS=ON
cmake --build build -j
ctest --test-dir build --output-on-failure   # 解析解との比較検証 27 本
```

回帰 (必ず確認):
- `bin/obpm -n 2 data/sample/fiber.ofd` → obpm.log に `normal end`、
  `output power = 3.122506e+02` が**不変**であること
- `obpm_post` 後の `bpm_ixz.csv` が変更前と md5 一致であること

## 物理検証ファースト (最重要ルール)

これは数値物理ソルバーである。「ビルドが通る・落ちない」は合格条件ではない。
**数値が物理として正しいことを示して初めて完了**とする。詳細な検証マトリクスと
使える解析解 (ガウシアン回折 w(z)、吸収 exp(-2k0n''z)、スラブ分散方程式、
LP モード、GI 自己集束ピッチ、チルト変位) は `.claude/rules/physics-validation.md`
を参照。理論との差が出たらメッシュ/ステップを半分にして収束方向を確認し、
離散化誤差と実装バグを区別する。

`bpm/FDBPMpropagator.c/.cu` は BPM-MATLAB (github.com/ankrh/BPM-Matlab) の移植。
挙動を変える修正は上流と照合してから行う。吸収と位相の指数 (複素 n^2 から計算) と電力の帳簿
(減衰の前後の比を倍精度で掛ける) は意図して上流と変えてある。上流に合わせて戻さないこと。

## 入力キーワード追加時の配線チェックリスト

.ofd キーワードの追加/変更は以下を**全部**揃えて 1 コミットにする
(詳細: `.claude/rules/keyword-wiring.md`):

1. `include/obpm.h` — BPM 構造体へフィールド追加 (単位と既定値をコメント)
2. `sol/input_data.c` — 既定値の初期化 + パース。**省略時は従来動作とバイト一致**
3. `sol/solve_bpm.cpp` — CPU 実装 (近軸パスと wabpm パスの**両方**)
4. `cuda/solve_bpm.cu` — CUDA 実装。未対応なら**実行時 warning 必須** (サイレント無視は禁止)。
   逆に**実装したら「無視される」警告を必ず消す** (残すと正しい結果まで捨てられる。
   実装済みだが GPU 実機未検証の場合は「実機未検証」の note にする)
5. `data/` — 動作サンプル .ofd (期待される物理挙動をコメントで明記)
6. `ReadMe.md` — キーワード表へ行追加 (CUDA 対応状況も明記)
7. CI — 必要ならスモーク追加

## アーキテクチャ地図

| パス | 役割 |
|---|---|
| `src/sol_Main.cpp` | `obpm` エントリ。入力読込 → `solve_bpm()` → 出力 |
| `sol/solve_bpm.cpp` | BPM 本体 (CPU)。屈折率構築→励振→伝搬 (近軸/広角)→HDF5 出力 |
| `cuda/solve_bpm.cu` | 同 CUDA 版。**sol 側と鏡写しに保つこと** |
| `bpm/FDBPMpropagator.c/.cu` | スカラー近軸カーネル (BPM-MATLAB 移植) |
| `bpm/wabpm.cpp/.cu` | 広角/半ベクトルの一般化 ADI (倍精度) |
| `bpm/vmodes.cpp` | スカラー・半ベクトル・完全ベクトル共通のモードソルバ (ブロック Davidson 法, Eigen 使用)、導波のしきい値、偏波角の基本モードの合成。`modes = <n>` と `launch = mode` から使用 |
| `tools/cuda_emu/` | CUDA 版 (.cu) を GPU 無しで模擬実行し CPU 版と比較する検証環境 (`run.py`、`--mpi` で CUDA + MPI 版、Linux + gcc) |
| `sol/input_data.c` | .ofd パーサ。BPM 拡張キーワードもここ |
| `post/postbpm.c` | obpm_post の BPM 可視化 (/field 等高線 + /trace 折れ線グラフ) |
| `tests/` | ctest 27 本 (単体: wabpm/modes/allset/fdbpm/pml/fullvec/finc (FDTD の平面波)、結合: ONN/モードビート/波長掃引/不均一メッシュ / 励振の偏波角 / 分散性材料 / 対称境界 / 入力の検査 / 後処理 / 近軸の吸収 / モードの選択 / モードの電力 / スラブと曲げ損失 / 独立な基準解 / 境界の平均化 / Yee 格子 / 使用メモリ / スレッド並列) |
| `tools/` | Python 可視化 (`plot_ixz.py`)・CI 検証 (`check_activation.sh`, `check_taper_twist.py`)・収束検証 (`check_fullvector_he11.py`) |
| `docs/implementation-checklist.md` | 実装漏れ監査と対応状況の台帳 |

出力: `time_series_data.h5` (`/field/Efinal_*`, `/field/Ixz`, `/field/Iyz`,
`/field/frames`, `/trace/*`, `/modes/*`, `/metadata/*`) + `obpm.out` (FDTD 形式、
obpm_post の入力) + `activation_curve.csv` / `spectrum.csv` (掃引指定時)。

## 移植性の絶対規則 (Windows CI で実際に踏んだもの)

- **C99 VLA 禁止** (MSVC)。`malloc` + 明示インデックスで書く。
- 複素数は `CREALF` / `CIMAGF` マクロ経由 (MSVC では C ソースが
  `std::complex<float>` としてビルドされる)。`complex × double` の直接乗算禁止。
- libm は `MATH_LIB` 変数経由。C は C99、C++ は C++17。ソースは UTF-8。
- **macOS の AppleClang は OpenMP を同梱しない**。`CMakeLists.txt` が
  `brew --prefix libomp` から `OpenMP_C_FLAGS` 等を自動設定している
  (`if(APPLE ...)` ブロック)。消すと macOS で configure が通らなくなる。
  ビルド前に `brew install libomp hdf5 eigen` が必要。

## ハマりどころ

- **main が並行して進む**: 作業開始時と push 前に `git fetch origin main` で分岐確認。
- **obpm.out は既定で出力する**: FDTD 量の描画に必要なので、BPM の既定出力から消さない。
  無いとき (`-no-fdtd-out`)、`obpm_post` は `time_series_data.h5` から BPM の結果だけを描画する。
- **`obpm` は起動直後に自分自身を 1 回実行し直す** (Linux + GCC): `limit_omp_spin()` (`sol/utils.c`) が
  `GOMP_SPINCOUNT` を設定するため。libgomp の既定の待ち方のままだと、他のプログラムとコアを取り合ったときに 10 倍以上遅くなる。
  `main()` でこの呼び出しより前に、表示や書き込みなど 2 回実行されると困る処理を置かないこと。
- **BPM は FDTD の 3 次元配列を持たない**: `obpm` / `obpm_cuda` は `memalloc_bpm()` だけを呼び、`Ex`・`iEx`・`cEx_r` などは
  NULL のまま (near3d が NULL なら `setup_farfield()` と `writeout()` は全点 0 として扱う)。BPM 側から参照しない。
- **`I` マクロ**: `bpm_prototype.h` が虚数単位 `I` を定義。変数名に使わない。
- **BPM に時間軸は無い**: `time_series_data.h5` は OpenFDTD 由来の名前で
  `Ntime = 1` 固定。系列の独立変数は z で、ルート属性 `marching_axis = "z"` /
  `marching_axis_values = "/trace/z"` が宣言している (上流 BPM-Matlab の `P.z`
  と同じ規約)。z を時間軸に見せかける実装はしない。
- **励振キーワードは 2 系統**: `launch = mode <m> [coef...]` (重ね合わせ可) と
  `modes = <n> [excite]` (解析 + 基本モード励振)。併用時は **launch を優先**し
  `excite` は警告を出して無視する。
- **Dt/Tw は setup() が自動計算**: 「ユーザー指定か」の判定に `Dt != 0` は不可。
- **メッシュ配列**: `Xn/Yn/Zn` は節点 (N+1)、`Xc/Yc/Zc` はセル中心。
  セル幅は `(Xn[Nx]-Xn[0])/Nx` (括弧の位置に注意)。
- **OpenMP は C と CXX の両方をリンクする**: `OpenMP::OpenMP_C` だけだと
  `-fopenmp` が C++ ソースに渡らず、`bpm/FDBPMpropagator.c` の `#pragma omp for`
  が orphaned となって BPM 全体が直列実行になる (バナーは OpenMP と表示する)。
- **集約に寄与するループは `schedule(static)`**: dynamic だと部分和の項の集合が
  実行ごとに変わり結果が再現しない。集約もスレッド番号順に固定している。
- **並列 HDF5 は mpi.h を要求**: `WITH_MPI=ON` 時は CMake が `HDF5::HDF5` に
  `MPI::MPI_C` を伝播させる。壊すと obpm/obpm_post のビルドが落ちる。
- **MPI 版 (FDTD) の出力は分割に依らない**: HDF5 は全ランクの集団書き込み、`obpm.out` は `comm_near3d` で
  rank 0 に集める。各セルは担当ランクだけが 1 回書く (袖の値で隣を上書きしない)。変更後は
  `python3 tools/check_mpi_ranks.py --bin <obpm_mpi>` で 1 ランクとの一致を確認する (CI の build-mpi でも実行)。
- **CI 全ジョブが数秒で failure ならコードではない**: private リポジトリの
  Actions 無料枠枯渇 (`runner_id: 0`・ログ 404 が症状)。`Ping` ワークフローの
  手動実行で切り分け可能。

## コード規約

- 既存ファイルのインデント流儀に合わせる (sol/ · cuda/ はタブ、bpm/ は 4 空白)。
- コメントは日本語で可 (既存に合わせる)。
- コミットメッセージは日本語、末尾に検証内容 (何をどう確認したか) を書く。

## 作業の進め方

- 実装漏れ対応は `docs/implementation-checklist.md` を起点にし、対応後は
  同ファイルの状態 (✅/現状/検証内容) を更新する。
- GPU 実機は CI の開発環境にないため、CUDA 変更は「CUDA 12.0 でのコンパイル検証」と
  `python3 tools/cuda_emu/run.py` (CPU 上の模擬実行と CPU 版との数値比較) まで。
  伝搬の式を変えたら、独立な基準解とも比べる (`python3 tests/check_reference.py --bin <作業ディレクトリ>/obpm_emu`。CI でも実行)。
  `CASES` を足したら、丸めの違う CPU 版 (`-march=native` でビルドした obpm) とも `run.py --obpm <パス>` で比べる
  (真の値が 0 の量は、手元では差 0 でも CI の計算機で不合格になる)。
  その旨をコミット/チェックリストに明記する (2026-08-21 に Windows + CUDA 13.1 +
  RTX 3060 で `obpm_cuda` の実行を確認した実績はあるが、CI では通らない)。
- 規約の詳細は `.claude/rules/` にある (physics-validation / keyword-wiring /
  bpm-physics / cuda / testing / portability)。本ファイルは同内容の要約である。
