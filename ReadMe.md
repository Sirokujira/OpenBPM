# OpenBPM

OpenFDTD のコード構造（入力データ・メッシュ・材料・後処理）を元にした
ビーム伝搬法 (BPM) ソルバーです。伝搬カーネルは BPM-MATLAB の
FDBPM (Douglas-Gunn ADI 法) を移植しています。

## 処理部の構成

| ディレクトリ | 役割 |
|---|---|
| `src/sol_Main.cpp` | ソルバー `obpm` のエントリ。入力読込 → `solve_bpm()` → `outputChars()`/`writeout()` |
| `sol/solve_bpm.cpp` | BPM 処理本体: 複素屈折率分布の構築、ガウシアンビーム励振、Douglas-Gunn ADI 伝搬、端部吸収体、HDF5 出力 (`/field`, `/metadata`) |
| `bpm/FDBPMpropagator.c(u)` | 近軸スカラー BPM の伝搬カーネル (BPM-MATLAB 移植、CPU/CUDA) |
| `bpm/wabpm.cpp` / `bpm/wabpm.cu` | 広角 (Pade(1,1)) / 半ベクトル BPM の一般化 ADI エンジン (倍精度、CPU/CUDA) |
| `sol/` (その他) | OpenFDTD 由来の入力パーサ (`input_data.c`)・メッシュ・材料・出力群 |
| `post/` | ポストプロセッサ `obpm_post` (ev2/ev3、収束・波形プロット)。※下記の既知事項参照 |
| `include/bpm/` | BPM 共有ヘッダ (`bpm_prototype.h` のプラットフォーム別 complex マクロ等) |

> ℹ **既知事項**:
> - `obpm_post` は OpenFDTD 由来の FDTD 量の描画 (obpm.out ベース) に加え、
>   BPM が `time_series_data.h5` に書く伝搬マップ (`/field/Ixz`, `/field/Iyz`)・
>   最終電界 (`Efinal_*`)・伝搬スナップショット (`frames`、等間隔に最大 6 枚)・
>   **z 伝搬に沿ったスカラー推移 (`/trace`) の折れ線グラフ**の可視化にも
>   対応しています (`post/postbpm.c`)。`/trace` はパワー・ピーク強度・
>   ビーム幅・重心・モード結合率を 1 量ずつページに分けて描きます
>   (単位の異なる量を同じ縦軸に混ぜないため)。等高線は縦横それぞれ 250 セルまでに
>   平均して描きます (`bpm_ixz.csv` は全点)。
>   モード形状 (`/modes`) の表示や GIF アニメーションは
>   `tools/plot_ixz.py` を使うか、HDF5 を Python (h5py) で直接読んでください。
>   GUI (OpenFDTD-X) の H5 ビューアからも参照できます。
> - obpm.out (FDTD 形式、BPM ではほぼゼロの大容量バイナリ) が不要な場合は
>   ソルバーに `-no-fdtd-out` を付けるとスキップできます
>   (その場合 `obpm_post` は `time_series_data.h5` から BPM の結果だけを描画します)。
>   ファイルの大きさは全セル数と `frequency2` の点数に比例します (100 万セル・1 点で約 50 MB)。
>   長い伝搬や `wlsweep` では付けることを勧めます。計算結果は変わりません。
> - BPM の使用メモリは断面の大きさと記録量 (`frames` など) で決まり、z の段数や波長数にはほとんど依りません。
> - BPM ソルバーで無効な入力キーワード (`planewave`/`point`/`load`/`rfeed`/
>   `abc = 1`/`pbc`) は実行時に warning を表示して無視します。
>   波長掃引は `wlsweep = 1` で有効 (省略時は `frequency2` の先頭周波数のみ使用)。
>   分散性材料 (type 2) は各波長の複素屈折率で計算します。

## ビルド

必要パッケージ: CMake (>=3.18), C/C++ コンパイラ, Eigen3, HDF5, OpenMP

```sh
# Ubuntu / Debian
sudo apt install cmake g++ libhdf5-dev libeigen3-dev

# macOS (AppleClang は OpenMP を同梱しないため libomp が必須)
brew install libomp hdf5 eigen
```

```sh
cmake -S . -B build
cmake --build build -j
```

実行ファイルは `bin/` に出力されます (`obpm`, `obpm_post`)。

> **ビルドタイプ**: `CMAKE_BUILD_TYPE` を指定しない場合は **Release**
> (最適化あり) を既定にします。以前は未指定だと GCC/Clang が `-O0` で
> コンパイルするため、同じソースでも 2.4〜2.7 倍遅いバイナリになっていました
> (実測: fiber 0.76 → 0.28 秒、slab_polarization 51.5 → 21.1 秒。
> 数値は `-O0` と Release でビット一致するので純粋な速度差)。
> デバッグビルドは `-DCMAKE_BUILD_TYPE=Debug` を明示してください。

> **並列実行について**: BPM の伝搬は OpenMP で並列化されています
> (4 コアでの実測: 近軸 1.9 倍、広角 2.4 倍、半ベクトル 2.3 倍)。
> 同一スレッド数なら結果はビット単位で再現しますが、スレッド数が変わると
> 電力集約の部分和の個数が変わるため最終桁が動きます
> (`output power` の 7 桁はスレッド数に依らず不変)。
>
> 複数の計算を同時に実行する場合は、`-n` の合計をコア数以下にすると最も効率が良くなります。
> Linux (GCC) 版は、合計がコア数を超えても極端に遅くならないように、スレッドの待ち合わせで CPU を使い続ける時間を
> 短くして動きます (環境変数 `GOMP_SPINCOUNT` / `OMP_WAIT_POLICY` を指定した場合はその値を使います)。
> MPI 版ではこの設定を行わないので、ランク数 × スレッド数がコア数を超えるときは `OMP_WAIT_POLICY=passive` を指定してください。

> macOS では CMake が Homebrew の `libomp` を自動検出します
> (`brew --prefix libomp`)。Homebrew を使っていない場合や別の場所に
> インストールしている場合は、OpenMP のパスを明示指定してください:
>
> ```sh
> OMP=/path/to/libomp
> cmake -S . -B build \
>   -DOpenMP_C_FLAGS="-Xclang -fopenmp -I${OMP}/include" \
>   -DOpenMP_C_LIB_NAMES=omp \
>   -DOpenMP_CXX_FLAGS="-Xclang -fopenmp -I${OMP}/include" \
>   -DOpenMP_CXX_LIB_NAMES=omp \
>   -DOpenMP_omp_LIBRARY="${OMP}/lib/libomp.dylib"
> ```

- CUDA 版: `-DWITH_CUDA=ON` (要 CUDA Toolkit)
  - `obpm_cuda` は CPU 版と同じ BPM 機能 (beam/refindex/導電率吸収/メッシュ警告/bend/
    beamtilt、広角 `wideangle`・半ベクトル `polarization` を含む) に対応しています。
    スカラー近軸は `bpm/FDBPMpropagator.cu`、広角/半ベクトルは `bpm/wabpm.cu` を使用します。
  - `tpa` / `powersweep` (ONN 光活性化関数) も CUDA 版に実装済みです
    (両伝搬パスの TPA カーネル・物理スケーリング・A_eff 算出・掃引ループ・
    `activation_curve.csv` 出力)。ただし **GPU 実機での実行検証は未実施**のため、
    実行時に「実機未検証」の note を表示します。精度が要る用途では CPU 版
    (`obpm`) と突き合わせてください。
  - `pml` (PML 吸収境界) も CUDA 版に実装済みです (近軸・拡張の両カーネルで
    面ごとの伸長係数を使用)。こちらも **GPU 実機での実行検証は未実施**です。
  - `wlsweep` (波長掃引) も CUDA 版に実装済みです。波長ごとに 1 波長分の計算全体
    (屈折率・係数・励振・伝搬) をやり直すため、最終波長の結果は単独実行と同じになり、
    `spectrum.csv` も CPU 版と同じ形式で出力します。**GPU 実機での実行検証は未実施**で、
    実行時に「実機未検証」の note を表示します。
  - `polarization = full` (完全ベクトル BPM)・`wideangle = 2` (分離しない広角)・`evdamp` も
    CUDA 版に実装済みです。**GPU 実機での実行検証は未実施**で、実行時に note を表示します。
  - ビルドは CUDA 12.0 で確認済みです (GPU 実機での実行検証は未実施)。
  - GPU が無い環境では **`python3 tools/cuda_emu/run.py`** で、CUDA 版のコードを CPU 上で
    模擬実行して CPU 版と数値を比較できます (Linux + gcc、CUDA Toolkit 不要)。式・添字・転送の
    誤りは分かりますが、スレッド間の競合や実機の丸め・性能は分からないので、実機での確認の
    代わりにはなりません。
- MPI 版: `-DWITH_MPI=ON` (要 MPI + 並列 HDF5。例: `libopenmpi-dev libhdf5-openmpi-dev`)
  - `obpm_mpi` は OpenFDTD 由来の **FDTD 時間領域ソルバー (BPM ではない)**。
    `mpirun -np <N> ./bin/obpm_mpi <input>.ofd` で実行します (`-p <Npx> <Npy> <Npz>` で分割を指定)。
    結果は分割の仕方に依りません (`tools/check_mpi_ranks.py` で 1 ランクとの一致を検証)。
  - **BPM は MPI 未対応**です。BPM の並列化は OpenMP (CPU 版 `obpm`) または
    CUDA 版 `obpm_cuda` を使用してください (BPM の ADI は z 方向に逐次のため、
    MPI 領域分割は転置通信が必要で費用対効果が低い)。

## 可視化

出力 HDF5 を PNG / GIF に変換する後処理スクリプトを用意しています
(要 h5py, numpy, matplotlib):

```sh
python3 tools/plot_ixz.py time_series_data.h5 [--db] [--prefix out] [--fps 15]
```

- `*_ixz.png`, `*_iyz.png` : 伝搬マップ `/field/Ixz`, `/field/Iyz` のヒートマップ
- `*_final.png` : 最終電界 `|E(x,y)|^2` と屈折率分布
- `*_final_xy.png` : 最終電界の Ex / Ey 成分 (`polarization = full` の場合のみ)
- `*_trace.png` : z ごとのスカラー推移 (`/trace` : 断面パワー・ピーク強度・重心・ビーム幅)。断面パワーは
  入射電力 (`/metadata/power_in`) に対する比
- `*_modal_power.png` : 各導波モードが運ぶ電力の z 推移 (`/trace/modal_power`)
- `*_overlap.png` : 各導波モードとの重なり η_m の z 推移 (`/trace/overlap`。
  入力に `modes = <nModes>` を指定した場合のみ)
- `*_modes.png` : 導波モード形状と neff (入力に `modes = <nModes>` を指定して
  `/modes` を出力した場合のみ)
- `*_prop.gif` : `|E(x,y)|^2` の伝搬アニメーション (入力に `frames = <interval>` を
  指定して `/field/frames` を記録した場合のみ)。`--db` の 0 dB は全フレームの最大値
- `*_phase.gif` : 位相 `arg(E)` の伝搬アニメーション (`frames = <interval> complex` で
  `/field/frames_r`, `/field/frames_i` を記録した場合のみ)

## モード解析

`bpm/vmodes.cpp` のモードソルバ (部分空間法の一種のブロック Davidson 法。演算子の疎行列を直接分解したものを前処理に使う) で、実効屈折率の降順に導波モードを
求めます。スカラー・半ベクトル・完全ベクトルで共通で、`modes` と `launch = mode` のどちらも同じソルバを使います。

- **導波モードの条件**は `n_clad < neff` です。`n_clad` は領域の端の屈折率で、向かい合う 2 辺では大きい方
  (基板と空気なら基板)、x 方向と y 方向では小さい方を取ります。次の構造ではこの条件だけでは判定できません。
  - スラブ層が左右の端まで続くリブ導波路: スラブ層へ漏れるモードも含まれます
  - 高屈折率の基板 (SOI の Si 基板など) まで領域に入れた構造: 基板へ漏れるとみなすので 0 本になります。
    基板を領域に入れず、間のクラッドまでにしてください
- 収束しなかった導波モードがあるときは警告を出します。警告が無ければ、足りない分はカットオフです。
- 計算時間とメモリの目安 (SMF、2 本) : スカラーの 600 × 600 で約 15 秒・1.4 GB、完全ベクトルの 400 × 400 で約 1 分・2 GB。
- 高屈折率差の構造 (完全ベクトル) を格子で階段状に表すと、導波モードではない解が 2 種類現れることがあります。
  どちらも返さず、除いた数をログに出します。格子を細かくしても無くなりません。
  - 導波域の複素数の固有値
  - 角に集中した見かけの状態。neff が最大の屈折率 (金属があれば表面波の上限) を超えるので区別できます
- 空気中の Si のように屈折率差の大きい構造で、境界が曲面や斜めのときは、`full` の neff は階段の影響を受け、
  格子を細かくしても正確になるとは限りません (直径 0.5 um の Si の円柱では、厳密値 2.754 に対して格子 20 nm で 2.742、
  12.5 nm で 2.616)。境界が x, y 軸に平行な構造では起きません。
  `smooth = 8` を付けると見かけの状態と格子ごとのばらつきは無くなりますが、2.78 〜 2.82 になり、約 2% の誤差が残ります。
  `yee = 1` も付けると、厳密解 2.754 との差は 0.04% 以下になります (`smooth` と `yee` の併用を推奨)。
- 縮退したモードは向きを揃えて返します。完全ベクトルは x 偏波・y 偏波の順、スカラーの LP11 などは
  x 軸の上に強い順 (x 方向に 2 つの山が並ぶものが先) です。
- 入力キーワード **`modes = <nModes> [excite]`** で `obpm` / `obpm_cuda` から実行できます
  (CUDA 版もホスト側で同一の解析を実行)。結果は obpm.log (`mode <i> : neff = ...`) と
  HDF5 (`/modes/mode<i>` : Ny×Nx 実数場、`/modes/neff`) に出力されます。
  解析は入力断面 (z 始端) の屈折率分布に対して行い、曲げ (bend) は反映しません。
  `polarization = x / y / full` では半ベクトル / 完全ベクトルの演算子で解析します。
- `excite` を付けると入射ビームがガウシアンではなく数値的に厳密な基本モードに
  置き換わります (モード整合励振)。サンプル `data/sample/fiber_modes.ofd` では
  LP01 の neff = 1.447140 (分散方程式の厳密解 1.447167、差 2.7e-5) で、電力保存が
  T = 0.99999 (ガウシアン励振では 0.99987) に向上します。
- `modes` 指定時は伝搬中の**モード結合率** η_m(z) も `/trace/overlap` に記録されます。
  「基本モードにどれだけパワーが残っているか」を z の関数として GUI 表示できます
  (`tools/plot_ixz.py` の `*_overlap.png`)。`fiber_modes.ofd` では
  `excite` 指定時 η_1 ≈ 0.9997、ガウシアン励振では η_1 ≈ 0.9944 となります。
- η_m = |<φ_m, E>|² / (|φ_m|² |E|²) は、モードが互いに直交するスカラーでは**パワーの占有率**です
  (Σ η_m < 1 の残りが放射)。`polarization = x / y / full` のモードは厳密には直交しないため、近似になります
  (正確な値は `/trace/modal_power`)。
  1.6 × 0.4 µm のコアで単独のモードを励振したとき、別のモードに現れる η の最大値は次のとおりです (実測)。

  | コア / クラッド | `x` / `y` | `full` |
  |---|---|---|
  | SiN / SiO2 | 0.0001 未満 | 0.0001 未満 |
  | Si / SiO2 | 0.02 | 0.22 (Σ η_m = 1.3) |
  | Si / 空気 | 0.02 | 0.26 (Σ η_m = 1.4)。格子によっては 1 に近い組も現れます |

- `include/bpm/allset.hpp` の `findModes()` (BPM-MATLAB 互換 API) も同じソルバを
  使用します。

## テスト

解析解と比較する単体テストを `tests/` に用意しています。

```sh
pip install h5py numpy   # 結合テスト (mode_beat / wlsweep) が HDF5 を読むため
cmake -S . -B build -DWITH_TESTS=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

| テスト | 検証項目 |
|---|---|
| `test_wabpm` | 自由空間ガウシアン回折 `w(z)=w0*sqrt(1+(z/zR)^2)` (近軸/広角)、エネルギー保存、吸収減衰 `exp(-2*k0*n''*z)`、曲げ偏向 `<x>=z^2/(2*RoC)`、半ベクトル差分の一様媒質整合 |
| `test_modes` | ステップインデックスファイバ LP01/LP11 の実効屈折率 (分散方程式の厳密解と比較)、モード直交性 |
| `test_allset` | `findModes` / `modeSuperposition` / `offsetField` / `tiltField` (P_Struct API) |
| `test_fdbpm` | スカラー近軸カーネル (既定経路, `bpm/FDBPMpropagator.c`) の自由空間回折 `w(z)`、エネルギー保存、一様吸収 `exp(-2*k0*n''*z)`、ビーム中心保持 |
| `test_pml` | PML 吸収境界の後方互換 (伸長なしでビット一致)・境界反射 (壁なし参照との比較)・反射率の理論式 `R0^(2 sin(theta))` |
| `test_fullvec` | 完全ベクトル BPM エンジン (`wabpm_fv_*`、ソルバーでは `polarization = full`)。一様媒質でスカラーにビット一致、高コントラストファイバ (1.45/空気) の HE11 実効屈折率をベクトル厳密解と比較 (誤差 2.7e-3、スカラー LP01 との差 0.049 = 偏波補正を 97% 再現)、交差偏波 Ey の電力比を厳密場と比較 (+0.9%)、x/y 縮退、モード伝搬の整合。格子収束は `tools/check_fullvector_he11.py` |
| `mode_beat_solver` / `_check` | 多モード重ね合わせ励振の結合テスト。`data/fiber_mode_superposition.ofd` を実行し、伝搬マップの重心軌跡から求めたモードビート長を理論値 `lambda/\|neff0-neff1\|` と比較 (実測 5710um / 理論 5762um, 誤差 0.9%)。電力保存も検査 (`tests/check_modes_beat.py`) |
| `wlsweep_check` | 波長掃引の結合テスト。`data/spectrum_sweep.ofd` の掃引結果が、最終波長を単独指定した実行と**完全一致**することを確認 (波長ごとの再設定に取りこぼしが無いことの検証)。`spectrum.csv` の点数・`lambda*f = c` も検査 (`tests/check_wlsweep.py`) |
| `onn_activation_solver` / `_check` | ONN 光活性化関数の結合テスト。`data/sample/onn_activation.ofd` を実行し、`activation_curve.csv` を解析解 `T = 1/(1 + beta*(P_in/A_eff)*L)` と比較 (相対 7% 以内)。単調非増加・飽和・`P_out <= P_in` も検査 (`tests/check_activation.py`、CI の 3 OS でも同一スクリプトを使用) |
| `nonuniform_mesh_check` | 不均一メッシュの等間隔への置き直し (neff と透過率を解析解と比較) |
| `excite_angle_check` | 完全ベクトルのモード励振で、縮退した 2 偏波を偏波角どおりに合成すること |
| `dispersive_check` | 分散性材料の透過率と neff を解析解と比較 |
| `symmetry_check` | 対称境界の半領域の計算が全領域と一致すること、TPA の領域がテーパに追従すること |
| `input_check` | 入力の書き間違いがエラーか警告になること |
| `post_check` | `obpm_post` の電力比・ページ・縦横比と、`obpm.out` が無い / 壊れている場合の扱い (`tests/check_post.py`) |
| `memory_check` | 使用メモリが z の段数に比例して増えないこと (`tests/check_memory.py`) |
| `mode_select_check` | モードの選択 (`tests/check_mode_select.py`)。近接した組のある多モード導波路と金属に接する導波路で、本数・順番・neff が差分演算子の固有値と一致すること。3 × 3 のコアの列・リング形のコア・金属の表面波でも見落としが無いこと。Si 細線・円形コア・離れた 2 コア・対称境界で偏波角どおりに励振されること、斜めの細線で実際の角度を警告すること、環状の 8 コアと 5 × 5 のコアの列、階段状の角の見かけの状態の除外、基板付きの細線のカットオフ、LP11 の向き |
| `slab_check` | x か y が 1 セルの 2 次元計算 (`tests/check_slab.py`)。モードの neff と分散方程式の厳密解、1 セルの幅に依らないこと、曲げの放射損失と等角写像の固有値、斜め入射の反射率と Fresnel の式、高コントラストの電力 |
| `reference_check` | 伝搬の全経路 (`tests/check_reference.py`)。式の定義から独立に書いた密行列の基準解と、無作為に作った 143 件の複素電界・屈折率・途中の断面の出力・モードの neff が 1e-5 (吸収体を使う入力は 3e-5) で一致すること |
| `modal_power_check` | 各モードが運ぶ電力 (`tests/check_modal_power.py`)。放射や直交しないモードが混ざっても z に依らないこと、重ね合わせの電力比 |
| `smooth_check` | 境界のセルの平均化 (`tests/check_smooth.py`)。円形の細線の HE11・SMF の LP01・平板の TE0 / TM0 の neff が厳密解に近づくこと、断面積と損失・TPA 係数の面積平均、z で変わる形状、TPA の透過率が z の刻みに依らず厳密解に合うこと。格子線に載った構造と金属では結果が変わらないこと |
| `yee_check` | 完全ベクトルの Yee 格子 (`tests/check_yee.py`)。シリコン細線の HE11 の厳密解、モードの伝搬、対称境界と全領域の一致、ガウシアンの電力、弱い屈折率差での従来の格子との一致 (テーパ・曲げ・PML・広角・TPA)。省略時と結果が変わらないこと |
| `absorption_check` | 近軸の吸収と電力 (`tests/check_absorption.py`)。弱い吸収 (1 ステップ 5e-9) と強い吸収 (1 ステップで exp(-130)) の減衰が理論どおりで、mm 級の領域や金属を含む領域でも値が有限なこと。Si 細線相当のスラブのモード損失が差分演算子の固有値と 0.5% 以内で一致すること。`pml` を使う長い伝搬で電力に丸めが溜まらないこと |
| `threads_check` | スレッド数を変えても結果が変わらないこと、`-n` で指定した数のスレッドで動くこと、待ち合わせで CPU を占有し続けない設定で動くこと (`tests/check_threads.py`) |

## 実行

入力データは OpenFDTD 形式です。1 行目のプログラム名は
`OpenBPM` / `OpenFDTD` / `OpenTHFD` のいずれでも受け付けます
(OpenFDTD-X (GUI) が書き出す `.ofd` は `OpenFDTD` ヘッダです)。
それ以外の名前だった場合は、実際に読んだ名前を添えて

```
*** not OpenBPM data : 1st line = "..." (expected OpenBPM / OpenFDTD / OpenTHFD)
```

と表示して終了します。

BPM を適用したサンプル (波長 1.55um):

| ファイル | 内容 |
|---|---|
| `data/fiber.ofd` | 光ファイバ (SMF-28 相当, コア半径 4.1um, V=2.26 シングルモード)。LP01 モードの閉じ込め (Marcuse 近似 w=4.7um と比較可能) |
| `data/fiber_offset.ofd` | 光ファイバへの軸ずれ入射 (2um オフセット)。コア中心への引き込みと結合損失 |
| `data/spectrum_sweep.ofd` | 波長掃引 (`wlsweep = 1`、1.50-1.60um の 5 点)。`spectrum.csv` に透過率スペクトルを出力 |
| `data/fiber_mode.ofd` | SMF の基本モード励振 (`launch = mode 0`)。モード解析で求めた LP01 を初期界にし、ガウシアン励振より放射損の少ない定常伝搬 |
| `data/fiber_mode_superposition.ofd` | MMF の LP01+LP11 重ね合わせ励振 (`launch = mode 0 1`)。モードビート (実測周期 5710um / 理論 λ/Δneff = 5762um) |
| `data/fiber_mmf.ofd` | マルチモードファイバ (コア径 50um, NA=0.2, V=20.3)。オフセット励振によるコア内反射と閉じ込め |
| `data/fiber_splice.ofd` | コア径不整合の融着接続 (4.1um -> 2.0um)。接続点でのモード変換と放射 (理論 T=0.83) |
| `data/fiber_gap.ofd` | コネクタ間隙 (40um)。間隙での回折とファイバ再入射時の LP01 再整定 |
| `data/fiber_coupler.ofd` | 2 コア方向性結合器 (コア間ギャップ 2um)。エバネッセント結合による電力移行 (62% @ 500um) |
| `data/fiber_attenuator.ofd` | 減衰ファイバ (コアに sigma=13.3 S/m)。コア閉じ込め率を考慮した実効減衰 (0.578 @ 200um, 理論 ~0.57) |
| `data/fiber_bend.ofd` | 曲げファイバ (RoC=2mm, 等価屈折率法)。モードの外側シフトと放射漏れ |
| `data/fiber_gi_mmf.ofd` | GI 型マルチモードファイバ (放物分布の 8 層近似)。自己集束のピッチが理論値と一致 (実測 1150um / 理論 1145um) |
| `data/fiber_taper.ofd` | テーパファイバ (コア半径 4.1 -> 2.0um を階段近似)。断熱モード変換 (P/P0=0.998, 急峻接続との対比) |
| `data/tilt_wideangle.ofd` | 広角 BPM (Pade(1,1))。20 度チルトビームの横変位が厳密値 z*tan(20)=21.8um へ収束 (近軸は z*sin(20)=20.5um で頭打ち) |
| `data/sample/tilt_diagonal.ofd` | 分離しない広角 BPM (`wideangle = 2`)。方位 45 度へ 20 度傾けたビームの重心の傾きが厳密値 tan(20)/√2 = 0.25737 に合う (−0.7%。`wideangle = 1` は −3.6%、近軸は −6.6%) |
| `data/sample/nanowire_evdamp.ofd` | エバネッセント成分の減衰 (`evdamp`)。空気中のシリカ細線をガウシアンで励振。発散せず HE11 に落ち着き、出口の Ey 電力比 1.067e-2 / 厳密場 1.055e-2 (`evdamp` なしでは電力が約 240 倍に発散) |
| `data/sample/semivector_modes.ofd` | 半ベクトルのモード解析 (`polarization = x` + `modes`)。細長いコアの neff を外挿すると平板 TM0 の厳密解 1.348329 に +2.3e-4 で一致し、`excite` の overlap は 1.000000 |
| `data/sample/smooth_nanowire.ofd` | 境界のセルの平均化 (`smooth`)。SiO2 中の SiN の円形細線の HE11 の誤差が格子の幅に比例して減る (80 → 20 nm で 3.5e-3 → 7.6e-4。平均化なしでは不規則) |
| `data/sample/yee_si_nanowire.ofd` | 完全ベクトルの Yee 格子 (`yee = 1`)。空気中のシリコン細線の HE11 の neff 2.753347 (厳密解 2.754070)。基本モードを励振し、電力は一定 |
| `data/sample/fullvec_symmetry.ofd` | 完全ベクトル + 対称境界 (シリカ細線の HE11 を 1/4 領域で計算)。neff 1.179144・Ey 電力比 1.064e-2 とも全領域の `fullvec_nanowire.ofd` と一致 |
| `data/sample/vector_mode_beat.ofd` | 完全ベクトルの高次モード励振 (`launch = mode 0 2` = HE11 + TE01)。ビーム中心 y のビート周期 9.638um が neff からの理論値 9.637um と +0.01% で一致 (`tools/check_vector_mode_beat.py`) |
| `data/sample/vector_modes.ofd` | 完全ベクトルのモード解析。空気中のシリカ細線 (a=0.8um) の HE11 ×2 / TE01 / TM01 / HE21 ×2 を厳密解と +1.7e-3〜+4.1e-3 (階段近似の誤差、格子に対し収束) で再現 |
| `data/sample/fullvec_nanowire.ofd` | 完全ベクトル BPM (`polarization = full`)。空気中のシリカ細線 (n=1.45, a=0.5um) を HE11 型モードで励振。neff 1.179144 / ベクトル厳密解 1.176447 (スカラー LP01 は 1.225891)、交差偏波 Ey の電力比 1.064e-2 / 厳密場 1.055e-2 |
| `data/slab_polarization.ofd` | 半ベクトル BPM。高コントラストスラブ (n=2.0/1.0) の界面電界ジャンプ TE 0.875/解析0.876, TM 3.14/解析3.23 |
| `data/waveguide.ofd` | ステップインデックス導波路 (コア 4um 角 n=1.450 / クラッド n=1.444)。コアへのビーム閉じ込め |
| `data/freespace.ofd` | 均一媒質中のガウシアンビーム回折。解析解 w(z)=w0*sqrt(1+(z/zR)^2) と比較可能 |
| `data/lossy.ofd` | 導電率 sigma=100 S/m の吸収媒質。解析解 exp(-2*k0*n''*z) と比較可能 |

```sh
./bin/obpm data/waveguide.ofd
```

- 周波数 (`frequency2`) から波長を決定し、材料 (`material`/`geometry`) の
  比誘電率と導電率から複素屈折率分布 (実部=屈折率, 虚部=吸収) を構築して
  z 軸方向にビームを伝搬します。
- 結果は `time_series_data.h5` (HDF5) に出力されます
  (`/field/Efinal_r`, `/field/Efinal_i` : 最終電界、`/field/n_out_r` : 屈折率分布、
  `/field/Ixz` : 伝搬マップ |E(x, y=Ny/2, z)|^2 (Nz x Nx)、
  `/field/Iyz` : 伝搬マップ |E(x=Nx/2, y, z)|^2 (Nz x Ny)
  (対称境界を使う軸では Nx/2, Ny/2 の代わりに鏡像面に接するセル 0)、
  `/metadata/lambda`, `/metadata/n_0`, `/metadata/beam_w0` : BPM パラメータ、
  `/metadata/power_in` : 入射電力 (z 始端の断面パワー。`/trace/power` と同じ定義。`powersweep` では最終点)、
  `/metadata/mode_neff` : モード励振 (`launch = mode`) 時の実効屈折率 (`full` で 2 つのモードを合成したときは、電力の割合が大きい方。同じなら neff の大きい方)
  (ガウシアン励振では 0))。
  `polarization = full` (完全ベクトル) 指定時は `/field/Efinal_r`, `/field/Efinal_i` が
  Ex 成分になり、Ey 成分を `/field/Efinal_y_r`, `/field/Efinal_y_i` に追加で出力します。
  `/field/Ixz`・`/field/Iyz`・`/field/frames`・`/trace/*` の強度は |Ex|^2 + |Ey|^2 です
  (`frames = ... complex` の複素電界は Ex 成分)。

#### 系列データの独立変数は「時間」ではなく z

**BPM は定常 (単一周波数) 解法なので時間軸を持ちません。** 出力ファイル名
`time_series_data.h5` は OpenFDTD 由来の名残で、`/metadata/Ntime` は 1 固定、
`/metadata/time` も 1 点しかありません。FDTD の時間軸に相当する「行進 (marching)
軸」は **z (伝搬距離)** です。

この対応は上流の [BPM-Matlab](https://github.com/ankrh/BPM-Matlab) と同じ規約です
(BPM-Matlab も `P.z` / `P.xzSlice` / `P.modeOverlaps` のように z を独立変数として
保持し、`imagesc(P.z, P.x, abs(P.xzSlice).^2)` のように z 軸で描画します)。
RSoft BeamPROP もモニタ値を Z 軸に対して表示します。z を時間軸に見せかける
実装は行いません。

読み手が推測せずに済むよう、HDF5 側に軸の宣言を書き出しています:

| 属性の場所 | 属性 | 値 |
|---|---|---|
| ルート `/` | `solver` | `OpenBPM (beam propagation method)` |
| ルート `/` | `domain` | `steady-state (single frequency, no time axis)` |
| ルート `/` | `marching_axis` | `z` |
| ルート `/` | `marching_axis_values` | `/trace/z` |
| ルート `/` | `marching_steps` | 伝搬ステップ数 |
| ルート `/` | `time_dependent` | `0` |
| `/trace` グループ | `axis` / `axis_values` / `npoints` | `z` / `/trace/z` / ステップ数 |
| `/field`・`/trace`・`/modes` の各データセット | `long_name` / `units` / `dims` / `coordinates` | 例: `z,x` と `/trace/z /metadata/Xc`。`tpa` / `powersweep` 使用時の `units` は電力 `W`、強度 `W/m^2`、界 `sqrt(W)/m`、それ以外は `arb. unit` |

GUI や汎用ビューアは `marching_axis` と `marching_axis_values` を見れば、
`Ntime` を参照せずに横軸を決められます。

```python
import h5py
f = h5py.File("time_series_data.h5", "r")
print(f.attrs["marching_axis"])          # b'z'
zpath = f.attrs["marching_axis_values"]  # b'/trace/z'
z = f[zpath.decode()][:]                 # 横軸 [m]
p = f["/trace/power"][:]                 # 縦軸
print(f["/trace/power"].attrs["units"])  # b'arb. unit'
```

#### 伝搬に沿った系列データ (`/trace`) — GUI 表示用

z ステップごとの断面統計量を 1 次元配列 (長さ = 伝搬ステップ数) で出力します。
画面側でそのままグラフ表示できます (`tools/plot_ixz.py` の `*_trace.png` も参照)。

| データセット | 内容 |
|---|---|
| `/trace/z` | 断面位置 z [m] (t 番目のステップ実行後) |
| `/trace/power` | 断面の総パワー ∫∫\|E\|^2 dA (`tpa`/`powersweep` 使用時は [W])。先頭は第 1 ステップ後の値で、入射電力は `/metadata/power_in`。`obpm_post` の `P(end)/P(in)` はこの 2 つの比 |
| `/trace/peak` | \|E\|^2 の最大値 |
| `/trace/centroid_x`, `/trace/centroid_y` | 強度重心 [m] |
| `/trace/width_x`, `/trace/width_y` | 強度の 2 次モーメント幅 2σ [m] |
| `/trace/overlap` | 各導波モードとの重なり積分 η_m(z) (nModes x Nz)。`modes = <n>` 指定時のみ。スカラーではパワーの占有率に等しい |
| `/trace/modal_power` | 各導波モードが運ぶ電力 (nModes x Nz、単位は `/trace/power` と同じ)。`modes = <n>` 指定時のみ |

`/trace/overlap` は η_m = \|<φ_m, E>\|^2 / (\|\|φ_m\|\|^2 \|\|E\|\|^2) で、
モード順序は `/modes/neff` と同じ (実効屈折率の降順)。直線導波路では各 η_m は
z によらずほぼ一定になり、テーパ/ツイスト/曲げではモード間の変換が推移として現れます。
スカラーでは 1 − Σ_m η_m が放射モード (非導波成分) のぶんです。`polarization = x | y | full` では
モードが厳密には直交しないため目安になります (数値は「モード解析」の節を参照)。

`/trace/modal_power` は、モードが直交しない `polarization = x | y | full` でも、他のモードと放射の成分を除いた
電力です (演算子の左固有ベクトルで振幅を求める)。無損失で z に一様な導波路では一定になるので、
**高屈折率差の結合率や透過率はこちらで読みます**。例: SiO2 で囲んだ 500 × 220 nm の
シリコン細線にガウシアンを y 偏波で入れると、`overlap` は z によって 0.82 〜 0.93 と振れますが、
`modal_power` の変化は 1e-8 以下です。値は \|E\|^2 の面積分なので、同じモードの 2 つの z を比べるのに使います。
違うモードの間や入射ガウシアンとの比は、屈折率差が大きいと電力の比からずれ、1 を超えることもあります。
モードは入力断面を実部だけで解いたものなので、テーパ・ツイスト・曲げ・損失のある構造では近似です。
スカラーでは `overlap` × `power` に等しくなります。

`/trace/power` は \|E\|^2 の面積分です。スカラーと低コントラストの構造では電力に比例しますが、
`polarization = x | y | full` で屈折率差が大きい構造では、放射や複数のモードが混ざると損失が
無くても増減します (例: x 偏波のスラブで保存するのは ∫∫n^2\|E\|^2 dA。
`data/slab_polarization.ofd` では \|E\|^2 が最大 1.46 倍に振れても、n^2\|E\|^2 は 0.2% 以内で一定)。

座標軸は `/metadata/Xc`, `Yc`, `Zc` (セル中心) と `Xn`, `Yn`, `Zn` (節点) を使用できます。
`frames` を記録した場合は各フレームの z 位置が `/field/frames_z` (nframes) に
出力されるため、`frame_interval` と `grid_dz` から計算し直す必要はありません。
`/trace` と `/field/Iyz` は常に出力され、CPU 版・CUDA 版で同一内容です
(CUDA 版はデバイス上で集計するため転送コストは断面 1 行/列ぶんに収まります)。

### BPM 用キーワード (OpenFDTD 形式の拡張)

| キーワード | 形式 | 意味 |
|---|---|---|
| `beam` | `beam = <w0[m]> [<x0[m]> <y0[m]>]` | 入射ガウシアンビームのウェスト (1/e^2 強度半径) と中心。`beam` 省略時のウェストは横方向の領域幅の短い方の 1/4。中心省略時は `feed` に書いた座標。`symmetry` 使用時の領域幅は、鏡像を含む全幅で数える |
| `refindex` | `refindex = <n0>` | BPM の参照屈折率。省略時は領域中心の材料から自動取得 |
| `bend` | `bend = <RoC[m]> [<dir[deg]> [<rho_e>]]` | 曲げ半径 (等価屈折率法 n_eq = n*exp(x/RoC))。dir は曲げ方向 (0 = +x)、rho_e は弾性光学係数。省略時は直線 |
| `polarization` | `polarization = <scalar\|x\|y>` / `polarization = full [<角度[deg]>]` | 半ベクトル BPM の偏波方向。x/y 指定時は偏波方向の界面で D 法線成分連続 (Stern 差分) を反映。省略時はスカラー。`full` は**完全ベクトル BPM** (Ex/Ey を交差項 Pxy/Pyx で結合。入射は偏波角 (-360 〜 360) で Ex = cos, Ey = sin に分配、既定 0 = x)。`launch = mode 0` 単独と併用すると完全ベクトルの基本モード (HE11 型) で励振する (高次モード・重ね合わせも完全ベクトルのモードを使う。番号は `launch` の行を参照)。`symmetry` との併用は偏波角 0 / 90 度だけ (それ以外は入力エラー)。空気クラッド級の高コントラスト 2D 構造では、ガウシアン励振で偽の成長モードが出るため `evdamp` を併用する。CUDA 版も対応 (実機未検証) |
| `wideangle` | `wideangle = <0\|1\|2>` | 広角 BPM (Pade(1,1))。`1` は屈折率項を演算子内部に含めた一般化 ADI で伝搬 (高速だが、x/y を分離して解くため、x, y **両方向**に傾く波や導波モードの位相に dz に依らない誤差が残る)。`2` は**分離せずに反復法 (BiCGSTAB) で解く**ので、この誤差が無く、無損失スカラーの電力も厳密に保存する。計算時間は `1` の 10 倍程度、高コントラストではさらに増える。`1` のスカラー計算は、屈折率の比が大きいと無損失でも電力が増減し、dz を細かくしても直らない (比 1.25 で 3% 程度、2 以上で数 % 〜 4.6 倍)。比が 1.2 を超えると警告を出すので、`2` を使う。`1` の半ベクトル・完全ベクトルは、シリコン / 空気のような大きい屈折率差では偽の成分が増え、`evdamp` も使えないので、`0` か `2` を使う。CUDA 版も対応 (実機未検証)。省略時は近軸 |
| `evdamp` | `evdamp = <beta>` | エバネッセント成分 (z 方向に伝搬しない成分) の減衰係数 (無次元、0〜1)。高コントラストの半ベクトル / 完全ベクトルで現れる**偽の成長モードを止める**。目安は半ベクトル `0.05`、完全ベクトル `0.1` (空気クラッドのシリカ細線。必要な強さは格子・dz にほぼ依らないが屈折率差で変わり、空気中のシリコン細線の完全ベクトルでは `yee = 1` と併用して `0.6`。`yee` なしでは dz が細かいと上限の 1 でも止まらない)。導波・小角成分の減衰は ((neff²−n0²)/n0²)² に比例して小さいので、`refindex` を neff の近くに取ること。`wideangle = 1` とは併用不可 (入力エラー。`0` か `2` を使う)。利得の無い構造で電力が異常に増えたときは、計算の最後に倍率を示して警告する。CUDA 版も対応 (実機未検証)。省略時 0 = 減衰なし (従来動作) |
| `smooth` | `smooth = <n>` | 境界のセルの平均化。セルを n × n 点 (0〜64、目安 8) に分け、比誘電率 (損失を含む) を面積で平均する。円形・斜めの境界の階段の影響と、境界が格子線に載らないときの寸法の誤差を減らす。誤差の例 (neff) : 格子線に載らない平板 (n = 1.7 / 1.444, 40 nm) で 5e-3 → 4e-4、SMF で 2.6e-5 → 6e-6。境界が格子線に載った構造では結果は変わらない。金属 (比誘電率の実部が 0 以下) や PEC を含むセルは平均せず中心の値を使う。`tpa` の β も同じセルで面積平均する。`ripfile` には効かない (警告)。Si / 空気の曲面の完全ベクトルでは、見かけの状態は消えるが neff に約 2% の誤差が残るので、`yee = 1` を併用する。CUDA 版も対応 (実機未検証)。省略時 0 = セル中心の材料 (従来動作) |
| `yee` | `yee = <0\|1>` | `polarization = full` の Ex と Ey を、半セルずらした位置 (それぞれ x, y に垂直な面の上。Yee 格子) に置いて計算する。屈折率差の大きい曲面で、伝搬・モード解析とも正確になる。空気中のシリコン細線 (直径 0.5 um) の HE11 の neff の誤差は、25 / 15 / 9 nm の格子で従来 +1.4 / +1.6 / +2.6 % に対し 0.04 % 以下 (`smooth` 併用)。出力 (`/field`・`/modes`・`/trace`) はセル中心の値に直す。`full` 以外と、x か y が 1 セルだけの入力では無効 (警告)。CUDA 版も対応 (実機未検証)。省略時 0 = Ex, Ey を同じ点に置く (従来動作) |
| `beamtilt` | `beamtilt = <tx[deg]> [<ty[deg]>]` | 入射ビームの傾き (横方向波数の位相ランプ)。`launch = mode` / `modes = ... excite` と併用した場合はモード界にも同じ位相ランプが適用される |
| `frames` | `frames = <interval> [complex]` | `|E(x,y)|^2` スナップショットの記録間隔 (z ステップ単位)。`/field/frames` (nframes x Ny x Nx) へ出力。`complex` 指定時は複素電界も `/field/frames_r`, `/field/frames_i` へ出力 (位相表示用、容量 3 倍)。省略時 (0) は記録なし |
| `taper` | `taper = <ratio>` | 出口での横方向スケール比 (入口 = 1)。屈折率分布を z に沿って相似縮小/拡大する (座標変換)。省略時 1 |
| `twist` | `twist = <rate[deg/m]>` | 導波路のツイスト率。屈折率分布を z に沿って回転させる。省略時 0 |
| `symmetry` | `symmetry = <x\|y\|xy> [sym\|anti]` | 対称境界。指定軸のメッシュ始端を鏡像面とし計算領域を 1/2〜1/4 に削減 (既定 sym)。**メッシュ・出力とも半領域**になる。`polarization = full` では sym / anti は入射偏波の成分 (0 度なら Ex、90 度なら Ey) の対称性で、もう一方の成分は逆になる。省略時は対称境界なし |
| `ripfile` | `ripfile = <path>` | 屈折率分布の直接入力 (geometry の代わりに使用)。`.csv` は 2D (Ny 行 x Nx 列の実数 n、z 不変。行数・列数が違えばエラー)、`.h5`/`.hdf5` はデータセット `/rip/n` (2D: Ny x Nx / 3D: Nz x Ny x Nx)。寸法はメッシュと厳密一致。相対パスは入力 .ofd のディレクトリ基準でも解決。TPA の β は従来どおり geometry の材料 ID から決まる。省略時は geometry から構築 (従来動作) |
| `pml` | `pml = <width[m]> [<R0>]` | 横方向境界の PML (複素座標伸長)。`width` = 層厚 [m] (4 辺の内側に確保)、`R0` = 目標往復振幅反射率 (既定 `1e-20`、かすめ入射 kx = k0·n0 基準で `sigma_max = -(m+1)ln(R0)/(2 k0 n0 W)`, m = 3)。指定時は従来の端部吸収体を無効化する。省略時は従来の吸収体 (後方互換) |
| `modes` | `modes = <nModes> [excite]` | 入力断面のモード解析。導波条件 (n_clad < neff、「モード解析」の節を参照) を満たすモードを neff 降順に求め、`/modes/mode<i>` と `/modes/neff` に出力。`excite` 指定で入射ビームを基本モードに置き換え (モード整合励振。モードが見つからなければ警告を出してガウシアンで励振する)。曲げ (`bend`) は反映しない。`polarization = x \| y` では伝搬と同じ**半ベクトルのモード**を求める。`polarization = full` と併用すると**完全ベクトルのモード** (HE / EH / TE / TM) を求め、Ex を `/modes/mode<i>`、Ey を `/modes/mode<i>_y` に出力する。縮退した 2 偏波は x 偏波・y 偏波の順に揃える。`excite` は `launch = mode 0` と同じく**偏波角の基本モード**を使う (`modes = 1` でも有効。番号の順では選ばない)。その偏波が導波しなければ、モード 1 で励振して警告する。省略時は解析なし |
| `launch` | `launch = <gauss\|mode [<m>[:<coef>] ...]>` | 励振方法。`mode` は先頭スライスの屈折率分布から導波モードを求めて励振する (引数省略時は基本モード 0)。複数指定すると**重ね合わせ**、`<m>:<coef>` で係数を与える (省略時 1、最大 8 モード)。入力電力は係数に依らず `feed` 電圧^2 に正規化される (この電力とログの `output power` は面積要素を掛けない Σ\|E\|^2 で、`/trace/power` はこれに dx dy を掛けた値。絶対値は格子に依るので、比で使う)ため係数は分岐比のみを決める。各モードの位相は、振幅が最大の点 (同じ高さの山が複数あるときは y、x の小さい側) が正の実数になるように揃える。`polarization = full` では番号は**完全ベクトルのモード**の neff 降順 (`/modes/mode<i>` の i − 1。円形コアなら 0, 1 = HE11 の x / y 偏波、続いて TE01 など) で、偏波角が効くのは `mode 0` 単独のときだけ (それ以外で指定すると warning)。`mode 0` 単独では番号でなく**偏波角の基本モード**を選ぶ (Si 細線の y 偏波のように 2 番目以降のモードになることもある)。0 / 90 度以外では x, y 両偏波の基本モードを cos, sin で合成するので、縮退の無い構造では伝搬とともに偏波が変わる (使った 2 本の neff・電力の割合・うなりの長さをログに出す)。コアの形が x, y 軸について対称でないときも、固有モードの組み合わせで指定した角度に合わせる。`symmetry` を使うときは混ぜずに固有モードを 1 つ選ぶ (`anti` の面があると LP11 に当たる TE01 / TM01 / HE21 のうち neff が最大のもの)。斜めの細線のように導波モードの偏波が 1 方向だけの構造では、そのモードを励振し、指定と 5 度を超えて違えば実際の角度を警告する (ログの `polarization angle` も実際の角度)。片方の偏波が導波しない構造では、導波する方だけを励振して警告する。モードが見つからない場合はガウシアンへフォールバック。省略時は `gauss` |
| `wlsweep` | `wlsweep = <0\|1>` | 波長掃引。`frequency2` の全点を順に計算し、各波長の透過率を `spectrum.csv` (lambda_m, frequency_Hz, transmission) へ出力する (1 点でも出力)。`/field` と HDF5 メタデータは**最終波長**の結果。省略時 (0) は先頭波長のみ = 従来動作。CUDA 版も対応 (実機未検証) |
| `tpa` | `tpa = <material id> <beta[cm/GW]>` | 材料に二光子吸収 (TPA) 係数 beta を付与 (複数行可)。省略時は線形計算 |
| `powersweep` | `powersweep = <Pmin[W]> <Pmax[W]> <npoints> [log\|lin]` | 入力パワー掃引 (既定 lin)。`activation_curve.csv` に P_out(P_in) を出力。省略時は従来の単発計算 |

- `polarization` / `wideangle` 指定時は倍精度の一般化伝搬エンジンを使用します
  (CPU 版 `bpm/wabpm.cpp` / CUDA 版 `bpm/wabpm.cu`、同一アルゴリズム)。
  `bend` との併用も可能です (等価屈折率法を屈折率分布に反映)。

- `feed` の電圧はビーム振幅として使用されます。
- 分散性材料 (`material = 2 <einf> <ae> <be> <ce>`) は、各波長で
  `eps = einf + ae/(iω) + be/(ce + iω)` から複素屈折率を求めます (`wlsweep` でも波長ごと)。
  例: `data/sample/dispersive_drude.ofd`
- 入力ファイルの書き間違いは黙って無視しません。未知のキーワードと ` = ` の無い行は警告 (標準出力と `obpm.log`)、
  数値でない値・範囲外の値は**エラーで終了**します。行の途中の `#` 以降はコメントです。
- BPM は等間隔の格子で計算します。`xmesh` / `ymesh` / `zmesh` が不均一な場合は、**同じ範囲・同じセル数の
  等間隔メッシュに置き直して**計算し、警告に実際のセル幅を表示します。形状は実座標で判定するので位置と寸法は
  入力どおりですが、部分的に細かくした効果は得られません。必要な細かさになるようセル数を増やしてください。
  HDF5 の座標 (`/metadata/Xn` など) も置き直した後の値です。`ripfile` の値は等間隔の格子に配置します。

### 対称境界 (計算領域の削減)

`symmetry` を指定すると、指定軸のメッシュ始端を鏡像面として計算領域を 1/2〜1/4 に
削減できます (物理は変わらず計算量だけが減ります)。

- **メッシュには半領域のみを与え、出力も半領域になります** (例: `xmesh = 0 45 15e-6`)。
  出力パワーも全領域の 1/2 (両軸なら 1/4) になります。
  `/trace` の重心と幅だけは、鏡像を含めた**ビーム全体**の値です (重心は鏡像面の上)。
- 鏡像面はセル中心の半セル手前 (= メッシュ始端) です。セル中心が始端から dx/2, 3dx/2, ...
  に並ぶため、半領域の格子は全領域の該当半分と厳密に一致します。
- `sym` (既定) は対称、`anti` は反対称 (鏡像面で符号反転) です。
- `taper` の縮小の中心と `bend` の座標原点は鏡像面になります。`twist`、鏡像面と平行でない `bend`、
  鏡像面の法線方向の `beamtilt` は対称にならないので、警告を表示します (全領域で計算してください)。
- CPU の近軸・拡張 (広角/半ベクトル) の両経路と CUDA 版に実装されています。
- 検証: 一様媒質 (厳密に対称な構造) で半領域/1/4 領域の結果が全領域の該当部分と一致
  (近軸 2e-6 = float32 の丸め、拡張パスは倍精度で**厳密に 0**)。
  サンプル `data/sample/fiber_symmetry.ofd` (ファイバを x 半領域で計算、
  全領域の右半分と 3.5e-6 で一致し出力パワーは正確に 1/2)。
- 完全ベクトル (`polarization = full`) では Ex と Ey が必ず逆のパリティになります。モード解析・
  モード励振では指定した対称性のモードだけが求まります (例: 円形コアで `symmetry = x sym` と
  `symmetry = y anti` なら TE01 と HE21)。検証: 1/4 領域と全領域の差は 1 ステップで 1e-12 以下
  (`tests/test_fullvec.cpp`)、サンプル `data/sample/fullvec_symmetry.ofd`。
- `feed` 電圧^2 で正規化するモード励振の電力と、`tpa` / `powersweep` の P_in は**計算領域内の電力**です。
  全体で P [W] のビームなら P/2 (両軸なら P/4) を与えてください。
- **離散化後の**構造が鏡像面について対称である必要があります。BPM はセル中心
  (Xc, Yc) で材料をラスタライズするため、対称なメッシュと形状なら x/y どちらの
  対称面も使えます (円形コアで `symmetry = y` も全領域のちょうど 1/2 の
  パワーになることを確認済み)。

### 屈折率分布の直接入力 (ripfile)

geometry プリミティブの代わりに、任意の屈折率分布をファイルで与えられます
(上流 BPM-Matlab の「RIP を行列で与える」使い方に対応)。

```
ripfile = grin_rip.csv
```

- `.csv` : Ny 行 × Nx 列の実数 n (区切りはカンマ/空白/タブ、`#` 行はコメント)。
  行 0 が y 最小。全スライス共通 (z 不変)
- `.h5` / `.hdf5` : データセット `/rip/n`。2D (Ny × Nx) または
  3D (Nz × Ny × Nx) の実数 n。3D は z 方向に変化する構造を直接与えられる
- 寸法はメッシュ (`xmesh`/`ymesh`/`zmesh`) と**厳密一致**が必要
  (不一致は期待寸法つきのエラーで停止)
- 相対パスは実行時のカレントディレクトリに加え、**入力 .ofd の
  ディレクトリ基準**でも解決されます (GUI からの起動を想定)
- `ripfile` が置き換えるのは屈折率のみです。`tpa` の β は従来どおり
  geometry の材料 ID から決まるため、両者は併用できます
- 検証サンプル `data/sample/grin.ofd`: 放物型 GRIN
  (`tools/make_grin_rip.py` で生成した `grin_rip.csv`) にオフセット入射した
  ビーム重心の自己集束ピッチが、理論値 Λ = 2πa/√(2Δ) = 314.16 µm に対して
  コサインフィットで 315.6 µm (**誤差 0.46%**)。3D HDF5 経路は、fiber.ofd の
  geometry と同じ n 値を 3D `/rip/n` で与えた場合に全出力が**ビット一致**する
  ことで検証済み

### 既定の近軸計算の適用範囲

- **吸収と金属**: 屈折率の項と回折を交互に解きます。吸収は複素屈折率の 2 乗から正しく計算しますが、
  金属のように `|n^2|` が大きい材料に光が触れる構造では、z の刻みをかなり細かくしないと損失が大きく出ます
  (金クラッドのスラブで、固有値 4,436 /m に対し dz = 12.5 nm でも 10,016 /m。`wideangle = 2` は dz = 50 nm で 4,805 /m)。
  該当する材料があると警告を出します。`wideangle = 2` を使うか、dz を変えて収束を確かめてください。
- **領域の端の条件**: `pml` を指定しないとき、近軸では端が反射壁 (法線方向の勾配 0) になり、
  広角・`polarization`・`evdamp`・モード解析では端で E = 0 になります。界が端に届く構造
  (y に一様なスラブなど) では両者の結果が違い、モード励振した界も近軸では保たれません
  (y に一様なスラブを 400 um 伝搬した後の基本モードとの重なりは、近軸 0.83、広角 1.00)。
  放射や傾いたビームが端に届くときは `pml` を付け、コアが端に接するスラブのモードを伝搬させるときは
  モード解析と条件がそろう広角 (`wideangle = 2`) などを使ってください。
- **2 次元 (スラブ) の計算**: `xmesh` か `ymesh` を 1 セルにすると、その方向に一様な構造として計算します
  (微分は 0、`pml` も置かない)。結果は 1 セルの幅に依りません。x と y の分離の誤差も無いので、`wideangle = 1` が `2` と同じ精度になります。
- **導波路と `pml` の間隔**: 導波モードの裾が `pml` や外側の壁に届いていると、無損失でも電力がゆっくり増減します
  (`dz` を細かくしても変わらず、広角でも起きる)。変化の速さは、コアの端から領域の端までの距離 L に対して
  exp(−2γL)、γ = k0·√(neff² − n_clad²) に比例します。直径 8.2 µm・比誘電率 2.1025 / 2.0851 のファイバの実測は、
  1 mm あたり、領域の半幅 15 µm で 5e-4、21 µm で 5e-6 です。
  領域が狭すぎると変化は大きく、半幅 7 µm (比誘電率 2.1005 / 2.0851) では 2 mm で約 9 倍になります。モード励振した界が
  `pml` に届いているときは警告を出します。長い伝搬では 2γL が 12 程度になるように領域を取ってください。

### PML 吸収境界 (複素座標伸長)

横方向境界に PML (Perfectly Matched Layer) を置き、領域外へ出ていく光の
境界反射を抑えます。

```
pml = 4e-6          # 層厚 4um (この例では 16 セル)
pml = 4e-6 1e-8     # 目標往復振幅反射率 R0 を指定 (既定 1e-20)
```

- 横方向の微分を `∂/∂x -> (1/s(x)) ∂/∂x` に置き換えます。位相規約が
  `exp(-i k z)` なので `s(x) = 1 - i·sigma(x)` とすると、外向き波は層内で
  `|E| ~ exp(-|kx|·∫sigma dx)` で減衰します (屈折率を変えないため、
  垂直入射でもインピーダンス不整合による反射が生じません)
- `sigma(d) = sigma_max·(d/W)^3` (d = 層内での深さ)。`sigma_max` は
  「かすめ入射 (kx = k0·n0) での往復振幅反射率が R0」から決めます:
  `sigma_max = -(m+1)·ln(R0) / (2·k0·n0·W)`, m = 3
- 入射角 θ (kx = k0·n0·sinθ) での往復**電力**反射率は `R0^(2 sinθ)` になります
- 指定時は従来の端部吸収体 (BPM-MATLAB 由来の振幅 multiplier) を無効化します。
  **省略時は従来どおり**で、出力は変更前とビット一致します
- CPU の近軸・拡張 (広角/半ベクトル) の両経路と CUDA 版に実装されています
  (CUDA はコンパイル検証のみ、GPU 実機未検証)
- 対称境界 (`symmetry`) を使う軸の鏡像面側には PML を置きません

検証サンプル `data/sample/pml_tilt.ofd` (15° 傾けたガウシアンを側壁へ入射):

| 境界処理 | 出口電力 P/P0 | 壁なし参照との差 (= 反射) |
|---|---|---|
| 従来の端部吸収体 | 0.982 | 入射電力の **73%** が反射 |
| `pml = 4e-6` (近軸) | 7.67e-05 | **9.5e-08** |
| `pml = 4e-6` (広角パス) | — | **1.6e-09** |

R0 を変えたときの反射率は理論式 `R0^(2 sinθ)` に沿って下がり
(R0 = 1e-4 で実測 9.7e-3 / 理論 8.5e-3)、R0 = 1e-20 付近で離散化由来の
反射床 (~1e-7) に飽和します。

### テーパ / ツイスト (座標変換)

`taper` / `twist` を指定すると、屈折率分布を伝搬に沿って相似縮小・回転させます
(BPM-MATLAB の座標変換方式)。`geometry` を z 方向に階段近似する必要がありません
(対比: `data/fiber_taper.ofd` は階段近似)。

- **指定時は入力断面 (z 始端) の 2D 分布のみを参照します**。`geometry` 自体の
  z 変化とは併用できません (入力断面が変換されて全 z に適用されます)。
- スケール係数は `1 - (1-ratio)*(iz/Nz)`、回転角は `twist * z` です。
  `bend` / `wideangle` / `polarization` とは併用可能で、CPU の近軸・拡張の
  両経路と CUDA 版に実装されています。
- サンプル: `data/sample/taper_twist.ofd` (矩形コア 8x2um を 0.5 倍に縮小しつつ
  200um で 90 度回転)。出力屈折率分布 `/field/n_out_r` が実際に縮小・回転したもの
  になり (主軸 90.58 度 / 理論 90 度)、変換は断熱的で電力が保存します (P/P0 = 0.9985)。
- 検証: 一様媒質では変換を掛けても結果不変 (拡張パスは倍精度で厳密一致)、
  円形コアの taper では出力コア半径が `a*ratio` に一致 (2.08um / 理論 2.05um)。

### ONN 光活性化関数 (非線形吸収 TPA + パワー掃引)

光ニューラルネットワーク (ONN) の光活性化関数を BPM で軽量に設計反復するための
機能です。メタマテリアル装荷 Si 導波路の二光子吸収 (TPA) による P_out(P_in) の
飽和特性 (ReLU 相当) を対象としています。

出典: K. Honda, Y. Shoji, T. Amemiya, Opt. Lett. 49, 5811 (2024)
(TPA 係数 beta = 424 cm/GW、P_out(P_in) の飽和特性で ReLU 相当の活性化関数)

- `tpa = <material id> <beta[cm/GW]>` を指定すると、その材料のセルで各伝搬
  ステップに `E *= 1/sqrt(1 + beta*I*dz)` の非線形減衰を適用します
  (強度の減衰率 alpha = beta*I に対し界は alpha/2。`dI/dz = -beta*I^2` の厳密解なので、dz に比例する誤差は出ません。
  単位変換は 1 cm/GW = 1e-11 m/W、例: 424 cm/GW = 4.24e-9 m/W)。
- `tpa` / `powersweep` 指定時は初期界を `∫∫|E|^2 dA = P_in [W]` に正規化し、
  `|E|^2` がそのまま強度 I [W/m^2] になります (物理スケーリング)。
  未指定時は従来通り無次元の界で計算します (後方互換)。
- `powersweep = <Pmin[W]> <Pmax[W]> <npoints> [log|lin]` で入力パワーを掃引し、
  各点の出力パワー `P_out = ∫∫|E_end|^2 dA` を **activation_curve.csv**
  (列: `P_in_W, P_out_W, transmission`) に出力します。obpm.log には
  `ONN: P_in=... W -> P_out=... W (T=...)` の行が残ります。
  `powersweep` 省略で `tpa` のみの場合は P_in = 1 W の単発計算になります。
- 実効断面積 `A_eff = (∫|E|^2 dA)^2 / ∫|E|^4 dA` を初期界から実計算して
  obpm.log に出力します。一様断面の直線導波路では平面波近似の解析解
  `T(P_in) = 1 / (1 + beta*(P_in/A_eff)*L)` と比較できます。
- サンプル: `data/sample/onn_activation.ofd` (fiber.ofd ベースの直線導波路 +
  `tpa = 3 424` + log 掃引 8 点)。全掃引点で上記解析解と ±7% 以内で一致し
  (最大 +4.0% @ 最深飽和点)、小パワーで線形透過 (T = 0.98)、大パワーで飽和
  (T = 0.30) の単調非増加曲線になります。深い飽和 (beta*P*L/A_eff > 3 程度)
  では TPA がモード中心を選択的に焼いて界形状が平坦化するため、固定 A_eff の
  解析解との差が拡大します (平面波近似の限界)。
- `/field` 出力 (Ixz/Efinal/frames) は最終掃引点 (最大パワー) の結果です。
- `wideangle` / `polarization` の一般化伝搬エンジンとも併用できます。
- CUDA 版 (`obpm_cuda`) も `tpa` / `powersweep` に対応しています
  (近軸パスは TPA カーネル + 電力簿記の補正、拡張パスは `bpm/wabpm.cu` の TPA カーネル。
  掃引ループ・物理スケーリング・A_eff・CSV 出力はホスト側で CPU 版と同一処理)。
  **ビルドは CUDA 12.0 で確認済みですが、GPU 実機での実行検証は未実施です**
  (数値検証済みなのは CPU 版。実機がある場合は CPU 版との一致確認を推奨)。

## CI / Release

GitHub Actions で以下のジョブを実行します。トリガーは **main への push・タグ push・
PR (base = main)・手動実行 (workflow_dispatch)** です。

| ジョブ | 実行条件 | 内容 |
|---|---|---|
| `build-cpu` (Linux/gcc) | すべて | CPU ビルド + `ctest` + `fiber.ofd` スモーク + `data/` 全サンプルスモーク + ONN 活性化関数の定量検証 + CUDA 版の模擬実行と CPU 版との比較 (`tools/cuda_emu`) |
| `build-macos` (AppleClang + Homebrew libomp/Eigen) | **PR 以外** (main push / タグ / 手動) | CPU ビルド + `ctest` + スモーク + ONN 定量検証 |
| `build-windows` (MSVC + Ninja + vcpkg) | すべて | CPU ビルド + `ctest` + スモーク + ONN 定量検証 |
| `build-cuda` | すべて | CUDA Toolkit を導入し `obpm_cuda` のコンパイル・リンクを検証 (ランナーに GPU は無いため実行はしない) |
| `build-mpi` | すべて | MPI + 並列 HDF5 を導入し全ターゲット (`obpm_post` / `obpm_mpi`) のビルドと、領域分割を変えた実行結果の一致、CUDA + MPI 版の模擬実行と `obpm_mpi` の一致を検証 |

- ONN 活性化関数の検証は各 OS とも `tests/check_activation.py` (解析解との
  相対 7% 比較) を使用します
- 3 OS とも以下の解析解スモークを実行します:
  - モード解析 (`fiber_modes.ofd`): LP01 の neff が分散方程式の厳密解
    1.447167 と ±5e-4、モード整合励振の結合率 η_1 > 0.99
  - テーパ/ツイスト (`taper_twist.ofd`): 合計回転角のログと断熱的な電力保存
  - 対称境界 (`fiber_symmetry.ofd`): 半領域計算の出力パワー
- ビルド成果物は artifact (`obpm-linux-x64` / `obpm-macos-arm64` /
  `obpm-windows-x64`) に保存
- `v*` タグを push すると GitHub Release にバイナリが自動添付されます

> ℹ **Actions 課金についての注記** (private リポジトリの無料枠は月 2,000 分、
> macOS ×10 / Windows ×2 換算):
> - push トリガーを main とタグに限定しています。作業ブランチは PR イベント側で
>   カバーされるため、PR を持つブランチでの二重実行 (push + pull_request) は
>   発生しません。PR の無いブランチは workflow_dispatch で手動実行できます。
> - 同一ブランチへの連続 push は `concurrency` により古い run を自動キャンセルします。
> - 課金レートが最も高い macOS ジョブは PR では実行しません (上表)。
> - **全ジョブが数秒で failure になる場合** (`runner_id: 0`、ステップ実行なし、
>   ログ 404) はコードではなく無料枠の枯渇・課金設定が原因です。最小ワークフロー
>   `Ping` (`.github/workflows/ping.yml`、echo のみ) を手動実行すると 1 分未満で
>   切り分けられます。

## 姉妹リポジトリ

| リポジトリ | 手法 |
|---|---|
| [OpenFDTD](https://github.com/Sirokujira/OpenFDTD) | 電磁 FDTD |
| [OpenRCWA](https://github.com/Sirokujira/OpenRCWA) | 周期構造 RCWA |
| [OpenFDTD-X](https://github.com/Sirokujira/OpenFDTD-X) | Qt6 GUI フロントエンド |

# Reference
OpenFDTD
http://www.e-em.co.jp/OpenFDTD/

BPM-MATLAB
https://gitlab.gbar.dtu.dk/biophotonics/Programs/BPM-Matlab

BPM
https://github.com/warthan07/Nemaktis

# 屈折率資料
https://github.com/polyanskiy/refractiveindex.info-database
