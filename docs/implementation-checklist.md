# 実装漏れ 対応チェックリスト

OpenBPM のコードベース調査により判明した「実装漏れ・未実装・暫定実装（プレースホルダ）・
未対応の組み合わせ」を一覧化したもの。優先度順にチェックボックスで管理する。

凡例: 優先度 **高** = 機能の正しさ・公開機能に直結 / **中** = 機能拡張・整合性 / **低** = 整備・検証

---

## 高優先度

- [x] **モードソルバ `findModes()` がプレースホルダ** ✅ 対応済み
  - 場所: `include/bpm/allset.hpp` / 新規 `bpm/modes.cpp`
  - 対応内容: 虚軸伝搬法 (imaginary-distance BPM) + Gram-Schmidt 直交化 (deflation) の
    べき乗法によるモードソルバ `wabpm_find_modes()` を `bpm/modes.cpp` に実装。
    実効屈折率は Rayleigh 商 `neff = sqrt(n0² + <E,PE>/<E,E>/k0²)` から算出。
    `allset.hpp` の `findModes()` はこれを呼び出す実装に置き換えた
    (使用時は `bpm/modes.cpp` と `bpm/wabpm.cpp` をリンク)。
  - 検証: ステップインデックスファイバの LP01/LP11 実効屈折率が分散方程式
    (Bessel) の厳密解と誤差 < 5e-5 で一致、モード間直交性 < 1e-6
    (`tests/test_modes.cpp`, `tests/test_allset.cpp`)。
  - 付随修正: `allset.hpp` に既存のコンパイルエラーとバグを発見し修正
    - 電界 `E.field` / `Mode_Struct.field` が実数型 `MatrixXf` で複素位相を保持できず、
      `tiltField()` が `complex<double> * float` の型不整合でコンパイル不能 → `MatrixXcf` 化
    - `offsetField()` がゼロ初期化した自分自身から補間 (常に 0) かつ物理座標を
      行列インデックスとして使用 → 元の界のコピーからインデックス空間で双一次補間する実装に修正

- [x] **`bend` と `wideangle` / `polarization` の併用が未対応** ✅ 対応済み
  - 場所: `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu`
  - 対応内容: 拡張パス (広角 Pade(1,1) / 半ベクトル) の n2 スライス構築時に
    等価屈折率法 `n_bend = n·(1 - n²·xb·ρe/(2RoC))·exp(xb/RoC)`
    (xb = x·cosθ + y·sinθ、実部のみ、吸収 = 虚部は不変) を適用。近軸パスと同一の変換式。
    「bend is ignored」の警告は削除。CPU / CUDA 両対応。
  - 検証:
    - 単体: 一様媒質 + 曲げでビーム重心が円弧 (レイ) `<x>(z) = z²/(2RoC)` に一致
      (誤差 2%, `tests/test_wabpm.cpp` の `bend_deflection`)
    - E2E: `fiber_bend.ofd` + `wideangle = 1` で外側 (+x) への モードシフトを確認
      (コア近傍重心 +2.0um、摂動論の平衡変位 δ = k0²n̄²w⁴/(4RoC) ≈ 2.1um と整合)。
      直線 + 広角では重心 0.00um (擬似シフトなし)
    - 参考: 近軸パス (`fiber_bend.ofd`) の重心 +4um は変位振動 (周期 ≈ 407um ≈ 伝搬距離)
      の途中をサンプルしたもので、放射減衰の扱いの差によりエンジン間で位相が異なる

## 中優先度

- [x] **動画出力 `finalizeVideo()` がプレースホルダ** ✅ 対応済み (後処理集約方針で実装)
  - 場所: `bpm/model.cpp` / `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu` / `tools/plot_ixz.py`
  - 対応内容: 動画出力はソルバ側では行わず後処理に集約する方針を採用し、実データで実装した。
    - ソルバ側: 入力キーワード `frames = <interval>` を追加し、`|E(x,y)|²` スナップショットを
      `/field/frames` (nframes × Ny × Nx) に記録 (CPU 近軸/拡張・CUDA 近軸/拡張の全 4 パス)。
      メタデータ `/metadata/frame_interval`, `grid_dx/dy/dz` も追加
    - 後処理側: `tools/plot_ixz.py` が伝搬マップ PNG (`/field/Ixz`)・最終電界/屈折率 PNG・
      伝搬アニメーション GIF (`/field/frames`) を生成
    - `finalizeVideo()` の誤解を招く出力 (`"Finalizing video..."`) は削除し、方針を記述した
      no-op に変更
  - 検証: `fiber_offset.ofd` + `frames = 20` で 10 フレーム (90×90) の記録・
    メタデータ・パワー保存を確認し、PNG / GIF の生成まで動作確認済み

- [x] **CUDA DFT (近傍界 3D) の CPU フォールバック経路が TODO** ✅ 確認済み (コード変更不要)
  - 場所: `cuda/dftNear3d.cu`
  - 調査結果: CPU フォールバック関数は E/H 全 6 成分とも実装済みで、ループ範囲も
    GPU カーネルと一致 (E: `imin`〜 + 成分別の上限、H: 成分軸以外 `imin-1`〜) していた。
    `// CPU TODO` は古い残骸のため、実状を表すコメントに置き換えた。

## 低優先度（検証・整備）

- [ ] **CUDA 版の GPU 実機実行検証が未実施** (ビルド検証は完了)
  - 場所: ReadMe.md（「GPU 実機での実行検証は未実施」）
  - 現状: 本対応で追加した曲げ × 広角/半ベクトル・frames 記録を含む `obpm_cuda` の
    **CUDA 12.0 でのフルビルドは検証済み**。実機 (GPU) での実行と CPU 版との数値一致
    確認のみ GPU 環境待ち。
  - 対応案: GPU 環境で `data/*.ofd` サンプルを実行し、CPU 版 `obpm` の出力と数値一致を確認。

- [x] **CMake のオブジェクトファイル絞り込み TODO** ✅ 精査済み (現状維持と判断)
  - 場所: `CMakeLists.txt`
  - 調査結果: CUDA ターゲットは既に明示リスト (`SOURCES2`) で必要ソースに絞られており、
    TODO は古い記述だった。CPU 版 `obpm` の `file(GLOB SOURCES "sol/*.c")` は全ソースが
    現状リンクされて動作しており、絞り込みはビルド時間の削減にしかならず退行リスクが
    上回るため意図的に維持する。コメントを実状を表す記述に更新した。

---

# 第 2 回監査 (main = c9a7d94 時点)

TPA 非線形・パワー掃引 (PR #8)、obpm_post の BPM 可視化 (PR #6)、
CI (Linux/macOS/Windows, PR #3/#5/#7) が追加された現行 main に対する再監査。

## 高優先度

- [x] **CUDA 版が `tpa` / `powersweep` 未対応** ✅ 対応済み (⚠ 実機検証のみ未実施)
  - 場所: `cuda/solve_bpm.cu` / `bpm/FDBPMpropagator.cu` / `bpm/wabpm.cu`
  - 対応内容:
    1. 実行時警告 (サイレント無視の解消) — 先行対応済み。本対応で警告は不要になり削除
    2. TPA カーネルと掃引ループを実装し、CPU 版と同等の機能に到達:
       - 近軸: `applyTPA` (要素毎の `E *= exp(-β/2·|E|²·Δz)` + 電力和の二重精度
         atomicAdd による集計) と `scalePrecisePowerByTPA` (電力簿記 `precisePower` を
         同率で補正し、次ステップの `fieldCorrection` が TPA 減衰を打ち消すのを防ぐ)
       - 拡張 (広角/半ベクトル): `bpm/wabpm.cu` に `k_tpa` / `wabpm_gpu_tpa` を追加
       - ホスト側: 掃引ループ・物理スケーリング・A_eff 算出・`activation_curve.csv` 出力を
         CPU 版から移植 (掃引毎に `createDeviceStructs`/`retrieveAndFreeDeviceStructs` を
         対で呼び、初期界を再スケールする)
  - 検証状況 (**この開発環境に GPU がないため実行検証は未実施**):
    - CUDA 12.0 でのコンパイル検証 ✅
    - 移植したホスト側ロジック (掃引点生成 / A_eff / P_out 記録 / CSV 出力) が
      CPU 版と**文字列レベルで一致**することを機械的に照合 ✅
    - TPA 式の精度を CPU と揃えた (倍精度で `exp` を評価してから float 化) ✅
    - `applyTPA` は 1 次元グリッドストライドのため 1D ブロックで起動する
      (2D ブロックだと `threadIdx.y` 方向のスレッドが同一要素を重複更新する) ✅
    - ⚠ **未実施**: GPU 実機での実行と CPU 版との数値一致確認。実機入手時に
      `data/sample/onn_activation.ofd` を両版で実行し `activation_curve.csv` を
      比較すること (低優先度項目「GPU 実機実行検証」と併せて対応)

- [x] **CI が単体テストを実行していない** ✅ 対応済み
  - 場所: `.github/workflows/ci.yml`
  - 対応内容: Linux / macOS ジョブの configure に `-DWITH_TESTS=ON` を追加し、
    ビルド直後に `ctest --output-on-failure` (test_wabpm / test_modes / test_allset の
    解析解検証) を実行するステップを追加した。

## 中優先度

- [x] **MPI 版は BPM 未対応 (FDTD ソルバのみ)** ✅ 「FDTD のみ」と明記で解決
  - 場所: `src/mpi_Main.c` (`solve()` のみ呼び出し、`solve_bpm` への分岐なし)、`mpi/`
  - 判断: BPM の ADI は z 方向に逐次で、MPI 領域分割には転置通信が必要となり
    費用対効果が低い。実装せず ReadMe に「MPI 版は FDTD のみ、BPM の並列化は
    OpenMP (CPU 版) / CUDA 版を使用」と理由付きで明記した (第 6 回後の対応)。
    将来需要が生じたら再検討する。

- [x] **TPA の解析解との数値回帰テストがない** ✅ 対応済み
  - 場所: `.github/workflows/ci.yml` / `tools/check_activation.sh` (新規)
  - 対応内容: `activation_curve.csv` の全掃引点を平面波近似の解析解
    `T = 1/(1 + β·(P_in/A_eff)·L)` と比較する検証スクリプトを追加し (A_eff / L は
    obpm.log から自動取得、許容 ±8%)、Linux / macOS の ONN スモークを単調飽和判定から
    このスクリプト呼び出しに置き換えた。ローカル実行で全 8 点一致 (最大誤差 4.1%) を確認。

## 低優先度

- [x] **obpm_post が `/field/frames` 未対応** ✅ 対応済み
  - 場所: `post/postbpm.c`
  - 対応内容: 3 次元データセット読み込み (`read3d`) とスカラーメタデータ読み込み
    (`readScalar`) を追加し、`/field/frames` の各フレームを 1 ページずつ等高線出力する。
    `/metadata/frame_interval` と `grid_dz` から各ページのタイトルに z 位置を表示する。
  - 検証: `fiber.ofd` + `frames = 40` で 5 フレーム (90x90) のページ生成を確認。
    `frames` 無指定時はデータセットが無いためページは増えず、従来出力と同一。

- [x] **半ベクトル (pol=x/y) 指定時のモードソルバの直交化が近似**
      ✅ 実測により「随伴 deflation の実装は不要」と判断 (別のバグを発見・修正)
  - 場所: `bpm/modes.cpp`
  - 調査 (高コントラスト矩形コア n=2.0/1.0、スカラーと半ベクトルで比較):
    - deflation 自体は機能している : 既出モードとの重なりは約 1e-16 (機械精度)
    - 固有ベクトル残差 `||P φ − μ φ|| / ||P φ||` は 4e-2〜1.9e-1。ただし
      **対称演算子であるスカラー (標準 deflation が厳密に正しい) でも同程度**
      (6e-2〜1.9e-1) であり、半ベクトル側がむしろ小さい。
      → 残差の支配要因は随伴性ではなく**べき乗法の収束率**である
    - 収束判定を残差ベース (1e-4) に変えると 60000 反復でも収束せず、
      精度向上には固有値解法自体の変更 (シフト反転・Arnoldi 等) が必要と判明
    - 主要な出力である neff の精度は良好 (LP01 で厳密解と 2e-7、LP11 で 3e-5)
  - 結論: 随伴系 deflation を実装しても測定可能な改善は得られないため実装しない。
    将来精度を上げる場合は deflation の内積ではなく固有値解法を見直すこと。
  - **副産物 (重要なバグ修正)**: 調査中に、導波フィルタ導入時に入れた収束判定の
    不具合を発見・修正した。非導波状態の Rayleigh 商を neff = 0 にクランプしていたため、
    2 回連続で 0 になった時点で「収束」と誤判定し、**モード 2 以降の探索が即座に
    打ち切られていた** (高コントラスト構造で 4 モード中 1 モードしか返らない)。
    判定をクランプしない生の `v = n0^2 + mu/k0^2` で行うよう修正し、
    再発防止の回帰テスト (`test_modes.cpp` の `multimode`) を追加した。

---

# 第 3 回監査 (機能 × 実装パスの網羅精査)

第 2 回監査の対応 (CI テスト組込・TPA 解析解検証・CUDA 警告) 後の現行コードに対し、
カーネルが持つ機能と入力キーワード・実装パスの対応関係を精査した追加の洗い出し。

## 中優先度

- [x] **モードソルバがソルバ入力から利用できない (ライブラリのみ)** ✅ 対応済み
  - 場所: `bpm/modes.cpp` / `sol/input_data.c` / `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu`
  - 対応内容: 入力キーワード `modes = <nModes> [excite]` を追加 (3 点セット +
    CUDA パリティ)。入力断面のモードを虚軸伝搬法で解析し、neff を obpm.log、
    モード形状を HDF5 `/modes/mode<i>` + `/modes/neff` に出力。`excite` 指定で
    入射ビームを基本モードに置き換える (モード整合励振、beamtilt 位相ランプは維持)。
    CUDA 版もホスト側で同一処理 (bpm/modes.cpp + wabpm.cpp を obpm_cuda にリンク)。
    あわせて `wabpm_find_modes` に導波条件フィルタ (n0 < neff、非導波状態の早期打切)
    を追加し、シングルモードファイバで `modes = 3` 指定時の無意味な解と
    無駄な反復 (25 秒 → 2.6 秒) を解消。
  - 検証: `data/sample/fiber_modes.ofd` (新規) で LP01 neff = 1.4471672 が
    分散方程式の厳密解 1.447167 と一致 (誤差 2e-7)。モード整合励振で電力保存
    T = 0.99999 (ガウシアン 0.99988)。既存回帰 (fiber output power = 3.122518e+02、
    ctest 3 スイート) は不変。CI スモーク (Linux/macOS, neff ±5e-4 判定) を追加。
    CUDA 12.0 コンパイル検証済み (実機実行は GPU 待ち)。

- [x] **テーパ / ツイスト機能が未公開 (カーネルは対応済み)** ✅ 対応済み
  - 場所: `include/obpm.h` / `sol/input_data.c` / `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu`
  - 対応内容: 入力キーワード `taper = <ratio>` (出口/入口の横方向スケール比) と
    `twist = <rate[deg/m]>` を追加 (3 点セット)。近軸パスはカーネルの座標変換
    (`taperPerStep`/`twistPerStep`) を有効化し、変換時は入力断面を渡すよう
    n_in の充填を `iz_start` 固定に切り替え。**拡張パス (広角/半ベクトル) にも
    同一の変換 (相似縮小 + 回転 + 双一次補間) を n2 構築時に実装**し、当初「近軸限定」と
    見込んでいた制約を解消した。CUDA 版も近軸 (カーネル既存 branch が先頭スライスを
    参照) / 拡張 (CPU と同一式) の両方に対応。
  - 検証 (いずれも解析的に厳密な性質と比較):
    - 一様媒質では変換を掛けても結果不変 : 拡張パスは倍精度で**厳密に 0**、
      近軸パスは float32 双一次補間の丸めで 3.7e-6 (60 ステップ蓄積、float32 eps 相当)
    - 幾何の直接検証 (出力 RIP `/field/n_out_r`) : 矩形コアの 90 度ツイストで
      主軸 89.6 度 (理論 90)、円形コアの `taper=0.5` で等価コア半径 2.08um (理論 2.05)
    - 円形コア (回転対称) のツイスト不変性 : 階段近似した円の離散化で有限差が残るが、
      格子細分で単調減少 (dx=1/3um: 7.2e-2 → 1/6um: 4.0e-2 → 1/9um: 3.4e-2)。
      全パワー差 3e-6、neff 差 9e-6 で、形状のみの離散化誤差と確認
    - 断熱性 : 4.1→2.0um テーパ (600um) で P/P0 = 0.9998、V 低下に伴うモード拡大も確認
    - 既存回帰不変 (fiber output power = 3.122518e+02、ctest 3 スイート)、
      CUDA 12.0 コンパイル検証済み
  - 付随: 検証サンプル `data/sample/taper_twist.ofd` と CI スモーク (3 OS) を追加。

## 低優先度

- [x] **対称境界 (xSymmetry / ySymmetry) が未公開** ✅ 対応済み
  - 場所: `include/obpm.h` / `sol/input_data.c` / `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu` /
    `bpm/wabpm.cpp` / `bpm/wabpm.cu` / `include/bpm/wabpm.h`
  - 対応内容: 入力キーワード `symmetry = <x|y|xy> [sym|anti]` を追加 (3 点セット)。
    指定軸のメッシュ始端を鏡像面とし、計算領域を 1/2〜1/4 に削減する。
    - 近軸パス: カーネル既存の対称境界を有効化 (`P->ySymmetry` = x 鏡像、
      `P->xSymmetry` = y 鏡像。カーネルの命名は「対称面の軸」基準)
    - **拡張パス (広角/半ベクトル) には対称境界が無かったため新規実装**:
      `wabpm_params` に `symx`/`symy` を追加し、陽的スイープ・Thomas 法・
      `wabpm_apply_P` の index 0 で鏡像セル (E[-1] = ±E[0]) を対角へ畳み込む
      (CPU/CUDA 両方)。これで規約「CPU 両経路 + CUDA パリティ」を満たす
    - ソルバ設定: ビーム中心の既定値を鏡像面に、端部吸収体を鏡像面側で無効化
  - 検証 (半領域/1/4 領域 vs 全領域の該当部分):
    - 一様媒質 (厳密に対称な構造) : 近軸は x/y/xy いずれも 2e-6〜3e-6
      (float32 の丸め相当)、**拡張パスは倍精度で厳密に 0**
    - ファイバ (x 対称) : 3.5e-6 で一致し、出力パワーは正確に 1/2 (0.499999)
    - 既存回帰不変 (fiber = 3.122518e+02、ctest 3 スイート、ONN、taper/twist)
    - CUDA 12.0 コンパイル検証済み (実機実行は GPU 待ち)
  - **調査で判明した既存の性質 (重要)**: OpenFDTD 由来の形状ラスタライズは
    y 方向に半セルの非対称性を生じる (円形コアでも上下反転と 6.4e-3 の差、
    矩形コアでも同様)。このため y 鏡像面を使うと「より対称な別構造」を
    解くことになり全領域計算と 6〜8% ずれる。対称境界の実装バグではなく
    入力構造側の性質のため、ReadMe とサンプルに注意として明記した。
  - 付随: 検証サンプル `data/sample/fiber_symmetry.ofd` と CI スモーク (3 OS) を追加。

---

# 第 4 回監査 (main = 5d63eda 時点)

前回監査以降の main の変更は PR #9 (Claude Code 設定の追加) のみで、
ソルバ・テスト・CI のコード変更はなし。マーカー走査 (TODO/FIXME/未実装/
placeholder 等) も 0 件で、**新規の未実装項目はなし**。

- 対応: PR #9 の設定 (CLAUDE.md / .claude/settings.json) と本ブランチの設定が
  重複していたため統合した。CLAUDE.md は両者の内容を統合 (移植性規則・fiber 回帰
  基準値・バイト一致の後方互換規約を取り込み)、移植性規則は
  `.claude/rules/portability.md` として独立させた。settings.json は許可リストの
  和集合 + force-push 拒否 + `$schema` を採用。

## 未対応項目の一覧 (第 4 回時点の残件サマリ)

| # | 項目 | 優先度 | 規模 | 備考 |
|---|---|---|---|---|
| 1 | CUDA 版の TPA/掃引フル実装 (警告は対応済み) | 中 | 大 | GPU 実機がなく検証はコンパイルまで。要方針判断 |
| 2 | ~~モードソルバの入力キーワード接続~~ | - | - | ✅ 対応済み (第 3 回監査の項を参照) |
| 3 | テーパ/ツイストの公開 (カーネル対応済み) | 中 | 中 | 近軸パス限定。解析解 (断熱定理) で検証可能 |
| 4 | MPI 版の BPM 対応 or「FDTD のみ」と明記 | 中 | 大/小 | 明記のみなら ReadMe 1 行 |
| 5 | GPU 実機での実行検証 | 低 | - | 環境要因 (ビルド検証は完了) |
| 6 | obpm_post の `/field/frames` 対応 | 低 | 小 | 現状 tools/plot_ixz.py で充足 |
| 7 | 半ベクトルモードの随伴直交化 | 低 | 中 | スカラー使用では問題なし |
| 8 | 対称境界 (x/ySymmetry) の公開 | 低 | 小 | 計算量最適化 |
| 9 | Windows CI のテストカバレッジ拡充 | 低 | 小 | ctest + ONN 解析解判定を追加 |

---

# 第 5 回監査 (modes キーワード対応後)

`modes = <nModes> [excite]` 対応 (第 3 回監査 #2 の解消) 後の再監査。
main に新規変更なし、マーカー走査 0 件。E2E 検証 (ONN/回折/吸収/曲げ/モード) は
全項目が理論値と一致 (最大誤差: ONN 深飽和点 4.1%、他は 0.5% 以下)。

## 新規: 低優先度

- [x] **モード形状 (`/modes`) の可視化が未対応** ✅ 対応済み (第 6 回後)
  - 場所: `tools/plot_ixz.py` / `post/postbpm.c` (いずれも `/modes` を読まない)
  - 現状: `modes` キーワードで HDF5 に出力される `/modes/mode<i>` と `/modes/neff` を
    可視化する経路がない (HDF5 規約「新規データセット追加時は plot_ixz.py と
    postbpm.c の対応も検討」への追随漏れ)。数値 (neff) は obpm.log で確認可能。
  - 対応案: `tools/plot_ixz.py` に `/modes` があればモード形状のページを追加する
    (neff をタイトルに表示)。obpm_post 側は需要が生じた時点で対応。

## 未対応項目の一覧 (第 5 回時点の残件サマリ = 9 件)

| # | 項目 | 優先度 | 規模 |
|---|---|---|---|
| 1 | ~~CUDA 版の TPA/掃引フル実装~~ | - | - | ✅ 対応済み (実機検証のみ #4 に集約) |
| 2 | ~~テーパ/ツイストの公開~~ | - | - | ✅ 対応済み |
| 3 | ~~MPI 版の BPM 対応 or 明記~~ | - | - | ✅ 「FDTD のみ」と明記で解決 |
| 4 | GPU 実機での実行検証 (TPA/掃引・テーパ/ツイスト含む) | 低 | - (環境要因) |
| 5 | obpm_post の `/field/frames` 対応 | 低 | 小 |
| 6 | ~~モード形状 (`/modes`) の可視化~~ | - | - | ✅ 対応済み |
| 7 | 半ベクトルモードの随伴直交化 | 低 | 中 |
| 8 | 対称境界 (x/ySymmetry) の公開 | 低 | 小 |
| 9 | ~~Windows CI のテストカバレッジ拡充~~ | - | - | ✅ 対応済み |

---

# 第 6 回監査 (AGENTS.md 追加後)

前回 (第 5 回) 以降の変更はドキュメントのみ (AGENTS.md 新規 + CLAUDE.md 相互参照、
コード変更なし)。main にも新規コミットなし。マーカー走査はコード 0 件。
**新規の未実装項目はなし。残件は第 5 回のサマリ (9 件) から変化なし。**

## 第 6 回後のクリーンアップ対応 (3 件)

- [x] **モード形状 (`/modes`) の可視化** ✅ 対応済み (第 5 回 #6)
  - `tools/plot_ixz.py` に `/modes` 描画を追加 (`*_modes.png`)。符号付き実数場を
    発散配色 (0 中心、最大振幅点が正になるよう正規化) でグリッド表示し、
    neff をタイトルに表示。
  - 検証: SMF (LP01 1 モード) と V≈5 数モードファイバ (LP01/LP11a/LP11b/LP21 の
    4 モード) で描画を確認。モード形状・縮退ペアの直交方位とも物理的に正しい。

- [x] **MPI 版の BPM 方針** ✅ 「FDTD のみ」と明記で解決 (第 5 回 #3)
  - 方針: BPM の ADI は z 逐次で MPI 領域分割は転置通信が必要になり費用対効果が
    低いため、実装せず ReadMe に「MPI 版は FDTD のみ、BPM は OpenMP/CUDA を使用」と
    明記した。将来需要が生じたら再検討。

- [x] **Windows CI のテストカバレッジ拡充** ✅ 対応済み (第 5 回 #9)
  - Windows ジョブに `-DWITH_TESTS=ON` + `ctest` を追加し、Git Bash ステップで
    ONN 解析解判定 (`tools/check_activation.sh`) とモード解析判定 (neff ±5e-4) を
    Linux/macOS と同一のスクリプト・基準で実行するようにした。
  - 注意: Windows ランナーでの実挙動は CI 実行で確認する (ローカルは Linux のため
    YAML 構文検証と判定ロジックの Linux 動作確認まで)。

---

## テスト

`-DWITH_TESTS=ON` で以下の 9 テストがビルド/登録される (`ctest` で実行。
結合テストは h5py/numpy が必要)。最新の一覧と検証内容は ReadMe.md の
「テスト」節が正となる。

| テスト | 対象 | 検証内容 |
|---|---|---|
| `test_wabpm` | `bpm/wabpm.cpp` | 回折 (近軸/広角)・エネルギー保存・吸収減衰・曲げ偏向・半ベクトル整合 |
| `test_pml` | `bpm/wabpm.cpp` (PML) | 伸長なしのビット一致・境界反射 (壁なし参照比) ・理論式 R0^(2 sinθ) との一致 |
| `test_modes` | `bpm/modes.cpp` | LP01/LP11 実効屈折率 (分散方程式の厳密解と比較)・直交性 |
| `test_allset` | `include/bpm/allset.hpp` | findModes / modeSuperposition / offsetField / tiltField |
| `test_fdbpm` | `bpm/FDBPMpropagator.c` | スカラー近軸カーネルの回折・エネルギー保存・吸収・ビーム中心保持 |
| `onn_activation_solver` / `_check` | TPA + powersweep | `activation_curve.csv` を解析解 `T = 1/(1+β(P/A_eff)L)` と比較 (±7%) |
| `mode_beat_solver` / `_check` | `launch = mode <m1> <m2>` | 伝搬マップ重心のモードビート長を理論値 `λ/Δneff` と比較 (誤差 0.9%) |
| `wlsweep_check` | `wlsweep = 1` | 掃引結果が最終波長の単独実行と完全一致することを確認 |

## 補足: 確認したが「対応不要」と判断した項目

- `sol/`, `mpi/`, `cuda/`, `post/` に多数ある `fprintf(stderr, ...)` は正常なエラーハンドリング
  （ファイルオープン失敗・HDF5 書き込み失敗等）であり、実装漏れではない。
- `setNCladding()` / `setShapes()` / `setDisplayScaling()`（`bpm/model.cpp`）は
  旧 API を意図的に無効化する `throw` 実装であり、仕様どおり。

---

# 第 7 回: GUI 表示用の時系列 (z 伝搬) データ出力

OpenFDTD-X (GUI) 側で伝搬の様子をグラフ表示できるよう、HDF5 に z 伝搬に沿った
データを追加した (キーワード不要・常に出力)。

- [x] **z 伝搬に沿った時系列データが不足** ✅ 対応済み
  - 場所: `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu` / `bpm/FDBPMpropagator.cu` /
    `bpm/wabpm.cu` / `tools/plot_ixz.py`
  - 追加内容:
    - `/field/Iyz` (Nz x Ny) : 中心列の伝搬マップ (既存 `/field/Ixz` の y 版)
    - `/trace/*` (長さ = 伝搬ステップ数の 1 次元配列) :
      `z` (断面位置 [m])、`power` (断面総パワー)、`peak` (|E|^2 最大値)、
      `centroid_x`/`centroid_y` (強度重心 [m])、`width_x`/`width_y` (2σ 幅 [m])
    - 座標軸は既存の `/metadata/Xc,Yc,Zc`(セル中心) と `Xn,Yn,Zn`(節点) を利用可能
    - `tools/plot_ixz.py` に `*_trace.png` (4 段グラフ) を追加
  - 実装: CPU は `computeTrace` テンプレートで近軸/拡張の両パス共通。
    CUDA は `fieldTrace` (近軸) と `k_trace` (拡張, `wabpm_gpu_trace`) の
    デバイス集計カーネルで求め、ホストへは 6 要素のみ転送する
    (毎ステップの全電界転送を避けるため)。集計値から統計量を出す式
    (`traceFromAcc`) は CPU 版 `computeTrace` と同一。
  - 検証: 自由空間ガウシアン回折 (`freespace.ofd`) で
    `width_x` が解析解 `w(z) = w0*sqrt(1+(z/zR)^2)` と相対誤差 0.5% 以内で一致、
    `power` はほぼ保存、`centroid` は約 0 (対称ビーム)、`peak` は回折で単調減少。
    対称ビームで `Ixz` と `Iyz` が一致 (差 1.1e-6)。拡張パス (広角) でも同一の
    データセットが出力されることを確認。既存回帰はすべて不変
    (fiber 3.122518e+02、ctest 3 スイート、ONN、symmetry、taper/twist)。
    CUDA 12.0 コンパイル検証済み (実機実行は GPU 待ち)。

- [x] **位相表示用の複素電界スナップショットが無い** ✅ 対応済み (第 7 回の続き)
  - 場所: `include/obpm.h` / `sol/input_data.c` / `sol/solve_bpm.cpp` /
    `cuda/solve_bpm.cu` / `tools/plot_ixz.py`
  - 現状 (対応前): `/field/frames` は強度のみで、GUI で位相分布を表示できなかった
    (複素電界は最終断面 `Efinal_r/i` のみ)。
  - 対応内容: `frames = <interval> [complex]` の `complex` オプションを追加し、
    複素電界を `/field/frames_r`, `/field/frames_i` (nframes x Ny x Nx) に出力する。
    既定 (complex なし) は従来どおり強度のみで、容量も変わらない。
    `tools/plot_ixz.py` に位相アニメーション `*_phase.gif` を追加
    (振幅で不透明度を落とし、強度の低い領域の無意味な位相を目立たせない)。
  - 検証: `beamtilt = 3.0` の傾斜ビームで、第 0 フレームの x 方向位相勾配が
    解析値 `k0*n0*sin(3deg)` と相対誤差 0.1% で一致。
    `/field/frames` と `|frames_r + i*frames_i|^2` の整合性 1.8e-7。
    `complex` 無指定時は `frames_r` が出力されないこと (後方互換) を確認。
    既存回帰はすべて不変。CUDA 12.0 コンパイル検証済み。

- [x] **モード結合率の z 推移が無い** ✅ 対応済み (第 7 回の続き)
  - 場所: `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu` / `tools/plot_ixz.py` /
    `ReadMe.md` / `data/sample/fiber_modes.ofd` / `.github/workflows/ci.yml`
  - 現状 (対応前): `/modes` にモード形状と neff は出力していたが、伝搬中に
    「どのモードにどれだけパワーが残っているか」は追えなかった。GUI で
    テーパ/ツイスト/曲げによるモード変換を可視化するには z 推移が必要。
  - 対応内容: `modes = <n>` 指定時のみ `/trace/overlap` (nModes x Nz) を出力する。
    η_m(z) = |<φ_m, E>|^2 / (||φ_m||^2 ||E||^2) で、モード順序は `/modes/neff` と同じ。
    Σ_m η_m < 1 のぶんが放射モード。出口断面の値は
    `modes : overlap eta_<m> = ...` として obpm.log にも出力する
    (HDF5 を開かずに CI/GUI から確認できるようにするため)。
    `tools/plot_ixz.py` に `*_overlap.png` (各モードの推移 + 合計) を追加。
  - 実装: CPU は `computeOverlap` テンプレートで近軸/拡張の両パス共通。
    CUDA も同じ式をホスト側で計算する (モード形状はホストにしかなく、
    1 ステップあたり nModes*N の演算で済むため)。拡張パスは `Iyz` 用に
    取得済みの全電界を再利用し、近軸パスは `modes` 指定時のみ全電界を転送する
    (未指定時は従来どおり行/列だけの転送でコスト増なし)。
  - 検証: `fiber_modes.ofd` でモード整合励振 η_1 = 0.9999 に対し
    ガウシアン励振では η_1 = 0.9938 と、電力保存 (T = 0.99999 vs 0.99988) と
    整合する差が出ることを確認。定量検証として `beamtilt = 1 0` を加えた場合の
    η_1 = 0.9457 が、ガウシアン近似の解析値
    η = exp(-(k0*n0*sin(θ)*w0/2)^2) = 0.9440 と相対誤差 0.2% で一致。
    多モード構造 (n_core = 1.56) では中心ガウシアン励振に対し
    対称モード (LP01 = 0.77, LP02 系 = 3e-4) のみが励振され、反対称の LP11 系が
    ~0 になるという対称性の要請を満たすこと、直線導波路では各 η_m が z に
    よらずほぼ一定 (固有状態) であることを確認。
    既存回帰はすべて不変 (fiber 3.122518e+02、ctest 3 スイート)。
    CUDA 12.0 コンパイル検証済み (実機実行は GPU 待ち)。

---

# main とのマージ (並行ブランチ `claude/openfdtd-implementation-fg2n84` の取り込み)

別セッションが同じ領域を並行実装したため、main とのマージで 11 ファイルが衝突した。
機能を落とさない方針で以下のとおり解決した。

| ファイル | 解決方針 |
|---|---|
| `include/obpm.h` / `sol/input_data.c` | 両側の BPM 構造体フィールドと既定値をすべて残す |
| `sol/solve_bpm.cpp` | main の波長掃引 (`wlsweep`) ループ構造を採用し、本ブランチの `/trace`・`/field/Iyz`・複素 frames・モード解析の各バッファを掃引ループの**外**へ移設。モード解析は波長依存のため掃引ループ内で毎回解き直す (前回分を `delete[]` してから再確保) |
| `cuda/solve_bpm.cu` | `launch = mode` (main) と `modes = <n>` (本ブランチ) の両ブロックを併存させる |
| `post/postbpm.c` | main のページ間引き (最大 6 枚) + 本ブランチの z 位置つきタイトルを合成 |
| `CLAUDE.md` / `AGENTS.md` | main の構成 (アーキテクチャ地図・Gotchas・CI 節) を土台に、本ブランチの規約・rules 参照・作業の進め方を統合 |
| `ReadMe.md` | 両側のキーワード行・メタデータ・CI 説明をすべて残す |
| `.github/workflows/ci.yml` | ONN 検証は main の `tests/check_activation.py` に一本化し、本ブランチの modes/taper/symmetry スモークを 3 OS に追加 |
| `CMakeLists.txt` / `.claude/settings.json` | 双方の内容を統合 |

- **励振キーワードの競合**: `launch = mode <m> [coef...]` (重ね合わせ可) と
  `modes = <n> [excite]` (解析 + 基本モード励振) は独立に実装されていた。
  両方を残し、**併用時は launch を優先**して `excite` を警告つきで無視する
  (CPU / CUDA とも同一の判定)。解析と `/modes`・`/trace/overlap` の出力は
  `launch` 併用時も行う。
- 検証: ctest 9 本 (両ブランチのスイート) 全通過、`data/` 全 18 サンプルが
  正常終了 + HDF5 出力あり、fiber 回帰 3.122518e+02 が不変。
  両系統の併用 (`launch` + `modes ... excite` → 警告 + launch 優先) と
  `wlsweep` + `modes` (波長ごとに neff が 1.447033 → 1.447279 と正しく変化)
  を実行確認。CUDA 12.0 コンパイル検証済み。

- [x] **obpm_post が `/trace` (z 伝搬の推移) 未対応** ✅ 対応済み
  - 場所: `post/postbpm.c` / `.github/workflows/ci.yml` / `ReadMe.md`
  - 現状 (対応前): `obpm_post` は `/field` の等高線 (Ixz・Efinal・frames) のみ
    描画し、`/trace` のスカラー推移は描けなかった。GUI (OpenFDTD-X) は
    `obpm_post` の ev2 出力を表示するため、伝搬に沿ったグラフを見るには
    `tools/plot_ixz.py` (Python + matplotlib) が必要だった。
  - 対応内容: `/trace` の折れ線グラフページを追加した。
    - `read1d` / `readTrace` : 1 次元データセットの読み出し
      (`/trace/z` と長さが違うものは横軸に載せられないため読み捨てる)
    - `tracePage` : z を横軸とする折れ線グラフを 1 枚描く
      (`ev2dlib_grid` / `ev2dlib_func2` / `ev2dlib_Xaxis` / `ev2dlib_Yaxis`。
       レイアウトは `post/plot2dFeed.c` の流儀に合わせた)
    - ページ構成 : パワー / ピーク強度 / ビーム幅 (x,y) / 重心 (x,y) /
      モード結合率 (先頭 4 モード)。**単位の異なる量を同じ縦軸に混ぜない**
      ため 1 量ずつページを分ける。縦軸は 0 を含む範囲にして原点からの
      大小が読めるようにした。
  - 検証: `fiber_modes.ofd` (Nz=200, modes=3 excite) で ev.ev2 が
    2 ページ → 7 ページに増加。描画された軸範囲を HDF5 と突き合わせ、
    power 3.4637e-11 / peak 1.0234 / width max 4.7997e-06 (= max(wx,wy)) /
    centroid max 1.6733e-07 / eta max 9.9998e-01 がすべて一致することを確認。
    ビーム幅 4.80um は SMF-28 の LP01 (Marcuse 近似 4.7um) と整合。
    後方互換 : `/trace` を削除した HDF5 でも落ちずに従来どおり描画すること、
    `data/` 全 18 サンプルで `obpm_post` が正常終了することを確認。
    fiber 回帰 (output power 3.122518e+02、bpm_ixz.csv の md5
    71567bae452c8b134f0a6c201bd8a69c) は不変。ctest 9 本通過。
  - CI: 3 OS の post スモークに ev2 のページ数判定 (>= 6) と
    `BPM: propagation traces` のログ判定を追加した。

---

# 第 8 回監査: CUDA の「未対応」警告が実装状況と食い違っていた

- [x] **CUDA 版で `tpa` / `powersweep` が実装済みなのに「無視される」と警告していた** ✅ 対応済み
  - 場所: `cuda/solve_bpm.cu` / `ReadMe.md` / `.claude/rules/cuda.md` / `AGENTS.md`
  - 現状 (対応前): 第 4 回で CUDA 版に TPA / powersweep を実装した際、
    実装前に入れていた「無視される」警告ブロックを消し忘れていた。
    `obpm_cuda` で `tpa` を指定すると
    `*** warning : keyword 'tpa (CUDA 版は未対応 : CPU 版 obpm を使用してください)'
    is ignored by the BPM solver.` と表示されるが、**実際には適用されている**。
    ReadMe と `.claude/rules/cuda.md` も「CPU 版のみ」のままだった。
  - 影響: サイレント無視の逆で、**正しい結果を「無視された」と誤認させる**。
    利用者は有効な計算結果を捨てるか、不要に CPU 版へ切り替えることになる。
  - 実装状況の確認 (削除前に CUDA 側の完全性を検証):
    - TPA カーネル : 近軸パス (`applyTPA` + `scalePrecisePowerByTPA`) と
      拡張パス (`wabpm_gpu_tpa`) の**両方**に存在
    - 物理スケーリング : `physcale` / `E0rawpow` / 初期界の再正規化あり
    - 実効断面積 `A_eff` の実計算とログ出力あり
    - 入力パワー掃引ループ (`for isweep`) と `sweepPin`/`sweepPout` の簿記あり
    - `activation_curve.csv` の出力あり
    → CPU 版と同じ機能一式が揃っており、「未対応」は誤り。
  - 対応内容: `ignored[]` から `tpa` / `powersweep` を削除し、代わりに
    **「実装済みだが GPU 実機未検証」の note** を出すようにした
    (`*** note : tpa / powersweep are implemented in the CUDA solver but not yet
    validated on real GPU hardware. Cross-check against the CPU solver (obpm)
    if accuracy matters.`)。`wlsweep` は当時実際に未対応だったので警告のまま残した (第 23 回で実装)。
    ReadMe / `.claude/rules/cuda.md` / `AGENTS.md` の記述も実態に合わせ、
    「実装したら『無視される』警告を必ず消す」ことを規約に追加した。
  - 検証: CUDA 12.0 でのコンパイル検証済み。CUDA 側で実際に TPA が適用される
    コードパス (両伝搬パス・掃引ループ・CSV 出力) をソース上で確認。
    CPU 版の挙動・回帰には影響しない (CPU 側のコード変更なし)。

---

# 第 9 回: 性能 — BPM が並列実行されていなかった

- [x] **C++ ソースに `-fopenmp` が渡らず BPM が完全に直列実行** ✅ 対応済み
  - 場所: `CMakeLists.txt` / `bpm/FDBPMpropagator.c`
  - 現状 (対応前): `CMakeLists.txt` が `OpenMP::OpenMP_C` のみをリンクしており、
    その `-fopenmp` は `$<COMPILE_LANGUAGE:C>` で守られるため C++ ソース
    (`sol/solve_bpm.cpp` / `bpm/wabpm.cpp` / `bpm/modes.cpp`) に渡っていなかった。

    ```
    C_FLAGS   = -std=gnu99 -fopenmp     ← C には付く
    CXX_FLAGS = -std=gnu++17            ← C++ には付かない
    ```

    さらに `bpm/FDBPMpropagator.c` の `#pragma omp for` は `solve_bpm.cpp` 側の
    parallel 領域に束縛されるため、C++ 側が OpenMP 無しだと **orphaned** となり
    直列化する。結果として **BPM は全経路が単一スレッド**で動いていた。
    バナーは `CPU+OpenMP`、`-n 4` も受け付けて `thread=4` と表示するため
    気づきにくい。
  - プロファイル (400x400x100, 4 コア機): 伝搬が全体の 90%
    (ADI 6.07s / 屈折率スライス再構築 0.52s / 記録 0.17s、計 6.76s)。
  - 対応内容:
    1. `CMakeLists.txt` の `obpm` / `obpm_cuda` に `OpenMP::OpenMP_CXX` を追加
    2. **決定性の確保** — 有効化しただけでは実行ごとに結果が変わり
       `wlsweep_check` が落ちた。原因は 2 つあり両方を修正:
       - 集約が `#pragma omp atomic` で、スレッドの加算順が実行ごとに変わる
         → スレッド番号順の加算に変更
       - 集約に寄与するループが `schedule(dynamic)` で、各スレッドが担当する
         行が実行ごとに変わり部分和の項の集合が変化する
         → `schedule(static)` に変更 (行あたりの計算量は一定なので不利なし)
  - 効果 (4 コア、`taskset` で実 CPU 数を制御して実測):

    | ケース | 1 CPU | 4 CPU | 向上 |
    |---|---|---|---|
    | 近軸 400x400x100 | 6.47s | 3.43s | 1.89x |
    | 広角 400x400x100 | 10.66s | 4.38s | 2.44x |
    | 半ベクトル slab | 3.26s | 1.43s | 2.28x |

  - 検証:
    - 再現性: 同一入力を 3 回実行し `spectrum.csv` が完全一致、
      HDF5 も**全データセットがビット一致** (md5 差はコンテナ内部バイトのみ)
    - `ctest` 9 本通過 (`wlsweep_check` = 掃引と単独実行の完全一致を含む)
    - fiber 回帰 `output power = 3.122518e+02` がスレッド数 1/1/3 で不変
    - `data/` 全 18 サンプルが正常終了
    - CUDA 12.0 コンパイル検証済み
  - 既知の制約: スレッド数が変わると電力集約の部分和の個数が変わるため
    `bpm_ixz.csv` の最終桁が動く (1 スレッド `71567bae...` /
    3 スレッド `22d46894...`)。`output power` の 7 桁は不変。
    md5 での回帰比較は同一スレッド数同士で行うことを CLAUDE.md /
    `.claude/rules/testing.md` に明記した。
    完全なスレッド数非依存にするには行ごとの部分和配列を用意して
    固定順で総和する必要があり、別途検討とする。

- [x] **`/trace` の power/peak が数値ノイズに拡大表示される** ✅ 対応済み
  - 場所: `tools/plot_ixz.py`
  - 現状 (対応前): 縦軸が `1e-15 + 3.463e-11` のようなオフセット表示になり、
    実際は相対 2e-4 の平坦な線が激しいギザギザに見えていた。
  - 対応内容: power / peak を入口値で正規化し、0 を含む縦軸で描く
    (伝搬損失 P(z)/P(0) として読める形にする)。`obpm_post` 側は元から
    縦軸に 0 を含めるため変更不要。

---

# 第 10 回: 物理 — 屈折率分布が y に半セルずれていた (Yee 格子 ID の流用)

- [x] **BPM の屈折率分布が界の座標に対して y に半セルずれていた** ✅ 対応済み
  - 場所: `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu`
  - 現状 (対応前): BPM は材料 ID を FDTD の `iEx` から読んでいたが、`iEx` は
    Yee 千鳥格子の **(Xc, Yn, Zn)** (y と z は節点) でサンプリングされる
    (`sol/setupId.c:137`)。一方 BPM の界の座標は **(Xc, Yc)** (セル中心)。
    つまり屈折率分布だけが y に半セルずれていた。
  - 実測 (fiber_modes, 90x90 格子, 円形コア r=4.1um):
    - メッシュ Xc/Yc は完全対称 (1e-21) なのにコア形状は上下反転と 48 セル不一致
    - コア重心 y = +0.167um = ちょうど dy/2
    - 実際のマスクは (Xc, Yn) サンプリングの予測と**完全一致** (476 セル)。
      正しい (Xc, Yc) なら 468 セル・非対称 0
  - 影響: 円形ファイバで centroid_y ≠ 0 / width_x ≠ width_y、`symmetry = y` が
    使えない (第 7 回で「y 対称面は要注意」と文書化していた制約の正体)
  - 対応内容: セル中心 (Xc, Yc, Zc) で直接ラスタライズするヘルパ
    `bpmIdPoint` / `bpmIdSlice` を追加 (setupId() と同じ描画順 = 後の geometry が
    上書き・同じ既定値 id 0・同じ eps)。BPM 内の全 iEx 参照 (n_0 自動検出・
    励振モード解析・近軸 n_in・拡張 n2・テーパ/ツイスト補間・TPA・n_out) を
    置き換えた。CPU / CUDA 両方に同一実装。z も節点 Zn ではなくセル中心 Zc で
    サンプリングする (z 不変構造では同一、階段構造では境界がセル中点になる)。
  - 検証:
    - 対称性の回復: 上下反転不一致 48 → **0**、コア重心 (0, 0)、
      centroid_y ~1e-13 m、width_x/width_y 終端 4.7739/4.7729um (差 0.02%)。
      マスクは理想の (Xc, Yc) ラスタライズと**厳密一致**
    - `symmetry = y` が全領域のちょうど 1/2 (1.561253e+02 = 3.122506e+02 / 2) に
      なることを確認 → 第 7 回の y 対称面の制約を解消 (ReadMe とサンプルの
      注意書きを更新)
    - 解析解: LP01 neff = 1.447135 (厳密解 1.447167 と 3.2e-5、CI 許容 ±5e-4 内)、
      チルト結合率 0.9454 vs 解析値 0.9440 (0.15%、修正前 0.18% から改善)
    - ctest 9 本通過 (ONN 解析解 / モードビート理論値 / 波長掃引一致を含む)
    - `data/` 全 18 サンプル正常終了。CUDA 12.0 コンパイル検証済み
  - **基準値の更新** (屈折率分布が変わるため参照値が動く):
    - fiber: output power 3.122518e+02 → **3.122506e+02** (スレッド数 1/2/4 で不変)
    - taper_twist: 2.258562e+02 → 2.258039e+02 (CI 窓 [220,230] 内)
    - fiber_symmetry: 1.561259e+02 → 1.561253e+02 (CI 窓 [155.0,157.5] 内)
    - fiber_modes: ガウシアン T 0.99988 → 0.99987、eta_1 0.9938 → 0.9944、
      チルト eta_1 0.9457 → 0.9454
    - CI の grep・CLAUDE.md・AGENTS.md・サンプルコメントを一括更新した

---

# 第 11 回: 機能追加 — 屈折率分布の直接入力 (ripfile)

- [x] **任意の屈折率分布を与えられない (geometry プリミティブのみ)** ✅ 対応済み
  - 場所: `include/obpm.h` / `sol/input_data.c` / `sol/solve_bpm.cpp` /
    `cuda/solve_bpm.cu` / `data/sample/grin.ofd` / `tools/make_grin_rip.py`
  - 現状 (対応前): 上流 BPM-Matlab は RIP (屈折率分布) を任意の行列で与えられる
    のに対し、移植では OpenFDTD の geometry プリミティブ経由に限定されていた。
    GRIN のような滑らかな分布は階段近似 (fiber_gi_mmf.ofd の 8 層) しか
    できなかった。上流比の実装漏れ。
  - 対応内容: `ripfile = <path>` キーワードを追加。
    - `.csv` : 2D (Ny 行 x Nx 列, 実数 n)。z 不変
    - `.h5`/`.hdf5` : データセット `/rip/n`。2D または 3D (Nz x Ny x Nx)
    - 寸法はメッシュと厳密一致 (不一致は期待寸法つきエラーで停止)
    - 相対パスは入力 .ofd のディレクトリ基準でも解決 (`InputPath` グローバルを
      追加し main で設定。GUI からの起動を想定)
    - 実装は屈折率スライス構築を `bpmNSlice` (rip があればそれ、無ければ
      材料 ID から) に一本化。全 n 参照サイト (n_0 検出・励振/モード解析・
      近軸 n_in・拡張 n2・テーパ/ツイスト補間・n_out) が共通経路を通る。
      TPA の β は従来どおり geometry の材料 ID (rip とは独立、併用可)。
      CPU / CUDA 両対応 (CUDA は 12.0 コンパイル検証のみ)
  - 検証:
    - **後方互換**: ripfile 未指定で fiber の出力が main と**ビット一致**
      (output power 3.122506e+02、bpm_ixz.csv md5 同一スレッド数で一致)
    - **解析解 (2D CSV)**: 放物型 GRIN `n(r) = 1.47*sqrt(1-2*0.02*(r/10um)^2)`
      にオフセット入射 (3um) したビーム重心の自己集束ピッチが、理論値
      Λ = 2πa/√(2Δ) = 314.16um に対しコサインフィットで 315.60um
      (**誤差 0.46%**)。放物分布では近軸ビームが厳密に調和振動するため、
      これは実装の直接検証になる
    - **3D HDF5**: fiber.ofd の geometry と同じ n 値を 3D `/rip/n` で与えた
      実行が、geometry 版と全出力 (Efinal/Ixz/power/n_out) **ビット一致**
    - エラー処理: ファイル無し・要素数不一致で期待寸法つきメッセージを出して停止
    - ctest 9 本通過。CI に GRIN ピッチ判定 (±2%) のスモークを追加 (Linux/macOS)

# 第 12 回: 物理バグ — モードソルバの導波判定が参照屈折率 n0 と比較していた

- [x] **GRIN (n0 = 軸上最大屈折率) でモードが 1 本も見つからない** ✅ 対応済み
  - 場所: `bpm/modes.cpp` / `include/bpm/wabpm.h` / `sol/solve_bpm.cpp` /
    `cuda/solve_bpm.cu`
  - 現状 (対応前): 導波判定のしきい値が `v0 = n0^2` (参照屈折率)。n0 は
    位相基準にすぎず、GRIN のように n0 = 軸上最大値と置く入力では
    neff < n0 が常に成り立つため、導波構造があっても
    「modes : 0 / 1 converged」となった (grin.ofd + modes = 1 で確認)。
    solve_bpm 側の励振ゲート `if (nmax > n0)` も同じ誤りで、
    launch = mode 自体がスキップされた。
  - 対応内容: しきい値を「計算領域の境界リング上の max Re(n^2)」に変更
    (`wabpm_guided_threshold` を bpm/modes.cpp に新設し公開)。物理的には
    「クラッド (境界) より速い波は放射モード」という導波条件そのもの。
    対称境界 (symx/symy) の鏡像エッジ (ix=0 / iy=0) はリングから除外。
    虚軸ステップ幅 dz の見積り (mu_max) も同じしきい値を使う。
- [x] **launch = mode ブロックの Wm.symx / Wm.symy が未初期化 (UB)** ✅ 対応済み
  - 場所: `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu` (launch = mode ブロック)
  - 現状 (対応前): モード解析 (`modes =`) 側は初期化していたが、
    launch = mode 側の `wabpm_params Wm` はスタック値のまま
    `wabpm_find_modes` に渡していた (対称境界と組み合わせると不定動作)。
  - 対応内容: 両ファイルの launch ブロックで `Wm.symx = BPM.symx` /
    `Wm.symy = BPM.symy` を明示。CPU / CUDA 鏡写し
    (CUDA は 12.0 コンパイル検証のみ、実機未検証)。
  - 検証:
    - **解析解 (GRIN LG00)**: 放物分布の基本モード neff = n0 − √(2Δ)/(a k0)
      = 1.465066 に対し、grin.ofd + modes = 1 で **neff = 1.465062
      (誤差 4e-6)**。対応前は 0 本 (検出不能) だった
    - **回帰**: fiber 3.122506e+02 不変 / fiber_modes.ofd neff 1.447135・
      eta_1 0.999265・output power 3.100507e+02 不変 / ctest 9 本通過
      (mode_beat・wlsweep_check 含む)
    - fiber_mode.ofd (launch = mode) の neff は 1.447167 → 1.447135 に変化
      (dz の見積り変更による収束点の差)。厳密解 1.447167 との誤差は
      3.2e-5 で許容 (±5e-4) 内。modes = 経路の値と一致するようになった
    - CI: GRIN スモークに neff 判定 (解析解 1.465066 ± 5e-4) を追加。
      判定退行 (n0 比較に戻ると neff 行が消える) を検知する

# 第 13 回: 機能追加 — PML 吸収境界 (複素座標伸長)

- [x] **横方向境界の反射が非常に大きい (端部吸収体がほぼ効いていない)** ✅ 対応済み
  - 場所: `include/obpm.h` / `sol/input_data.c` / `bpm/FDBPMpropagator.c(.cu)` /
    `bpm/wabpm.cpp(.cu)` / `include/bpm/wabpm.h` / `include/bpm/bpm_prototype.h` /
    `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu` / `tests/test_pml.cpp` /
    `data/sample/pml_tilt.ofd`
  - 現状 (対応前): 境界処理は BPM-Matlab 由来の振幅 multiplier
    `exp(-dz*dist^2*alpha)` のみ (alpha = 3e14 固定・幅は領域の 5% 固定)。
    µm スケールの領域では最外セルでも 1 ステップあたり exp(-6e-4) にしかならず、
    **実質的に吸収していない**。15° 傾けたガウシアンを側壁へ入射させると
    重心が壁で折り返し、入射電力の **73%** が領域内へ反射して戻る
    (壁の無い広領域の参照計算と内部窓の残留電力を比較して定量化)。
    ユーザーが強度を調整する手段も無かった。
  - 対応内容: `pml = <width[m]> [<R0>]` を追加 (省略時は従来動作)。
    横方向の微分を `∂/∂x -> (1/s(x))∂/∂x`、`s(x) = 1 - i*sigma(x)` と伸長する。
    位相規約が `exp(-i k z)` のため外向き波は層内で `exp(-|kx|∫sigma dx)` で減衰し、
    屈折率を変えないので垂直入射でも不整合反射が生じない。
    `sigma(d) = sigma_max (d/W)^3`、`sigma_max = -(m+1)ln(R0)/(2 k0 n0 W)` (m = 3)。
    - 実装は面ごとの係数 `gm[i] = 1/(s(cent_i) s(face_{i-1/2}))`,
      `gp[i] = 1/(s(cent_i) s(face_{i+1/2}))` を横方向ラプラシアンの各面に掛ける形。
      近軸カーネル (float) は `P->pml*` 配列、拡張カーネル (double) は
      `wabpm_params::g*` 経由。**未指定時は NULL でスカラー係数のまま**
    - 近軸カーネルは毎ステップ `fieldCorrection = sqrt(precisePower/EfieldPower)` で
      場を再正規化するため、そのままでは PML の吸収が打ち消される。
      PML 使用時は `precisePower` を実際の場の電力に同期させる (TPA と同じ手当)
    - PML 指定時は従来の振幅吸収体を無効化 (multiplier = 1)
    - 対称境界の鏡像面側には PML を置かない
    - CPU の近軸/拡張 **両経路** と CUDA 版 (両カーネル + デバイス転送) に実装
  - 検証:
    - **後方互換**: `pml` 未指定で `data/` + `data/sample/` の**全 23 サンプル**の
      HDF5 全データセットが変更前と**数値完全一致** (最大絶対差 0)
    - **境界反射 (壁なし参照との比較)**: 15° 入射で
      従来吸収体 = 入射電力の **73%** が反射、`pml = 4e-6` = **9.5e-08** (近軸)、
      **1.6e-09** (広角パス)。出口電力比も 0.982 → 7.67e-05
    - **理論との一致**: 往復電力反射率は連続体の理論式 `R = R0^(2 sinθ)` に沿って
      下がる (R0 = 1e-4 で実測 9.7e-3 / 理論 8.5e-3)。R0 = 1e-20 付近で
      離散化由来の反射床 (~1e-7) に飽和する (PML 一般の性質)
    - **単体テスト** `tests/test_pml.cpp` (ctest `pml_unit`) を追加:
      伸長なし (sigma = 0) のビット一致 / 反射 5.95e-09 (Dirichlet 境界は 0.752) /
      理論式との比 0.64 (許容 1/3〜3)
    - 併用確認: `symmetry` (鏡像面に PML を置かない) ・`taper`/`twist` ・
      `modes` (モードソルバは PML 非適用、neff 不変) で正常終了
    - ctest 10 本通過。CI に PML スモーク (出口電力 < 0.1) を 3 OS 分追加
    - CUDA は CUDA 12.0 でのコンパイル検証のみ (GPU 実機なし、実行検証は未実施)

# 第 14 回: 性能 — 既定ビルドが -O0、かつ BPM が FDTD 専用セットアップを実行していた

プロファイリング (gprof + callgrind) からのボトルネック特定。

- [x] **`CMAKE_BUILD_TYPE` 未指定 = 最適化なし (-O0) でビルドされていた** ✅ 対応済み
  - 場所: `CMakeLists.txt` / `ReadMe.md` / `CLAUDE.md` / `AGENTS.md`
  - 現状 (対応前): CMakeLists は既定のビルドタイプを設定しておらず、
    ReadMe が案内する `cmake -S . -B build` には `-DCMAKE_BUILD_TYPE` が無い。
    GCC/Clang はこの場合 **最適化フラグ無し (-O0)** でコンパイルするため、
    利用者の既定ビルドは CI (Release) の 2.4〜2.7 倍遅いバイナリだった
    (実測: fiber 0.76 → 0.28 秒、slab_polarization 51.5 → 21.1 秒)。
  - 対応内容: 単一コンフィグジェネレータで `CMAKE_BUILD_TYPE` 未指定なら
    Release を設定 (マルチコンフィグ = VS / Ninja Multi-Config は従来どおり)。
    configure 時にその旨を message で表示する。
  - 検証: `-O0` ビルドと Release ビルドの HDF5 出力が**ビット一致** (最大絶対差 0)。
    速度差のみで数値は変わらない。
- [x] **BPM が使わない FDTD 専用セットアップを毎回実行していた** ✅ 対応済み
  - 場所: `sol/setup.c` (`setup_bpm()` 新設) / `include/obpm_prototype.h` /
    `src/sol_Main.cpp` / `src/cuda_Main.cu` / `sol/setupDispersion.c`
  - 現状 (対応前): `setup()` が Yee 格子の材料 ID ラスタライズ (`setupId`)・
    分散性材料テーブル (`setupDispersion`)・吸収境界係数 (Mur/PML) を必ず構築して
    いたが、これらを参照するのは FDTD 専用コード (`efeed` / `update*` / `setupMur*` /
    `setupPml*` / `setup_vector`) だけで、BPM は一切使わない
    (BPM の屈折率はセル中心で独自にラスタライズする)。
    gprof では `setupDispersion` 16.7% + `ingeometry` 13.5% + `setupDispersion_id`
    4.8% + `NodeE_c/NodeH_c` 7.4% と、実行時間の約半分を占めていた。
  - 対応内容: BPM 用の `setup_bpm()` を新設し、時間刻み・材料係数・メッシュ係数・
    DFT 係数のみを構築する。あわせて `setupDispersion` に「分散性材料 (type = 2) が
    無ければ全格子走査をしない」早期終了を追加した (FDTD 側にも効く)。
- [x] **遠方界用の閉曲面を obpm.out 不要時にも準備していた** ✅ 対応済み
  - 場所: `sol/outputChars.c` / `include/obpm_prototype.h` / 各 main
  - 現状 (対応前): `outputChars()` が常に `alloc_farfield` / `setup_farfield` を
    実行していた。Surface 配列を読むのは `writeout` (obpm.out) と遠方界計算だけで、
    `-no-fdtd-out` 指定時は誰も参照しない。
  - 対応内容: `outputChars(FILE *, int farfield)` に引数を追加し、BPM の main は
    `fdtd_out || IPlanewave` を渡す (FDTD 系 main は従来どおり 1)。
  - 検証: obpm.out を書く場合の内容は **md5 一致** (バイト単位で不変)。
    `-no-fdtd-out` 時の obpm.log の内容も不変 (差分は日時と CPU 時間のみ)。
- 全体の検証:
  - `data/` + `data/sample/` の**全 24 サンプル**で HDF5 の全データセットが
    変更前と**数値完全一致** (最大絶対差 0)、obpm.out は md5 一致
  - 決定論的な命令数 (valgrind callgrind, 同一 Release ビルド同士):
    fiber 4.939e9 → 3.164e9 (**-36%**)、slab_polarization (200 步) 4.923e9 →
    2.921e9 (**-41%**)。壁時計はコンテナのノイズが大きいため命令数で評価した
  - ctest 10 本通過 (総実行時間 88 秒 → 12 秒)
  - 試したが**採用しなかった**最適化: `adi_step` の作業バッファをステップ間で
    使い回す案は命令数 -0.45%・ページフォルト同数で効果が無く、共有可変状態が
    増えるだけなので撤回した
  - CUDA / MPI 版は main の 1 行 (`setup_bpm()` / `outputChars` の引数) のみの
    変更。今回の環境には CUDA/MPI ツールキットが無いためローカルでの
    コンパイル検証はできておらず、CI の build-cuda / build-mpi で確認する

# 第 15 回監査: モードソルバの数値的健全性 (半ベクトルの解析解検証ギャップから発覚)

前回 (第 14 回) 以降の main の変更は Windows CUDA/MPI ビルド対応・MPI HDF5 の
集団書き込み・CUDA 収束履歴の修正で、いずれも FDTD 側。マーカー走査はコード 0 件
(既知の `wlsweep` CUDA 未対応の警告のみ。第 23 回で解消)。キーワード × パスの対応表は
CPU/CUDA で参照フィールドが完全一致することを確認した。

## 検証ギャップ (監査で見つけた出発点)

- [x] **半ベクトル (Stern) 差分が界面のある構造で解析解と比較されていなかった** ✅ 対応済み
  - 現状 (対応前): `test_wabpm` の検証は「一様媒質でスカラーに帰着すること」のみ。
    `data/slab_polarization.ofd` も界面での振幅比をコメントに書いてあるだけで、
    TE/TM の実効屈折率を分散方程式と比べる定量検証が無かった。
  - 対応内容: `tests/test_modes.cpp` に `test_slab_te_tm` を追加。対称スラブの
    厳密解 (TE: u tan u = γa / TM: u tan u = (n1/n2)² γa) と比較する。
    y 不変スラブを 2D で解いた際の y 閉じ込め分は、離散ラプラシアンの固有値
    `-(4/dy²)sin²(π/(2(Ny+1)))` を差し引いて厳密に補正する。

## この検証を通す過程で見つかった 3 つの不具合 (いずれも対応済み)

- [x] **モードソルバの条件数が参照屈折率 `refindex` に依存し、スプリアス格子モードへ
      収束することがあった** ✅ 対応済み
  - 場所: `bpm/modes.cpp` (`wabpm_find_modes`)
  - 現状 (対応前): 虚軸伝搬の増幅率は Cayley 写像 (1+aμ)/(1−aμ) で、|aμ|≫1 の
    高周波格子モードを減衰させない (絶対値が 1 に漸近する)。屈折率項
    k0²(n²−n0²) があるため、n0 をコアとクラッドの中間に取ると「x 方向 Nyquist
    モード」の増幅率が導波モードを上回る。n1=2.0/n2=1.0 のスラブに
    `refindex = 1.5` を与えると **neff² = −372 のスプリアス状態**に収束していた
    (ユーザーには「modes : 0 / 1 converged」としか見えない)。
  - 対応内容: `wabpm_find_modes` の内部で参照屈折率を境界 (クラッド) の屈折率に
    取り直す (虚軸ステップ幅 a は呼び出し側の意図を保つよう dz を再計算)。
    neff 自体は n0 に依らない量なので物理は変わらない。
- [x] **導波判定のしきい値が「境界リング全体の最大値」で、コアが境界に接する構造を
      棄却していた** ✅ 対応済み
  - 場所: `bpm/modes.cpp` (`wabpm_guided_threshold`)
  - 現状 (対応前): y 不変のスラブ導波路 (コアが y の上下端に達する) では
    しきい値がコア屈折率になり、正しいモードまで放射状態と判定していた
    (`data/slab_polarization.ofd` が該当)。
  - 対応内容: **辺ごとに最大値を取り、その最小値**をしきい値とする。クラッドが
    4 辺を囲むファイバ等では従来と同じ値になる。
- [x] **虚軸伝搬の ADI 分離誤差が格子細分化で悪化していた (格子収束しない)** ✅ 対応済み
  - 場所: `bpm/modes.cpp` (`wabpm_find_modes` の反復)
  - 現状 (対応前): 虚軸ステップ幅は `a·mu_max ≈ 0.5` で決めており、格子に依らない。
    ADI の分離誤差は O(a² Px Py) で Px ~ 1/dx² なので、**dx を細かくするほど
    誤差が増える**。スラブ TE の neff は dx = 25nm で 1.6668、6.25nm で 1.6398 と
    解析解 1.6742 から離れていった。
  - 対応内容: 反復を 2 段階にした。段階 1 は従来のステップ幅 (速い選択)、
    段階 2 は格子スケール `a = 1/(4/dx² + 4/dy²)` で仕上げる。高周波成分が確実に
    減衰し、分離誤差も小さくなる。段階 1 が導波条件に届かなくても段階 2 を試す
    (半ベクトルの高コントラスト構造は段階 1 でスプリアスに落ちてから復帰する)。
  - 検証:
    - **解析解との格子収束**: スラブ TE/TM の neff 誤差が
      dx=25nm : TE 9.8e-4 / TM 1.6e-3 → dx=12.5nm : 2.5e-4 / 4.0e-4 →
      dx=6.25nm : 6.1e-5 / 1.0e-4 と **O(dx²) で解析解に収束**する。
      対応前は TM が全解像度で 0 本、TE は細かくするほど誤差が増えていた
    - **偏波分離**: TE−TM = 0.31576 (解析解 0.31639) を再現 (誤差 6.3e-4)
    - **既存の回帰**: fiber (3.122506e+02) 等 24 サンプル中、変化したのは
      モード関連 4 件のみで、いずれも精度向上:
      fiber_modes neff 1.447135 → **1.447140** (厳密解 1.447167)、
      eta_1 0.999265 → **0.999709**、fiber_mode の出力電力 (モード整合励振の
      電力保存) 9.999858e-01 → **9.999873e-01**、grin は 1.465062 で不変
    - ctest 10 本通過 (総実行時間 10 → 17 秒)。CI に高コントラストスラブの
      モード判定 (neff 1.673451 ± 3e-3) を追加
    - CUDA 版はモード解析を CPU 側で行う構造のため、この修正が自動的に効く
      (カーネル変更なし)

# 第 16 回: 物理検証 — 方向性結合器の結合長 (弱導波の高次モードが見つからない)

`data/fiber_coupler.ofd` (同一 2 コアの方向性結合器) には「z = 500um でコア 2 に
6 割移る」という実測値しか無く、結合長の解析的な検証が無かった。超モード理論
(Lc = λ / (2 (n_even − n_odd))) で照合しようとしたところ不具合が判明した。

- [x] **弱く導波する高次モード (結合器の奇超モード) がモードソルバで見つからない** ✅ 対応済み
  - 場所: `bpm/modes.cpp` (`wabpm_find_modes` 段階 1) / `bpm/wabpm.cpp`
    (`wabpm_imagdist_step_be` 新設) / `include/bpm/wabpm.h`
  - 現状 (対応前): `modes = 2` で「1 / 2 converged」。奇超モードの反復が
    neff² = 0.0149 のスプリアス格子モードに収束していた。第 15 回で見つけた
    Cayley 写像の病理 ((1+aμ)/(1−aμ) は |aμ| ≫ 1 の高周波モードを減衰させない) が、
    高コントラストに限らず **μ = k0²(neff² − nclad²) が小さい弱導波モード**でも
    起きる (屈折率項による増幅が導波モードの増幅を上回る)。第 15 回の段階 2
    (格子スケールの仕上げ) は増幅が遅く、4000 反復の打ち切りまでに復帰できなかった。
  - 対応内容: 段階 1 (選択) を後退オイラー (1 − aP)⁻¹ に変更。増幅率 1/(1 − aμ) は
    高周波格子モード (μ ≪ 0) を a が大きくても確実に減衰させ、μ の大きい順に
    増幅する。段階 2 (仕上げ) は従来どおり格子スケール a の Cayley で、
    後退オイラーの分離誤差を取り除く (後退オイラー単独だと Lc が 761um と 9% 偏る)。
  - 検証:
    - **伝搬との一致**: 6mm 伝搬のコア 2 電力割合を最小二乗でフィットした
      Lc = 833.0um に対し、超モードから予言した Lc = 832.4um (**差 0.07%**)
    - **結合モード理論**: Snyder & Love の κ = (√(2Δ)/a)(U²/V³)K0(WD/a)/K1(W)² から
      Lc = 860.4um (弱結合近似。差 3.2%)
    - **孤立コアとの整合**: 超モード平均 1.445843 と LP01 厳密解 1.445872 (差 2.9e-5)
    - **既存の回帰**: 全サンプルでモード neff は 6 桁不変 (fiber_modes 1.447140 /
      grin 1.465062 / slab 1.673451 / mode_superposition 1.457610・1.457340)。
      output power が動いたのは fiber_mode / fiber_modes の 7 桁目のみ
    - `tests/test_modes.cpp` に `test_coupler_supermodes` を追加 (2 本検出・x の偶奇
      対称性・平均 neff・CMT との比)。**旧実装では「nFound = 1」で失敗**することを確認
    - ctest 10 本通過。`data/fiber_coupler.ofd` に `modes = 2` と上記の期待値を記載
    - CUDA 版はホスト側の `bpm/modes.cpp` / `bpm/wabpm.cpp` をリンクしているため
      本修正が自動的に効く (カーネル変更なし)

# 第 17 回: 物理検証 — 傾いたビームの横変位 (広角 BPM) が CI で判定されていなかった

- [x] **広角 (Pade(1,1)) の検証値がサンプルのコメントにあるだけだった** ✅ 対応済み
  - 場所: `data/tilt_wideangle.ofd` / `.github/workflows/ci.yml`
  - 現状 (対応前): 「近軸は z·sinθ、広角は z·tanθ を再現する」という広角 BPM の
    存在理由そのものが、サンプルのコメントの実測値でしか示されていなかった。
    `wideangle` が効かなくなる退行 (近軸に落ちる) を検出する判定が無かった。
  - 対応内容: CI (Linux / macOS) に重心 <x>(z) の傾きを直線フィットする判定を追加。
    広角は tan(20°)、近軸 (同じ入力で `wideangle = 0`) は sin(20°) と比べ ±2.5%。
    tan/sin = 1.064 なので、広角が近軸へ退行すると tan 比 −7.2% となり検出できる。
  - 検証 (メッシュ収束):
    - dx = 0.125µm / dz = 0.25µm : 広角 −1.41% / 近軸 −1.27%
    - dx・dz を半分 : 広角 −0.42% / 近軸 −0.32% (誤差が約 1/4 = 2 次精度)
    - 近軸の誤差は離散分散 sin(kx dx)/(kx dx) の予言 −1.04% に dz 分を足したものと整合
    - 判定幅 2.5% は実測誤差 1.4% の約 1.8 倍 (離散化誤差の上限として設定)

# 第 18 回: 物理検証 — 既定経路 (近軸カーネル) の曲げ・PML が単体検証されていなかった

- [x] **`bpm/FDBPMpropagator.c` の曲げ (等価屈折率法) と PML に単体テストが無かった** ✅ 対応済み
  - 場所: `tests/test_fdbpm.c` / `tests/test_wabpm.cpp`
  - 現状 (対応前): 曲げの解析解比較 (<x> = z²/(2RoC)) と PML の反射測定は
    広角カーネル (`bpm/wabpm.cpp`) 側にしか無く、利用者が最も使う既定の近軸
    カーネル (applyMultiplier 内の曲げ変換、PML の面係数と電力簿記の同期) は
    サンプル実行でしか確かめていなかった。
  - 対応内容: `test_fdbpm.c` に 2 件追加。
    - 曲げ偏向 : n_bend = n0·exp(x/RoC) で <x>(z) = z²/(2RoC) (Ehrenfest)。実測 −0.75%
    - PML 反射 : 15° 傾けたガウシアンを側壁へ入射し、x を 4 倍に広げた壁なし参照と
      内部窓の残留電力を比べる。R_pml = 1.05e-7 (solve_bpm 経由の実測 9.5e-8 と整合)、
      PML 無し (Dirichlet) は 0.747。fieldCorrection による再正規化が PML の吸収を
      打ち消す退行があれば R_pml が 0.7 程度になり検出できる
- [x] **広角カーネルの曲げテストが許容 2% ぎりぎり (−1.99%) で通っていた** ✅ 対応済み
  - 現状 (対応前): dx = dy = 1.5µm (ビーム半径 w0 = 8µm の約 1/5) と粗く、
    離散化誤差だけで許容の上限に達していた (環境差で落ちうる)。
  - 調査: メッシュ収束を確認。dx を半分にすると −2.23% → −0.75% (約 1/3)、
    dz を半分にしてもほぼ不変 → **横方向の離散化誤差**でカーネルの不具合ではない。
    領域幅 (144µm / 288µm) は結果に影響しない。
  - 対応内容: 許容は緩めず、格子数はそのままで領域幅を半分にして dx = 0.75µm に
    した (計算コスト不変)。広角 −1.99% → −0.50%、近軸 −0.75%。
- ctest 10 本通過 (fdbpm_unit は 0.24 → 15 秒。PML の参照計算と曲げが主)

# 第 19 回: 半ベクトルの高次モード (2 モードスラブの TE1 / TM1)

- [x] **残件「半ベクトルモードの随伴直交化」(第 5 回 #7, 低/中)** ✅ 精査の結果「対応不要」
  - 懸念: 半ベクトル (TM, Stern 差分) の演算子は非エルミートなので、Gram-Schmidt の
    通常内積での減次 (deflation) では高次モードが不正確になる可能性があった。
  - 精査: 2 モードスラブ (n = 2.0/1.0, 2a = 0.8µm, V = 2.81) の奇モードを分散方程式
    (TE1: −u cot u = γa / TM1: −u cot u = (n1/n2)² γa) と比較した。
    TM1 の誤差は dx = 25nm : +1.74e-3 → 12.5nm : +4.3e-4 → 6.25nm : +1.1e-4 と
    **O(dx²) で解析解に収束**し、減次が精度を制限していないことを確認した
    (TE1 も同様に +1.34e-3 → +3.4e-4 → +8.4e-5)。随伴 (左固有ベクトル) による
    直交化は不要と判断する。
- [x] **細かい格子で弱導波の高次モード (TM1) が見つからない** ✅ 対応済み
  - 場所: `bpm/modes.cpp` (仕上げ段の虚軸ステップ幅)
  - 現状 (対応前): 格子スケールの仕上げ (a = 1/(4/dx² + 4/dy²)) は必要な反復数が
    dx⁻² で増えるため、dx = 6.25nm では TM1 が反復上限 4 万回までに収束せず
    「3 / 5」となっていた (20 万回なら収束する = 反復回数の不足)。
  - 調査: 仕上げの a を c 倍にした場合の ADI 分離誤差の上乗せ (TM0, dx=6.25nm) は
    c=4 : +1e-6 / c=8 : +6e-6 / c=16 : +2.4e-5。粗い格子では a² ∝ c²dx⁴ のため
    上乗せが大きく (dx=25nm, c=4 で +2.0e-4)、単純に c を上げると精度が落ちる。
    c = 2 では TM1 が見つからない。
  - 対応内容: 仕上げを 2 段に分けた (段階 2 : c = 16 で速く収束、段階 3 : c = 1 で
    分離誤差を除去)。段階 3 はほぼ収束済みの状態から始まるので短く済む。
  - 検証:
    - dx = 6.25nm で TM1 が 4 万回以内に見つかり 1.198360 (c = 1 で 20 万回回した値と一致)
    - 単一モードスラブの TE/TM・SMF・FMF・結合器の neff は変更前と 8 桁一致
    - 全 24 サンプルでモード neff は不変。output power は fiber_mode /
      fiber_modes の 7 桁目のみ変化
    - `tests/test_modes.cpp` に `test_slab_higher_order` を追加 (x の偶奇と y の節数で
      モードを同定し、TE1/TM1 を分散方程式と比較。許容 3e-3)。ctest 10 本通過

# 第 20 回: obpm_post のスナップショット表示 (残件「/field/frames 対応」の再確認)

- [x] **残件「obpm_post の `/field/frames` 対応」(第 5 回 #5)** ✅ 実装済みだった (台帳の更新漏れ)
  - コミット 9865d27 で対応済み (最大 6 ページに間引いて |E(x,y)|² の等高線を描く)。
- [x] **スナップショットのページタイトルの z が 1 ステップ手前を表示していた** ✅ 対応済み
  - 場所: `post/postbpm.c` / `tools/plot_ixz.py`
  - 現状 (対応前): z を `Zn[0] + idx·interval·dz` で計算していたが、フレームは各ステップの
    伝搬「後」に記録される (ソルバーは `frames_z[f] = trace_z[f·interval]` で書く)。
    fiber.ofd + `frames = 30` で、実際の位置 1 / 31 / 61 µm に対し 0 / 30 / 60 µm と表示。
    また間引きが切り捨てで、7 フレームから 1〜5 と 7 を選び 6 だけ飛んでいた。
  - 対応内容: ソルバーが記録した `/field/frames_z` を読んでタイトルに使う (無い古い
    ファイルだけ `Zn[0] + (idx·interval + 1)·dz` で代用)。間引きは四捨五入。
    `tools/plot_ixz.py` の代替計算 (frames_z が無い場合) も同じずれを直した。
  - 検証: タイトルが frames_z と一致 (1, 31, 61, 121, 151, 181 µm)。frames_z を削除した
    ファイルでも同じ値。plot_ixz.py は代替経路で GIF まで生成。CI (Linux) に
    スナップショットのタイトル判定を追加。ソルバーの出力は不変

# 第 21 回: 物理検証 — テーパ / ツイストの幾何が CI で判定されていなかった

- [x] **座標変換 (taper / twist) の CI 判定が出力電力の範囲だけだった** ✅ 対応済み
  - 場所: `tools/check_taper_twist.py` (新規) / `.github/workflows/ci.yml` /
    `data/sample/taper_twist.ofd`
  - 現状 (対応前): CI は「output power が [220, 230]」と「total 90.00 [deg]」の
    ログ行だけを見ていた。電力は変換の有無にほとんど依らないため、テーパや
    ツイストが効かなくなる退行・回転の向きが逆になる退行を検出できなかった。
    またサンプルの 90 度回転は主軸として +90 / −90 を区別できない。
  - 対応内容: 出口の屈折率分布 /field/n_out_r の 2 次モーメントから主軸角と長辺の
    2σ を求め、ツイスト角 (反時計回りが正) とテーパ後の矩形 (2σ = L/√3) と比べる
    `tools/check_taper_twist.py` を追加。CI (Linux / macOS) で 90 度のサンプルと
    twist を 45 度に書き換えたものの 2 通りを判定する。
  - 検証:
    - 90 度 : 主軸 90.58 度 / 長辺 2σ 2.354um (理論 2.309um, +1.9%)
    - 45 度 : 主軸 45.14 度 / 2.330um (+0.9%)
    - 退行の模擬 : 逆回転 (−45 度) は主軸 135.63 度で FAIL、テーパ無しは長辺 2σ が
      4.629um (+100%) で FAIL になることを確認
    - 判定幅 : 角度 ±2 度は、幅 1um (3 セル) の回転矩形のラスタ化による測定バイアス
      (ステップ数 200/400/800 で 90.58 / 91.04 / 91.28 度と揺れる) の約 2 倍。
      長辺 ±3% は実測 +0.9〜+1.9% から
  - 精査したが対応不要: カーネルは第 iz ステップの断面を `twistPerStep·iz` で回すため
    最終断面は 90·(N−1)/N 度 (N = 200 で 89.55 度) になる。O(dz) のずれだが上記の
    測定バイアスより小さく、変更は上流 (BPM-Matlab) 由来のカーネルの挙動を変えるため
    見送る

# 第 22 回: CI 環境の GCC 更新で FDTD 側のコードがビルドできなくなった

- [x] **`Gline` (double (*)[2][3]) を double * として渡す初期化子がエラーになった** ✅ 対応済み
  - 場所: `sol/solve.c` / `mpi/solve.c` / `post/readhdf5.c`
  - 現状: 2026-10-31 の CI で build-cpu / build-mpi がコンパイルエラーで失敗。
    ランナーの GCC が更新され (GCC 14 以降)、`-Wincompatible-pointer-types` が既定で
    エラー扱いになった。HDF5 出力の配列表 `{"Gline", Gline, ...}` が `double *` の
    フィールドへ `double (*)[2][3]` を暗黙変換していた。手元の GCC 13.3 では警告のみ。
    コード自体は main と同じなので **main も同じ理由でビルドが落ちる状態**。
  - 対応内容: 3 箇所を明示的なキャストに変更 (`(double *)Gline` / `(double **)&Gline`)。
    Gline は連続した NGline*2*3 個の double なので挙動は暗黙変換と同じ
    (`cuda_mpi/solve.cu` は既に `reinterpret_cast<double*>` で同じ扱い)。
  - 検証: GCC 14 で既定エラーになる警告 (`incompatible-pointer-types` /
    `implicit-function-declaration` / `int-conversion` / `implicit-int`) を
    `-Werror` にしてローカルでフルビルドし、エラー 0 件 (修正前は sol/solve.c と
    post/readhdf5.c の 2 件を再現。後者は CI では最初のエラーで止まり未表示だった)。
    fiber の output power 3.122506e+02 不変、obpm_post のページ数不変、ctest 10 本通過。
    mpi/solve.c は MPI 環境が手元に無いため CI の build-mpi で確認する
- [x] **GCC 15 の omp.h が extern "C" の内側で include されてエラーになった** ✅ 対応済み
  - 場所: `include/obpm.h`
  - 現状: Gline の修正後の CI で、CI ランナーの GCC が 15 であることが判明。
    `obpm.h` は `extern "C" {` を開いた後で標準ヘッダと `<omp.h>` を include しており、
    GCC 15 の omp.h は C++ でテンプレートを宣言するため "template with C linkage" で
    C++ ソース (bpm/initfield.cpp ほか) のコンパイルが失敗した。
  - 対応内容: `extern "C" {` を include 群の後ろへ移した (標準ヘッダは自前で C++ に
    対応している。ほかのヘッダ ev.h / obpm_prototype.h / bpm_prototype.h は
    extern "C" の内側で include していないことを確認)。
  - 検証: 手元の GCC 13 / 14 の omp.h にはテンプレートが無く直接は再現できないため、
    テンプレートを含む擬似 omp.h を -I で先に読ませて C++ で obpm.h をコンパイルし、
    修正前は CI と同じ "template with C linkage"、修正後は通過することを確認。
    GCC 14 (g++-14) でフルビルドしてエラー 0 件。ctest 10 本通過、fiber 不変

# 第 23 回: CPU/CUDA パリティ — CUDA 版の `wlsweep` (最後の既知の機能差)

- [x] **CUDA 版 (`obpm_cuda`) が `wlsweep` を警告して無視していた** ✅ 対応済み (⚠ 実機検証のみ未実施)
  - 場所: `cuda/solve_bpm.cu` / `ReadMe.md` / `.claude/rules/cuda.md`
  - 現状 (対応前): `wlsweep = 1` を指定しても CUDA 版は先頭波長だけを計算し、
    `spectrum.csv` を出さなかった (warning は出していた)。キーワード × パスの対応表で
    残っていた唯一の CPU/CUDA 機能差。
  - 対応内容: 従来の `solve_bpm()` 本体を 1 波長分の計算 `solve_bpm_one(…, lambda, iwl, nwl)`
    (戻り値 = 透過率) に切り出し、新しい `solve_bpm()` が CPU 版と同じ規則
    (frequency2 優先、無ければ frequency1) で波長ループを回して `spectrum.csv`
    (lambda_m, frequency_Hz, transmission, `%.6e`) を書く。
    - 本体は元々すべての作業領域 (デバイス構造体・wabpm コンテキスト・モード界・
      HDF5) を関数内で確保・解放していたため、波長ごとに丸ごと呼び直せる。
      屈折率・ADI 係数・PML・励振・モード解析が毎回その波長で組み直されるので、
      CPU 版の `wlsweep_check` が要求する「最終波長の結果 = その波長の単独実行」は
      構造上そのまま成り立つ (取りこぼしの余地が無い)
    - 1 回だけで良い処理は `iwl == 0` に限定: セル幅・不均一メッシュ・無効キーワードの
      ログ、writeout 用の near3d ゼロ配列 (calloc。毎回確保するとリークする)。
      `memfree2_gpu()/memfree3_gpu()` は波長ループの後へ移動
    - 透過率は CPU 版と同じ定義 (伝搬開始時の precisePower を分母、出口 Efinal の
      生の |E|^2 和を分子。powersweep 時は最終掃引点)。ログ行
      `wlsweep %d / %d : lambda = …` / `wlsweep : lambda = … -> T = …` も同一書式
    - `ignored[]` の wlsweep 警告を削除し、tpa/powersweep と同じ「実装済み・実機未検証」の
      note に置き換えた (規約「実装したら『無視される』警告を残さない」)
  - 検証: nvcc 12.0 (CI の build-cuda と同じ Ubuntu パッケージ) で `obpm_cuda` の
    コンパイル・リンクを確認 (エラー 0 件。警告は従来からある `status` 未使用の 1 件のみ)。**GPU 実機での実行は未実施**。
    `wlsweep` 未指定時は nwl = 1 で従来と同じ 1 回呼び出しになり、出力内容は不変
    (ログに追加行なし)。CPU 版のコードは変更なし

# 第 24 回: 新機能 — 完全ベクトル BPM のエンジン (第 1 段: CPU コア + 解析解検証)

- [x] **完全ベクトル BPM (Ex/Ey の交差項結合) が無かった** ✅ エンジンを実装 (ソルバーへの配線は次段)
  - 場所: `bpm/wabpm.cpp` (`wabpm_fv_step` / `wabpm_fv_imagdist_step` / `wabpm_fv_apply_P`)、
    `bpm/modes.cpp` (`wabpm_fv_find_mode`)、`include/bpm/wabpm.h`、`tests/test_fullvec.cpp`、
    `tools/check_fullvector_he11.py`
  - 現状 (対応前): 偏波は半ベクトル (`polarization = x|y`, Stern 差分) まで。Ex と Ey を
    結合する交差項 Pxy / Pyx が無く、高コントラストの 2D 導波路 (細線・空気クラッド)
    の偏波補正や交差偏波成分を表せなかった。
  - 対応内容:
    - 横方向ベクトル波動方程式 ∇²E + k²n²E + ∇(E·∇ln n²) = 0 の x, y 成分を、
      対角ブロック = 既存の半ベクトル演算子 (Ex は x 方向 Stern、Ey は y 方向 Stern)、
      交差項 = 4 隅の中心差分 Σ sx·sy (n²_k/n²_l − 1) E_k / (4 dx dy) で離散化
      (一様媒質で係数が厳密に 0)
    - 時間積分は (1 + dp(D + C)) E' = (1 + dm(D + C)) E を、左辺 (1 + dp D) を従来の
      ADI 分解、交差項を不動点反復 (E'^0 = E) で陰的に扱って解く。収束すれば交差項込みの
      Crank-Nicolson (広角では Pade(1,1)) と同じ離散式。実測 6〜12 回で収束 (相対 1e-12)
    - 既存の `adi_step` を陽的部分 `adi_explicit` と陰的部分 `adi_implicit` に分割
      (Ex / Ey で Stern の方向を変えるため)。既存経路の演算順序は不変
  - 検証 (`tests/test_fullvec.cpp`, ctest `fullvec_unit`, 約 20 秒):
    - 一様媒質 : 近軸・広角とも、Ex / Ey が独立なスカラー伝搬と**ビット一致**
    - HE11 : n1 = 1.45 / 空気, a = 0.5um, λ = 1.55um (V = 2.13) で
      完全ベクトル 1.179163 / ベクトル厳密解 1.176447 (+2.7e-3)。
      半ベクトルは +5.4e-3、スカラーは LP01 (1.225891) 側の 1.227135
    - 偏波補正 : (FV − スカラー)/(HE11 − LP01) = 0.970 (−0.04797 / −0.04944)
    - 交差偏波 : HE11 (x 偏波) の Ey 電力比 1.0642e-2 / 厳密場 (Snyder & Love の HE11
      横電界。界面で E_φ と n²E_r の連続を数値で確認済み) 1.0549e-2 (+0.9%)。
      Ey が x, y の両方に奇 (sin 2φ) であることも 1.9e-14 で確認
    - 縮退 : x 偏波 1.179162967 / y 偏波 1.179133617 (差 2.9e-5 は虚軸伝搬の ADI 分離誤差。
      直接固有値解では厳密に縮退)
    - 近軸のモード伝搬 : n0 = neff で 10um 伝搬して overlap 1.000000、位相から求めた
      neff 1.1791435 = 疎行列の直接固有値解 1.179143 と一致
    - 格子収束 (`tools/check_fullvector_he11.py`, 疎行列の直接固有値解 + サブピクセル平均):
      dx = 0.05 / 0.025 / 0.0125 / 0.00833um で HE11 との差 +1.92e-3 / +1.12e-3 /
      +6.3e-4 / +4.6e-4 と 1 次収束 (外挿値 1.176556, 差 +1.1e-4)。スカラーは LP01 と
      2e-5 以内で一致。斜めの界面で法線成分の連続を x/y 差分でしか表さないため 1 次精度
    - 既存経路の回帰 : `adi_step` 分割後、slab_polarization (半ベクトル)・tilt_wideangle
      (広角)・fiber の HDF5 全データセットが変更前と**ビット一致**。ctest 11 本通過
  - 次段 (未実施): 入力キーワード (`polarization = full [角度]`) → `sol/solve_bpm.cpp` の
    拡張パス (Ex/Ey 2 成分の励振・伝搬・HDF5 出力) → `launch = mode` / `modes` の
    完全ベクトル対応 → `cuda/solve_bpm.cu` (CUDA 版) → サンプルと CI スモーク

- [x] **既存の課題 (今回の検証で発見): 高コントラスト 2D 構造で半ベクトル / 完全ベクトルの伝搬が不安定** ✅ 第 27 回で対応 (`evdamp`)
  - 場所: `bpm/wabpm.cpp` (Stern 差分)
  - 現状: 2D の Stern 演算子 (x 方向 Stern + y 方向標準 + 屈折率項) は非対称で、
    1.45 / 空気の円形コアでは高周波側に虚部 ~3e12 [1/m²] の複素固有値を持つ
    (1D のスラブでは対角相似変換で対称になり固有値は実数)。そのためガウシアン入射の
    伝搬で偽の成長モードが現れる: 100um で電力 ×2.2 (半ベクトル) / ×3.8 (完全ベクトル)、
    広角では発散。クラッド 1.30 (Δn = 0.15) までは電力変化 1% 以内で問題なし。
    モード解析 (虚軸伝搬) と、モード励振の近軸伝搬は影響を受けない。
  - 対策案: 高周波を減衰させる θ スキーム (θ > 0.5)、または固有値が実数になる
    対称化した差分 (重み付き内積で自己共役な離散化) の検討
- [x] **既存の課題 (今回の検証で発見): 広角 (Pade(1,1)) ADI の分離誤差が dz に依らず残る** ✅ 第 26 回で対応 (`wideangle = 2`)
  - 場所: `bpm/wabpm.cpp` (`wabpm_step` の wideangle 経路, スカラーも含む)
  - 現状: 近軸は d± = ±iδ で分離誤差 (dp² − dm²) Px Py = 0 だが、Pade は d± の実部
    1/(4k0²n0²) が dz に比例しないため、毎ステップ i dz/(4 k0³ n0³) Px Py の誤差が残る。
    1.45 / 1.40 のファイバのモードを n0 = 1.40 で伝搬させると、位相から求めた neff が
    −5e-5 ずれる (Pade の理論誤差は −2.7e-7、近軸の理論誤差は +5.9e-5 で実測どおり)。
    dz・格子を変えても同じ値で、モード形も overlap 0.99 程度に崩れる。x 方向だけに
    傾いた一様媒質のビーム (Py ≈ 0) では誤差が小さく、既存の傾きビーム検証は通る。
  - 対策案: 素直な補正 (delta 形式 E' = E + (dm − dp) S⁻¹ P E) は安定性解析で
    t = λ/(4k0²n0²) ≈ −1 の高周波成分が増幅されることが分かったため不採用。
    不動点反復による補正の収束条件、多段 Pade (Hadley) の分離との比較を検討する

# 第 25 回: 新機能 — 完全ベクトル BPM の配線 (第 2 段: 入力キーワード・CPU ソルバー・HDF5・CI)

- [x] **完全ベクトルのエンジン (第 24 回) が入力から使えなかった** ✅ 対応済み (CPU 版)
  - 場所: `include/obpm.h` (`BPM.polAngle`)、`sol/input_data.c`、`sol/solve_bpm.cpp`、
    `cuda/solve_bpm.cu` (警告)、`data/sample/fullvec_nanowire.ofd`、`.github/workflows/ci.yml`、
    `ReadMe.md`、`.claude/rules/cuda.md`
  - 対応内容:
    - 入力 `polarization = full [<偏波角[deg]>]` (BPM.pol = 3、既定角 0 = x)。
      角度が数値でなければ入力エラー。`symmetry` との併用は入力エラー (第 31 回で対応)
      (Ex と Ey で鏡像のパリティが逆になり、交差項の 4 隅も鏡像側を要するため)
    - 励振 : ガウシアン (と高次モード・重ね合わせ) は偏波角で Ex = cos, Ey = sin に分配。
      `launch = mode 0` 単独では完全ベクトルの基本モード (`wabpm_fv_find_mode`) を
      x / y 偏波で求めて cos / sin で合成し、L2 ノルムで入力電力 volt^2 に合わせる
      (beamtilt の位相ランプも両成分へ)。`/metadata/mode_neff` は完全ベクトルの neff
    - 伝搬 : 拡張パスで `wabpm_fv_step` を使用。端部吸収体・TPA (I = |Ex|^2 + |Ey|^2)・
      物理スケーリング (powersweep の P_in 正規化、A_eff)・透過率 (wlsweep) を 2 成分で計算。
      `/field/Ixz`・`Iyz`・`frames`・`/trace/*` の強度は |Ex|^2 + |Ey|^2
    - 出力 : `/field/Efinal_r/_i` は Ex、`/field/Efinal_y_r/_i` に Ey を追加 (full のときだけ)。
      ログに "full-vector : Ey power fraction at z_end"、交差項の反復回数、
      反復が収束しなかったステップがあれば warning
    - CUDA 版 : 未対応。`ignored[]` に追加して実行時 warning を出し、スカラーとして計算
      (ReadMe・`.claude/rules/cuda.md` に「CPU 版のみ」を明記)
  - 検証:
    - サンプル `fullvec_nanowire.ofd` (シリカ細線 n = 1.45 / 空気, a = 0.5um, dx = a/10):
      neff 1.179163 (ベクトル厳密解 HE11 1.176447, +2.7e-3。スカラーのモード 1.227135)、
      Ey 電力比 1.0642e-2 (厳密場 1.0549e-2, +0.9%)、output power 0.9999993 (入力 1)。
      単体テスト `test_fullvec` と同じ値
    - 偏波角 : 90 度で Ey 比 0.98936 (= 1 − 0.01064, 対称性どおり)・neff 1.179134、
      45 度で 0.500
    - 弱導波 (fiber.ofd に `polarization = full`) : Ey 比 1.6e-6、output power 312.2899 /
      半ベクトル x 312.2891 (差 3e-6)。偏波補正は Δ が小さいと消える
    - 後方互換 : main のバイナリと data/ 全 24 サンプルの HDF5 全データセットを比較して
      **ビット一致** (fiber の output power 3.122506e+02 不変)。full 未指定時は Ey の
      バッファを確保せず、強度は std::norm(Ex) + 0.0 で従来値と同一
    - 入力エラー : `symmetry` 併用・角度が数値でない場合を確認
    - CUDA : nvcc 12.0 で `obpm_cuda` のコンパイル・リンクを確認 (警告の追加のみ。実機は未実施)
    - CI (Linux / macOS) に「full-vector BPM」スモークを追加: neff ±4e-3 (HE11 基準)、
      Ey 比 ±5% (厳密場基準)、電力 ±1e-3、偏波角 90 度で Ey 比 > 0.98。ローカルで
      ワークフローの手順をそのまま実行して通過
  - 残り: CUDA 版の完全ベクトル (デバイスの交差項カーネル。第 29 回で対応)、`modes = <n>` の完全ベクトル解析
    (第 28 回で対応)、`tools/plot_ixz.py` / `post/postbpm.c` での Ey 成分の表示 (第 28 回で対応)

# 第 26 回: 広角 BPM の分離誤差の解消 (`wideangle = 2`)

- [x] **広角 (Pade(1,1)) の ADI 分離誤差が dz に依らず残っていた (第 24 回で発見)** ✅ `wideangle = 2` で対応 (CPU 版)
  - 場所: `bpm/wabpm.cpp` (`unsplit_step`)、`sol/input_data.c`、`sol/solve_bpm.cpp`、
    `cuda/solve_bpm.cu` (警告)、`data/sample/tilt_diagonal.ofd`、`tools/check_diagonal_tilt.py`
  - 原因: ADI は Pade(x)·Pade(y) の積を計算するため、√(1+X+Y) の交差項 −XY/4 が抜ける。
    x, y の両方向に傾いた波と、2D に閉じ込められた導波モードで誤差になる。
    x だけに傾いた既存の検証 (`data/tilt_wideangle.ofd`) では現れなかった。
  - 対応内容:
    - (1 + d₊P) E' = (1 + d₋P) E を分離せず、従来の ADI の陰的部分を右前処理にした
      BiCGSTAB で解く (相対残差 1e-10、最大 200 回)。半ベクトル・完全ベクトル (交差項も
      同じ反復に含む)・PML・対称境界は従来と同じ演算子をそのまま使う
    - 内積は行ごとの和を行番号順に足す (スレッド数に依らない)
    - `wideangle = 0|1` の経路は不変。0/1/2 以外は入力エラーにした (以前は 0 以外すべて 1 扱い)
    - ログに 1 ステップの最大反復回数。収束しないステップがあれば warning
    - CUDA 版は未対応。`ignored[]` の warning を出して `wideangle = 1` として計算 (第 29 回で対応)
  - 検証:
    - 斜めチルト (`test_wabpm`, 20 度・方位 45 度) : 重心の傾きが、離散分散と dz の離散化を
      含む解析的な理論値と 分離あり 6.6e-7 / 分離なし 1.1e-6 で一致。分離誤差込みの
      理論値とも合うので、原因の特定が正しいことも確認できる
    - 導波モード (`test_fullvec`, 1.45 / 1.40, 完全ベクトル) : 位相から求めた neff の誤差
      −5.3e-5 → −4.1e-7 (Pade の理論誤差 −2.3e-7)、1 − overlap 1.2e-2 → 3.1e-12
    - 電力 : 1.45 / 空気のスカラーで P/P0 = 1 (5.7e-13)。従来の広角は 0.962 (20um)
    - サンプル (厳密値 0.25737 比) : 近軸 −6.6% / `wideangle = 1` −3.6% / `2` −0.7%
    - 反復回数 : 一様媒質 14 回以下、Δn = 0.05 で約 20、0.15 で約 75、1.45 / 空気で約 100
      (ガウシアン入射, dz = 0.25um。dz を小さくすると増え、収束しなくなる → 第 27 回)。計算時間はサンプルで `wideangle = 1` の約 12 倍 (2.2 秒 / 0.19 秒)
    - 後方互換 : 変更前 (b1a0fae) のバイナリと data/ の全 26 サンプル・1,472 データセットを
      比較して**ビット一致**。ctest 11 本通過
    - CUDA : nvcc 12.0 で `obpm_cuda` のコンパイル・リンクを確認 (実機は未実施)
    - CI (Linux / macOS / Windows) に斜めチルトのスモークを追加。Windows に無かった
      完全ベクトルのスモーク (第 25 回) も追加
  - 残る制約: 高コントラストの半ベクトル / 完全ベクトルで偽の成長モードが出る問題
    (第 24 回のもう一方の課題) は未解決 (→ 第 27 回で対応)。ただし分離誤差による分は減る
    (1.45 / 空気, 20um : 半ベクトル ×3.14 → ×1.14、完全ベクトル ×4.96 → ×1.20)

- [x] **`wlsweep` + `polarization = full` + `launch = mode 0` で前の波長の Ey が残り得た** ✅ 対応済み
  - 場所: `sol/solve_bpm.cpp` (波長ループの先頭)
  - 現状 (対応前): 「完全ベクトルのモードで励振済み」の印 `fvLaunched` を波長ごとに
    戻していなかった。途中の波長でモードが求まらずスカラーのモードへ
    フォールバックすると、偏波角での分配が飛ばされ、前の波長の Ey がそのまま使われる
  - 対応内容: 波長ループの先頭で 0 に戻す。コードの読み合わせで見つけたもので、
    この条件を再現する入力での確認はしていない

# 第 27 回: 高コントラストの偽の成長モードの解消 (`evdamp`)

- [x] **高コントラスト 2D 構造で半ベクトル / 完全ベクトルの伝搬が発散していた (第 24 回で発見)** ✅ `evdamp` で対応
  - 場所: `bpm/wabpm.cpp` (`step_coef` / `delta_step` / `fv_delta_step`)、`bpm/wabpm.cu`、
    `sol/input_data.c`、`sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`、`data/sample/nanowire_evdamp.ofd`
  - 原因: 第 24 回では Stern 差分の性質と考えていたが、演算子そのものの性質だった。
    対称性を厳密に保つ Yee 型の離散化でも、サブピクセル平均をしても、密行列の固有値計算で
    同程度の複素固有値が残る。計算した全ケースで X = (β² − k0²n0²)/(k0n0)² < −1.3、
    つまりエバネッセント領域 (β² < 0) にあり、本来は z 方向に減衰する成分である。近軸 /
    Pade(1,1) がこれを振幅 1 のまま運ぶため、虚部の分だけ成長していた。
    離散化の変更では直らないので、第 24 回の対策案「対称化した差分」は不採用
  - 対応内容:
    - 係数 d± に iβ/(8k0²n0²) を足す。成分 X の減衰は βX²/16 に比例し、導波・小角成分では
      小さくエバネッセント成分では強い (dz に依らない減衰率。θ スキームで θ を dz に
      反比例させて 0.5 に近づけることと同等)
    - 近軸は増分形の ADI (1 + d₊Px)(1 + d₊Py)(E' − E) = (d₋ − d₊) P E で解く。積の形の
      ままでは減衰により分離誤差が 0 でなくなり、導波モードが 10um で 2.1% 減った。
      増分形は P E = 0 のモードを厳密に保ち、実固有値に対し無条件安定
    - `wideangle = 1` (ADI 分離) との併用は同じ理由で入力エラー。`wideangle = 2` とは併用可
    - CUDA 版は近軸を実装 (`k_delta_rhs` / `k_add`、実機未検証の note を表示)。
      広角との併用は warning を出して減衰なしで計算 (第 29 回で対応)
  - 検証:
    - 減衰率 : 一様媒質の固有モードで、近軸・分離しない広角とも解析式と 1e-10 以内で一致
    - 必要な強さ : 固有値から求めた β は半ベクトル 0.034〜0.039、完全ベクトル 0.045〜0.051
      (1.45 / 空気)、クラッド 1.30 で 0.013〜0.015。格子・領域・n0・近軸 / 広角にほぼ依らない。
      伝搬でも完全ベクトルは 0.05 で 240um 以降に再び成長し、0.06 で安定 (予測と一致)
    - ガウシアン入射 300um (完全ベクトル, β = 0.1) : P/P0 = 1.04〜1.09 で成長なし
      (dx = 0.1um)。dz = 0.025 / 0.4um (60 / 300um)、dx = 0.05um (100um) でも成長なし。
      減衰なしでは 100um で 8.4e6 倍 (`test_fullvec`)
    - 導波モード (HE11, n0 = neff) 10um : P/P0 − 1 = 1.5e-6
    - サンプル : 出口の Ey 電力比 1.067e-2 (HE11 の厳密場 1.055e-2, +1.1%)。減衰なしは 0.36
    - 後方互換 : 変更前 (830ccee) のバイナリと data/ の既存 27 サンプル・1,528 データセットを比較して
      **ビット一致**。ctest 11 本通過
    - CUDA : nvcc 12.0 で `obpm_cuda` のコンパイル・リンクを確認 (実機は未実施)
  - 制約: 必要な β は屈折率差に依存する。シリコン細線 (3.48 / 1.44,
    450×220nm) は固有値からの見積もりで半ベクトル 0.03、完全ベクトル 0.4 が必要 (伝搬では未確認)

- [x] **`wideangle = 2` が収束しないとき壊れた界を返していた (第 26 回の不具合)** ✅ 対応済み
  - 場所: `bpm/wabpm.cpp` (`unsplit_step`)、`sol/solve_bpm.cpp` (警告文)
  - 現状 (対応前): 1.45 / 空気で dz を小さくすると (dx = 0.0625um で dz <= 0.05um) 反復が
    発散し、その界をそのまま返していた (1um で電力 1e22)。警告は出るが、対処として
    「dz を小さく」と逆の案内をしていた
  - 対応内容: 収束しないときは残差が最小の反復値を返す (ADI の結果より悪くならない)。
    最大反復回数を 200 → 500 (dz = 0.1um では 276〜309 回で収束する)。警告文を
    「dz を大きく」に修正
  - 検証 : `test_fullvec` に収束しない条件を追加し、P/P0 = 1.0046 (5 ステップ) に収まること

# 第 28 回: 完全ベクトルのモード解析と Ey の図示

- [x] **`modes = <n>` が `polarization = full` でもスカラーのモードを返していた (第 25 回の残り)** ✅ 対応済み (CPU 版)
  - 場所: `bpm/vmodes.cpp` (新規)、`sol/solve_bpm.cpp`、`tests/test_fullvec.cpp`、
    `data/sample/vector_modes.ofd`
  - 対応内容:
    - ブロック Davidson 法で演算子 P の固有値を直接求める。P は自己共役でなくモードが
      直交しないので、従来の虚軸伝搬 + Gram-Schmidt では 2 本目以降が固有関数にならない。
      また縮退・近接 (HE11 の 2 偏波、TE01 / HE21 / TM01) を 1 本ずつの反復では分けられない。
      ADI は前処理だけに使うので、neff に ADI の分離誤差が入らない
    - 縮退した組は Ex の電力比の大きい順に向きを揃える (HE11x, HE11y)。`excite` は縮退していれば
      偏波角で合成し、縮退していなければモード 1 を使う (角度を指定していれば warning)
    - `/modes/mode<i>` に Ex、`/modes/mode<i>_y` に Ey。`/trace/overlap` は Ex, Ey 両成分の内積
    - `launch = mode` は従来どおり (モード 0 のみ完全ベクトル、`wabpm_fv_find_mode`。高次は第 30 回で対応)
  - 検証 (1.45 / 空気, a = 0.8um, V = 3.41, dx = a/16):
    - neff と Snyder & Love の厳密解との差 : HE11 +1.7e-3、TE01 +4.0e-3、TM01 +4.1e-3、
      HE21 +3.1e-3 / +2.6e-3。dx を半分にすると +8.4e-4 / +2.5e-3 / +1.3e-3 /
      +1.2e-3・+3.4e-4 に減る (階段近似の誤差)。HE21 の 2 本の差は正方格子の 4 回対称による
    - 電界の向き : TE01 は方位角成分 99.99%、TM01 は動径成分 99.99%
    - 残差 |Px − μx|/k0² <= 9.3e-10、HE11 の 2 偏波の差 7e-13。a = 0.5um では neff 1.179143477 で、
      第 24 回の疎行列の直接固有値解 1.1791435 と一致
    - モード 1 で励振して 5um 伝搬 : eta_1 = 1.000000、電力比 1.0000
    - 導波する本数 (6) より多い 8 本を要求しても 6 本だけ返る
- [x] **図が完全ベクトルでも Ex だけだった** ✅ 対応済み
  - 場所: `tools/plot_ixz.py`、`post/postbpm.c`
  - 現状 (対応前): 最終断面の |E|² が |Ex|² だけで、`/field/Ixz` や `/trace` (両成分の和) と
    食い違っていた
  - 対応内容: 最終断面を |Ex|² + |Ey|² にし、成分別の図 (`<prefix>_final_xy.png` /
    obpm_post は |Ey|² のページ) を追加。モード図は Ex・Ey・電界の向きの 3 列。
    Ey が無いファイルでは従来と同じ図
- 後方互換 : 変更前 (24702e3) のバイナリと既存 28 サンプル・1,586 データセットを比較して**ビット一致**。
  fiber の図 (PNG) も変更前と同一。ctest 11 本通過
- CUDA : 未対応のまま (従来の warning どおりスカラーで計算)。nvcc 12.0 でのコンパイル・リンクのみ確認

# 第 29 回: CUDA 版の完全ベクトル / 分離しない広角と、GPU 無しでの数値検証

- [x] **CUDA 版が `polarization = full`・`wideangle = 2`・`evdamp` + 広角に未対応だった** ✅ 対応済み (⚠ 実機検証のみ未実施)
  - 場所: `bpm/wabpm.cu`、`cuda/solve_bpm.cu`、`include/bpm/wabpm.h`、`CMakeLists.txt`
  - 対応内容 (アルゴリズム・しきい値は CPU 版 `bpm/wabpm.cpp` と同じ):
    - カーネル `k_cross` (交差項)、`k_apply_P`、`k_lin`、`k_dot_rows` を追加し、交差項の不動点反復
      (`fv_fixed_point`) と BiCGSTAB (`unsplit_step`) をホスト側で制御する。内積は行ごとに
      デバイスで集計してホストで順に足すので、実行ごとに結果が変わらない
    - ホスト側は CPU 版と同じ : 偏波角の分配、完全ベクトルのモード励振、`modes` の完全ベクトル解析
      (`bpm/vmodes.cpp` をリンク)、TPA / 掃引、`/field/Efinal_y_*`・`/modes/mode<i>_y`
    - 「未対応」の warning 3 件を外し、「実装済み・実機未検証」の note にした
- [x] **CUDA 版の数値を確認する手段が無かった** ✅ `tools/cuda_emu/` を追加
  - .cu を g++ でビルドし、カーネルを CPU で順に実行して CPU 版 `obpm` と HDF5 を比較する
    (`python3 tools/cuda_emu/run.py`、CUDA Toolkit 不要)。Linux の CI で実行する
  - デバイスメモリへのホストからの直接アクセスは落ちるようにし、確保直後は NaN で埋める
  - 限界 : スレッド間の競合・実機の丸め (FMA)・性能・メモリ不足は分からない
- 検証:
  - 20 ケース (完全ベクトル 11、スカラー / 半ベクトル 3、近軸 6) で CPU 版との差は、直接解法と
    不動点反復で 8.5e-8 以下 (多くはビット一致)、BiCGSTAB で 2.5e-6 以下 (反復の打ち切りの範囲)、
    単精度の近軸カーネルで 1.5e-5 以下
  - サンプルそのまま (縮小なし) : `data/sample` の 11 本すべてで HDF5 が一致 (最大差 2.1e-5 = `pml_tilt` の単精度の界。
    倍精度の経路は 7.3e-16 以下)。fiber の出力電力 3.122506e+02 も同じ
  - 検出力 : わざと入れた 4 種の誤り (交差項の符号、ホストからのデバイスメモリ参照、初期化漏れ、
    Ey の転送漏れ) をすべて検出することを確認
  - nvcc 12.0 で `obpm_cuda` のコンパイル・リンクを確認。**GPU 実機では未実行**
- [x] **CUDA 版の近軸経路にあった 2 件の誤り (上の比較で発見)** ✅ 修正
  - `pml` 使用時の出力電力 (ログの `output power`) に PML の吸収が反映されていなかった
    (`pml_tilt` で正しくは 3.085e-02 のところ 4.02e+02)。`applyMultiplier` の電力の同期が
    ブロック内のコピーだけを更新していた。本体を更新する `syncPmlPower` を追加。電界・`/trace` は元から正しい
  - `frames = <n> complex` の `/field/frames_r` / `frames_i` に未初期化のメモリを書いていた
    (近軸経路だけ複素電界の格納が抜けていた)
  - どちらも修正前は該当ケースが不合格、修正後は合格になることを確認
- [x] **対称なモードの符号がスレッド数で反転することがあった (第 28 回の `bpm/vmodes.cpp`)** ✅ 修正
  - 振幅が同じ点が複数あり、最大の点が丸めで入れ替わっていた。ほぼ最大の点のうち先頭を基準にした。
    スレッド数 1 と 3 で 6 モードが一致 (差 1.8e-12 以下)

# 第 30 回: 完全ベクトルの高次モード励振

- [x] **`polarization = full` の `launch = mode <m>` が、基本モード以外はスカラーのモードの分配だった** ✅ 対応済み (CPU / CUDA)
  - 場所: `sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`、`data/sample/vector_mode_beat.ofd`、
    `tools/check_vector_mode_beat.py`
  - 現状 (対応前): LP11 などを偏波角で Ex / Ey に分けた界で、TE01 / TM01 / HE21 の混合になり、
    単独のモードを励振できなかった (note は表示していた)
  - 対応内容: `bpm/vmodes.cpp` のモードで励振・重ね合わせする。**番号の意味が変わる** :
    neff 降順の完全ベクトルのモード (0, 1 = HE11 の 2 偏波、2 = TE01 ...)。`mode 0` 単独は不変
    (偏波角が効く)。それ以外で偏波角を指定すると warning。本数が足りなければガウシアン (従来と同じ)
  - 検証 (1.45 / 空気, a = 0.8um):
    - HE11 + TE01 のビート周期 9.6384um、理論値 2 n0 λ/(neff1² − neff2²) = 9.6374um (+0.010%)。
      余弦からのずれは振幅の 0.04%、電力の変動は ±2e-5
    - TE01 (`mode 2`)・HE21 (`mode 5`) 単独で 5um 伝搬し、`/trace/overlap` の該当モードが
      0.999996 / 0.999988 (他のモードは 2e-6 以下)
    - CI (3 OS) に周期の判定を追加
    - CUDA : 模擬実行 (`tools/cuda_emu`) で CPU 版とビット一致。nvcc 12.0 でコンパイルのみ確認 (実機は未実行)

# 第 31 回: 完全ベクトルと対称境界の併用

- [x] **`polarization = full` と `symmetry` を併用できなかった (入力エラー)** ✅ 対応済み (CPU / CUDA)
  - 場所: `bpm/wabpm.cpp`、`bpm/wabpm.cu`、`bpm/vmodes.cpp`、`bpm/modes.cpp`、`sol/solve_bpm.cpp`、
    `cuda/solve_bpm.cu`、`sol/input_data.c`、`data/sample/fullvec_symmetry.ofd`
  - 対応内容:
    - 交差項が x, y の 1 階微分を 1 つずつ含むため、Ex と Ey は鏡像面について必ず逆のパリティになる。
      Ey の対角ブロックは符号を反転し、交差項の隅の点は折り返して符号を掛ける
    - `sym` / `anti` は入射偏波の成分 (0 度なら Ex、90 度なら Ey) の対称性。
      偏波角が 0 / 90 度 (の整数倍) 以外は半領域で表せないので入力エラー
    - モード解析・モード励振は、指定した対称性のモードだけを求める
    - `tpa` と `symmetry` の併用時に「P_in は計算領域内の電力」という note を追加 (スカラーも同じ仕様で、
      全体の電力を与えると強度が 2〜4 倍になる。ReadMe にも明記)
  - 検証:
    - 1 ステップの 1/4 領域と全領域の差 (4 通りのパリティの最大) : 近軸 7.0e-16、`evdamp` 1.3e-15、
      `wideangle = 1` 2.7e-15、`wideangle = 2` 2.6e-10 (反復の打ち切り 1e-10)
    - a = 0.8um の導波モード 6 本が (HE11x) (HE11y) (TE01, HE21) (TM01, HE21) に分かれ、neff は
      全領域と 1e-11 以内で一致 (`tests/test_fullvec.cpp`)
    - obpm 全体で x / y / xy × 偏波角 0 / 90 度 × 励振・方式 7 種を全領域と比較し、界の差は 1e-6 以下
      (`modes = 2 excite` を含む。`tpa` は P_in を 1/2、1/4 にして一致)
    - サンプル : neff 1.179163、Ey の電力比 1.064e-2 で全領域と一致 (4 スレッドで 3.8 秒 → 1.5 秒)。CI (3 OS) に追加
    - 既存 30 サンプル (1,716 データセット) は変更前とビット一致
    - CUDA : 模擬実行で CPU 版と一致 (7.7e-8 以下)。nvcc 12.0 でコンパイルのみ確認 (実機は未実行)

# 第 32 回: 半ベクトルのモード解析

- [x] **`modes = <n>` が `polarization = x | y` でもスカラーのモードを返していた** ✅ 対応済み (CPU / CUDA)
  - 場所: `bpm/vmodes.cpp` (`wabpm_sv_find_modes`)、`sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`、
    `data/sample/semivector_modes.ofd`、`data/slab_polarization.ofd` (期待値の記載)
  - 影響 (対応前): 警告なしで偏波を無視していた。`data/slab_polarization.ofd` (n = 2.0 / 1.0, TM) の neff は
    1.673451 (TE の値) で、TM0 の厳密解 1.355680 と 0.32 違っていた。`launch = mode 0` は半ベクトルで
    求めていたので同じ入力の中でも食い違い、`excite` の励振は伝搬中のモードと合わなかった
  - 対応内容: 完全ベクトル用のブロック Davidson 法を 1 成分にも使えるようにし、伝搬と同じ Stern 差分の
    演算子で解く。Stern 差分の演算子は自己共役でなくモードが厳密には直交しないため、`launch = mode m` (m >= 1)
    も同じ方法に揃えた (従来の直交化との差は小さく、界の 1 − 重なり² で 2e-7 以下)。
    **`polarization = x | y` で `modes` を使う計算の `/modes`・`/trace/overlap`・`excite` の結果は変わる**
  - 検証:
    - `slab_polarization.ofd` の TM0 : 1.357278 → 1.356079 → 1.355780 (dx を半分ずつ) で、厳密解 1.355680
      (y 方向の閉じ込めを含む) へ 2 次で収束
    - 細長いコアの neff を外挿した平板の値 : TM0 +2.3e-4、TE0 +2.1e-4 (`tests/test_fullvec.cpp`)
    - `excite` の overlap : a = 0.8um のシリカ細線で 0.981 → 0.999995、`semivector_modes.ofd` で 0.974 → 1.000000
    - 既存 31 サンプル (1,774 データセット) は、`slab_polarization.ofd` の `/modes`・`/trace/overlap` 以外ビット一致
    - CI : 平板の判定を TM (厳密解) と TE (スカラー、従来の判定) の 2 本にし、`semivector_modes.ofd` を 3 OS に追加
    - CUDA : 模擬実行で CPU 版とビット一致。nvcc 12.0 でコンパイルのみ確認 (実機は未実行)

# 第 33 回: MPI 版 (FDTD) の近傍界の集約

- [x] **`obpm_mpi` を 2 ランク以上で実行すると、`obpm.out` の近傍界 (E / H) に誤った値が入っていた** ✅ 対応済み
  - 場所: `mpi/comm.c` (`comm_near3d`)。CUDA + MPI 版 (`obpm_cuda_mpi`) も同じ関数を使う
  - 原因:
    - 集約先の配列が未初期化で、コピーされない外周のセルに不定値 (桁外れの値・NaN) が残っていた
    - 隣のランクが、計算していない袖の値 (0) で正しい H を上書きしていた (2x2x2 分割で領域内部の H が 0 になる)
  - 影響: `obpm.out` の近傍界と、それを読む後処理。`time_series_data.h5` と `obpm.log` の値は正しかった。
    BPM (`obpm` / `obpm_cuda`) は MPI を使わないので無関係
  - 対応内容: 各セルを担当ランクだけが 1 回書くようにした (HDF5 出力と同じ分担)
  - 検証: `tools/check_mpi_ranks.py` (新規)。Mur / PML / 集中素子 + 分散媒質 / 平面波 / 周期境界を、x / y / z 分割・
    不均等分割・2x2x2 で実行し、1 ランクと比較。`obpm.out` の近傍界はビット一致、HDF5 の全データセットは相対差
    2.1e-16 以下。修正前のコードでは 18 件すべて不一致になる
- [x] **MPI 版は CI でビルドしかしていなかった** ✅ 対応済み : 上の検証を build-mpi で実行する
- [x] **CLAUDE.md の「2 ランク以上では HDF5 を書かない」が古かった** ✅ 対応済み : 出力は集団書き込みに修正済みだった
  (`29b2b42`、`f7bbaec`)。上の検証でハングせず一致することを確認し、記述を更新した
- [x] **HDF5 の `P` の最終桁が分割に依存していた (FMA のある CPU 向けのビルド)** ✅ 対応済み
  - 場所: `mpi/solve.c`。上の検証を CI (Ubuntu 26.04, gcc 15.2) で動かして見つかった (PML の z 分割で相対差 3.4e-8)
  - 原因: `P` = E×H を float で計算していたため、`a*b - c*d` のどちらの積を FMA に融合するかで最終桁が変わる。
    E / H は全条件で一致していた
  - 対応内容: 積を double で計算する (float 同士の積は double で厳密に表せるので、融合の有無に依らない)。許容値は変えていない
  - 検証: gcc 15.2 + `-march=x86-64-v3` で CI と同じ 2 件の不一致を再現し、修正後は 18 通りすべて一致 (HDF5 の相対差 1e-12 以下)

# 第 34 回: CUDA + MPI 版 (FDTD) の模擬実行と CPU 版との差の解消

- [x] **`obpm_cuda_mpi` は一度も実行検証されていなかった** ✅ 対応済み (GPU 実機での実行は未検証)
  - 場所: `tools/cuda_emu/run.py --mpi` (新規オプション)、`tools/check_mpi_ranks.py --ref-bin`、CI の build-mpi
  - 対応内容: .cu を CPU 上で模擬実行し、Mur / PML / 集中素子 + 分散媒質 / 平面波 / 周期境界を 1x1x1・3x1x1・2x2x2 分割で
    `obpm_mpi` と比較する。以下の 3 件はこの検証とコードの確認で見つかった
- [x] **`time_series_data.h5` に `P` と `Surface` が無かった** ✅ 対応済み : `mpi/solve.c` と同じ内容を出力する (`cuda_mpi/solve.cu`)
- [x] **PML 使用時、近傍界 H の最外周 (計算領域の外側 1 セル) が 0 のままだった** ✅ 対応済み
  - 場所: `cuda/dftNear3d.cu`。CPU 版 (`sol/dftNear3d.c`) と積算範囲が違っていた
  - 影響: HDF5 と `obpm.out` の生データの最外周だけ。後処理 (`NodeH_c`) が読む範囲は元から正しい
- [x] **HDF5 出力のたびに近傍界の配列 12 本を確保し直し、メモリが漏れていた** ✅ 対応済み : 確保を最初の 1 回だけにした
  (`cuda/memallocfree3_gpu.cu`)。`H5Tclose` の漏れも `mpi/solve.c` とあわせて修正
- 検証: 修正後は 15 通りすべて一致 (HDF5 の相対差 3.3e-6 以下 (float の丸め。平面波の S パラメータが最大)、近傍界は給電点励振で
  完全一致、平面波で 2.3e-7)。`-vector` / `-cpu` でも一致。CUDA 12.0 でコンパイル確認
- 補足: `cuda/solve.cu` の `P` に cHz と cEz の書き間違いがあり修正した。この `solve()` は `obpm_cuda` から呼ばれていない
  (BPM の `solve_bpm()` だけを使う) ので、結果への影響は無かった

# 第 35 回: 不均一メッシュで形状が歪む問題

- [x] **不均一な `xmesh` / `ymesh` / `zmesh` を与えると、入力と違う形状を計算していた** ✅ 対応済み
  - 場所: `sol/input2.c` (`setup_uniform_mesh`)、`sol/input_data.c`、`src/sol_Main.cpp`、`src/cuda_Main.cu`、
    `sol/solve_bpm.cpp` / `cuda/solve_bpm.cu` (警告)
  - 原因: 屈折率は不均一な実座標で配置し、伝搬とモード計算は平均セル幅の等間隔格子とみなしていた。
    警告は「平均セル幅を使う」とだけ表示し、コア幅や z 方向の区間長が変わることは分からなかった
  - 影響: コア付近を 2.3 倍細かくした厚さ 3um のスラブで neff = 1.494842 (解析解 1.489188)。後半だけ細かい zmesh では
    損失区間が 2 倍の長さになり、透過率 0.0066 (解析解 0.0797)
  - 対応内容: 入力の読み込み時に、同じ範囲・同じセル数の等間隔メッシュへ置き直す。形状・給電点・HDF5 の座標がすべて揃う。
    等間隔の軸には触れない。MPI 版 (FDTD) は従来どおり不均一のまま使う
  - 検証: `data/sample/nonuniform_mesh.ofd` と `tests/check_nonuniform_mesh.py` (ctest `nonuniform_mesh_check`) を追加。
    neff = 1.489205 (差 1.7e-5)、透過率 0.0807 (ln T の差 0.5%)。等間隔の既存サンプル 32 本 (1,836 データセット) は HDF5 が
    ビット一致。CUDA 版は模擬実行で CPU 版と一致 (1.5e-5)、CUDA 12.0 でコンパイル確認 (GPU 実機は未検証)

# 第 36 回: `modes = 1 excite` で偏波角が無視される問題

- [x] **`polarization = full <角度>` と `modes = 1 excite` を併用すると、常に x 偏波で励振していた** ✅ 対応済み
  - 場所: `sol/solve_bpm.cpp`、`cuda/solve_bpm.cu` (モード解析と励振)
  - 原因: 偏波角の合成には縮退した 2 本 (HE11 の x / y 偏波) が必要だが、1 本しか求めていなかった。警告も
    「縮退していない」と表示し、円形コアでは誤りだった
  - 対応内容: この組み合わせのときだけ内部で 2 本求めて合成する。ログと `/modes` は指定どおり 1 本のまま。
    楕円コアなど本当に縮退していない構造では、従来どおり偏波角を無視して警告する
  - 検証: `tests/check_excite_angle.py` (ctest `excite_angle_check`) を追加。偏波角 30 / 60 / 90 度で中心の電界の向きが
    指定と一致 (0.0001 度以内、修正前は常に 0.01 度)、30 度と 60 度の界は対角線の鏡映で一致 (6.1e-6)。
    既存サンプル 33 本 (1,895 データセット) は HDF5 がビット一致。CUDA 版は模擬実行で CPU 版と一致し、
    CUDA 12.0 でコンパイル確認 (GPU 実機は未検証)

# 第 37 回: 入力の書き間違い・分散性材料・対称境界・平面波

- [x] **分散性材料 (`material = 2`) が BPM では einf だけの無損失材料になっていた** ✅ 対応済み
  - 場所: `sol/setup.c` (`bpm_material_index`、CPU / CUDA 共用)、`sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`
  - 対応内容: `eps = einf + ae/(iω) + be/(ce + iω)` (FDTD 側の感受率の周波数応答) から複素屈折率を求める
  - 検証: `data/sample/dispersive_drude.ofd` と `tests/check_dispersive.py` (ctest `dispersive_check`)。5 波長の透過率が
    解析解と一致 (0.83830 / 0.83830)、スラブの neff 1.489208 / 厳密解 1.489188
- [x] **`symmetry = <軸> anti` の近軸計算で、鏡像面が半セルずれていた** ✅ 対応済み
  - 場所: `bpm/FDBPMpropagator.c` / `.cu`
  - 原因: 移植元のカーネルはセル 0 自体を節 (E = 0) とみなす。このソルバーの格子は鏡像面がセル 0 の外側の面にあり、
    モード計算と広角・ベクトルの経路はその前提だった。近軸の `anti` だけ境界条件が合っていなかった
  - 影響: 全領域の計算との界の差が 11% (`tests/check_symmetry.py` の条件)。`sym` は元から正しい
- [x] **`symmetry` と `taper` の併用で、縮小の中心が鏡像面になっていなかった** ✅ 対応済み
  - 影響: 近軸で半セル、広角・ベクトルでは半領域の中央を中心に縮小していた (全領域との界の差 1.2% / 48%)。`bend` の原点も同じ
- [x] **`tpa` の領域が `taper` / `twist` に追従していなかった** ✅ 対応済み : β も屈折率と同じ座標変換で参照する。
  透過率 0.6520 → 0.6898 (解析解 0.6902)
- [x] **広角・ベクトルの経路で、`/field/n_out_r` に `taper` / `twist` が反映されていなかった** ✅ 対応済み
  - 以上 4 件の検証: `tests/check_symmetry.py` (ctest `symmetry_check`)。対称な構造の半領域の計算を全領域の解の対称成分・
    反対称成分と比較し、近軸 3.4e-6 以下、広角 9.7e-7 以下で一致
- [x] **MPI 版 (FDTD) の平面波で、入射パルスの出発点の z 座標が 0.5um に固定されていた** ✅ 対応済み
  - 場所: `sol/input2.c` (`setup_planewave`)。初回コミットから残っていたデバッグ用の上書きと表示を削除した
  - 影響: `planewave` を使う `obpm_mpi` / `obpm_cuda_mpi` のすべての計算。z = 0 が領域の中心でもパルスが途中から始まり、
    領域と物体を z に 0.5m ずらすと散乱界が 0 や 18 倍になった。**平面波入射の結果は変わる**。BPM は無関係
  - 検証: 0.5m の平行移動で近傍界が完全に一致 (`tools/check_mpi_ranks.py` に追加、修正前は差 1.2 で不合格)
- [x] **入力ファイルの書き間違いを黙って読み違えていた** ✅ 対応済み
  - 場所: `sol/input_data.c`、`src/*_Main.*`、`post/post_data.c`、`sol/setup.c` (`bpm_check_reference`)
  - 対応内容: 未知のキーワード・` = ` の無い行・未知のオプションは警告、数値でない値・範囲外の番号・0 以下の周波数などは
    エラーで終了。BOM と行末コメントを受け付ける。BPM では、対称境界と両立しない `twist` / `bend` / `beamtilt`、
    格子が粗すぎる `beamtilt`、`refindex` 省略時に中心が金属の場合、PEC、範囲外のビーム中心なども警告する
  - 検証: `tests/check_input.py` (ctest `input_check`)。既存の全サンプルで新しい警告・エラーは出ない
- [x] **出力ファイルを書けなくても正常終了していた** ✅ 対応済み : HDF5 と `obpm.out` の作成・書き込みの失敗を
  エラーで終了する。`ripfile` の値が不正 (0 以下・NaN) な場合も同じ
- [x] **領域の端にある給電点・観測点で配列の範囲外を読んでいた** ✅ 対応済み : `sol/input2.c` (`dcenter`)。
  対称境界のサンプル 2 本が該当 (BPM の結果への影響は無い)
- 検証 (共通): 既存サンプル 33 本 (1,895 データセット) は HDF5 がビット一致、fiber は `obpm.out` と `bpm_ixz.csv` も md5 一致。
  全 34 サンプルの obpm / obpm_post で ASan / UBSan の指摘 0 件 (z 方向は 12 ステップに短縮)。CUDA 版は模擬実行で CPU 版と一致
  (BPM 29 条件、FDTD 15 条件)、CUDA 12.0 でコンパイル確認 (GPU 実機は未検証)
- 補足: 模擬実行の比較 (`tools/cuda_emu/run.py`) に `spectrum.csv` / `activation_curve.csv` を加えた

# 第 38 回: スカラーモードの位相

- [x] **損失のある構造の重ね合わせ励振 (`launch = mode 0 1` など) で、モード間の位相差が任意の値になっていた** ✅ 対応済み
  - 場所: `bpm/modes.cpp` (`wabpm_find_modes`、CPU / CUDA 共用)。`polarization = x | y | full` は `bpm/vmodes.cpp` で
    符号を揃えているので影響なし
  - 原因: 損失があると虚軸伝搬の反復ごとに位相が回り、乱数の初期値と反復回数で決まる位相が残っていた。
    損失のない構造でも符号が初期値次第だった
  - 影響: 重ね合わせた界の形。x と y を入れ替えた同じ構造で、ビームの重心が 0.41um 違った
  - 対応内容: 最大振幅の点が正の実数になるように揃える (`vmodes.cpp` と同じ規則)
  - 検証: 入れ替えた構造の重心の差は 5.9e-5 um。`tests/test_modes.cpp` に位相の検査を追加 (修正前は cos(位相) = -0.19 で不合格)。
    既存サンプル 33 本 (1,895 データセット) のうち 5 本で、界またはモード全体の符号だけが反転し、強度と `/trace` はビット一致。
    ctest 16/16、CUDA 版の模擬実行 29 条件が一致 (GPU 実機は未検証)
- 点検: 伝搬 6 方式 × キーワード 11 種の組み合わせ (併用できない 1 組を除く 65 通り) を、x と y の入れ替え・左右の鏡映で比較した。
  上の件以外に不一致は無い。鏡映は広角・ベクトルで完全に一致 (モード計算を使う場合は 3e-8 以下)、近軸で float の丸め (1.9e-6 以下)。
  入れ替えの差は演算子の分離誤差 (`wideangle = 1` で約 1%、分離しない `wideangle = 2` で 1e-8) に収まる。
  鏡映での重ね合わせ励振は、奇モードの符号の決め方が鏡映で変わるため対象外

# 第 39 回: 対称境界の中心断面と MPI 版の Surface

- [x] **`symmetry` 使用時、伝搬マップと既定の参照屈折率が構造の中心ではなく半領域の中央から取られていた** ✅ 対応済み (CPU / CUDA)
  - 場所: `sol/solve_bpm.cpp`、`cuda/solve_bpm.cu` (`bpmCenter`)、`tools/plot_ixz.py` (座標軸)
  - 影響: `/field/Ixz` (`symmetry = y`) と `/field/Iyz` (`symmetry = x`) が軸から外れた断面になっていた。`refindex` を
    省略すると参照屈折率がクラッドの値になり、全領域の計算 (コアの値) と結果が変わった。`plot_ixz.py` は半領域も原点中心で描いていた
  - 対応内容: 対称境界がある軸では鏡像面に接するセル 0 を使う (全領域のセル N/2 と同じ位置)。描画は `/metadata/Xn`・`Yn` の座標を使う
  - 検証: `tests/check_symmetry.py` を `refindex` 省略にして n_0 の一致と断面の位置の検査を追加 (修正前は 16 件すべて不合格)
- [x] **MPI 版 (FDTD) の HDF5 の `Surface` が常に 0、`/metadata/NSurface` も 0 だった** ✅ 対応済み (`obpm_mpi` / `obpm_cuda_mpi`)
  - 場所: `mpi/outputSurface.c` (新規)、`mpi/solve.c`、`cuda_mpi/solve.cu`、`src/mpi_Main.c`、`src/cuda_mpi_Main.cu`
  - 原因: 閉曲面の電磁界は時間ループの後に計算するのに、ループの中で書いていた。`obpm.out` の値は正しかった
  - 対応内容: 計算後にランク 0 が `/metadata/NSurface`・`/metadata/Surface` と、新しい `/metadata/SurfaceField`
    (NFreq2 x NSurface x 6、複素数) へ書く。**中身が 0 だけの `/data<番号>/Surface` は廃止した**。「並列化する」という TODO も、
    値がランク 0 にしか無いので不要になった
  - 検証: `tools/check_mpi_ranks.py` の全分割で一致。CUDA + MPI 版は模擬実行で `obpm_mpi` と一致 (GPU 実機は未検証)

# 第 40 回: 長い入力行

- [x] **512 バイトを超える `.ofd` の行が、Windows (MSVC) では途中で分割され、残りが別の行として読まれていた** ✅ 対応済み
  - 場所: `include/obpm.h` (`LINESIZE`)、`sol/input_data.c`、`post/post_data.c`
  - 原因: 行バッファが `BUFSIZ` だった (glibc は 8192、MSVC は 512)。第 37 回で追加した `input_check` が Windows の CI で検出した
  - 対応内容: 全 OS で 16 KB に固定し、それを超える行はエラーで終了する (コメント行は読み飛ばす)
- [x] **`ripfile` の CSV で 1 行が 64 KB を超えると、値が途中で割れて「値が多すぎる」エラーになっていた** ✅ 対応済み (CPU / CUDA)
  - 対応内容: 行バッファを Nx に応じて確保する
  - 検証: Nx = 9000 (1 行 117 KB) の CSV で、同じ値の HDF5 を与えた計算と結果が一致 (修正前はエラー)。`tests/check_input.py` に長い行を追加

# 第 41 回: 後処理 (obpm_post)

- [x] **表示する電力比 `P(end)/P(start)` が誤っていた** ✅ 対応済み
  - 場所: `post/postbpm.c`
  - 原因: 中央の 1 行 (`/field/Ixz`) の和の比だった。回折や横ずれまで損失に見える
  - 影響: 自由空間の回折で 0.443 (正しくは 1)、ビームをずらしたファイルで 0.912 (正しくは 0.998)
  - 対応内容: 断面全体を積分した `/trace/power` の比を表示する
- [x] **壊れた `obpm.out` を正常なファイルとして処理していた** ✅ 対応済み
  - 場所: `post/readout.c`、`src/post_Main.c`
  - 影響: 途中で切れたファイルで配列の外を読む、または誤った図を出して終了コード 0 で終わる。別の種類のファイルでは
    でたらめな大きさの配列を確保し、メモリ不足で強制終了した。近傍界の配列は必要量の 2 倍を確保していた
  - 対応内容: 読み込みごとに検査し、異常なら終了コード 1 で終わる
- [x] **`-no-fdtd-out` で計算すると `obpm_post` が使えなかった** ✅ 対応済み
  - 対応内容: `obpm.out` が無く BPM の結果があるときは、`time_series_data.h5` だけから描画する (座標も `/metadata` から読む)
- [x] **`/field/Iyz` がどこにも描かれていなかった** ✅ 対応済み (`post/postbpm.c`、`tools/plot_ixz.py`)
- [x] **長い伝搬で `ev.ev2` が巨大になる** ✅ 対応済み
  - 影響: `data/slab_polarization.ofd` (z 方向 4,000 段) で 811 MB、12 秒
  - 対応内容: 描画だけ縦横それぞれ 250 セルまでに平均する (32 MB、0.6 秒)。CSV は全点のまま。小さい格子の図は変わらない
- [x] **図の体裁** ✅ 対応済み : 断面図の縦横比が崩れて円が楕円に見えた。スナップショットの題名がはみ出して凡例と重なった。
  `plot_ixz.py` の伝搬マップの z 軸が、`zmesh` の始点によらず 0 から始まっていた
- [x] **題名に引用符・逆斜線・`</script>` があると HTML 出力が表示できない** ✅ 対応済み (`sol/ev3d.c`、`post/ev2d.c`)
- [x] **`plotnear1d` の成分名の誤りで配列の外を読む** ✅ 対応済み (`post/post_data.c`)。`ex` のような小文字は受け付ける
- [x] **1 行が 1,000 語以上だと配列の 1 つ先へ書き込む。499 区間以上のメッシュを「invalid xmesh data」で拒否する** ✅ 対応済み
  - 場所: `sol/utils.c` (`tokenize`)、`sol/input_data.c`、`post/post_data.c`
- 確認のみ: `/trace/power` が偏波を扱う計算で 1 を超えることがある件は、計算の誤りではない。x 偏波のスラブで保存するのは
  n^2|E|^2 で、`data/slab_polarization.ofd` では |E|^2 の積分が最大 1.46 倍に振れても n^2|E|^2 は 0.2% 以内で一定。ReadMe に記載
- 検証: `tests/check_post.py` (ctest `post_check`、修正前は不合格)。既存サンプル 33 本 (1,895 データセット) はビット一致、
  `bpm_ixz.csv` も一致。FDTD 量の図とログは修正前と一致 (HTML 内の `<` の表記だけが変わる)。全サンプルの後処理を
  ASan/UBSan 版で実行して検出なし。GPU 側の計算は変更していない

# 第 42 回: BPM の使用メモリ

- [x] **BPM が使わない FDTD 用の 3 次元配列を確保していた** ✅ 対応済み
  - 場所: `src/sol_Main.cpp`、`src/cuda_Main.cu`、`sol/memallocfree1.c`、`cuda/solve_bpm.cu`
  - 影響: 使用メモリが「断面 × z の段数」に比例し、近傍界の配列はさらに `frequency2` の点数にも比例した。
    CUDA 版は同じ配列を GPU メモリにも確保していた。長い伝搬や波長掃引でメモリ不足になる
  - 対応内容: `memalloc_bpm()` を追加し、係数表と時系列だけを確保する。`obpm.out` の近傍界は BPM では常に 0 なので、
    配列を作らずに 0 を書く (`sol/writeout.c`、`sol/farfield.c`)。ログの `CPU / GPU Memory size` も BPM の見積もりに変えた
  - 効果 (CPU 版、4 スレッド、`-no-fdtd-out`):

    | 入力 | 修正前 | 修正後 |
    |---|---|---|
    | 200 x 200 x 1600 | 6,150 MB / 6.3 秒 | 18 MB / 3.2 秒 |
    | 60 x 60 x 100、41 波長の掃引 | 806 MB / 4.6 秒 | 15 MB / 1.0 秒 |

- [x] **ログの `Output filesize` が大きな格子で桁あふれする** ✅ 対応済み (`sol/monitor.c`、MPI 版と共通)
- 検証: `tests/check_memory.py` (ctest `memory_check`、修正前は 913 MB で不合格、修正後 17 MB)。既存サンプル 33 本
  (1,895 データセット) はビット一致。`obpm.out` は fiber・不均一メッシュ・TPA・41 波長の掃引・点観測 + `abc = 1`・平面波・
  周期境界でバイト一致。ctest 18/18、`check_mpi_ranks.py`、CUDA の模擬実行 (BPM 29 条件、`--mpi`) は全件合格。
  ASan/UBSan で検出なし。`obpm_cuda` は CUDA 12.0 でコンパイル確認。GPU 実機での実行と GPU メモリの測定は未検証

# 第 43 回: コアを取り合うときの速度と、機能の組み合わせの点検

- [x] **他のプログラムとコアを取り合うと、計算が極端に遅くなっていた** ✅ 対応済み (Linux + GCC)
  - 場所: `sol/utils.c` (`limit_omp_spin`)、`src/sol_Main.cpp`、`src/cuda_Main.cu`
  - 原因: libgomp のスレッドは、待ち合わせのたびに CPU を使ったまま長く待つ (既定 30 万回)。BPM は 1 ステップが短く
    待ち合わせが多いので、コアが足りないと、待つ側が計算する側の CPU 時間を奪い続ける
  - 対応内容: 待つ回数を 2,000 に下げる (libgomp が自分のスレッド数の超過を検知したときの値 1,000 と同程度)。
    libgomp は起動時にしか読まないので、環境変数を設定して自分自身を 1 回だけ実行し直す (プロセス番号と名前は変わらない)。
    利用者が `GOMP_SPINCOUNT` / `OMP_WAIT_POLICY` を指定していれば変えない。ctest にも同じ設定を付けた (`-j` で実行できる)
  - 効果 (4 コア、`-n 4`):

    | 入力 | 単独 | 2 本同時 (修正前) | 2 本同時 (修正後) |
    |---|---|---|---|
    | 近軸 200 x 200 x 400 | 0.8〜0.9 秒 | 8 秒で打ち切り | 1.6 秒 |
    | 広角 200 x 200 x 150 | 0.2 秒 | 5.7 秒 | 0.3 秒 |
    | モード解析 48 x 48 | 0.1 秒 | 8 秒で打ち切り | 0.3 秒 |

    最も細かい格子 (48 x 48 x 6000) では、単独の時間が 1.0 秒から 1.2 秒に増える
  - 対象外: macOS (libomp)・Windows (vcomp) は未測定で、動作は変えていない。MPI 版は ReadMe に環境変数の指定を記載
- 確認のみ: 波長掃引・入力パワー掃引の最終点は、その点だけの計算とビット一致する。励振 (ガウシアン / モード / 重ね合わせ / `modes`)、
  スカラー / 半ベクトル / 完全ベクトル、近軸 / 広角 1・2、`evdamp`、`pml`、`bend`、`taper` + `twist`、`beamtilt`、`frames`、`tpa`、
  `symmetry`、分散性材料の 33 通り。スレッド数 1 と 4 の差は、対称性で 0 になる重心の丸め (1e-22 m) と
  補助的なモード成分の 3e-9 だけ
- 検証: `tests/check_threads.py` (ctest `threads_check`、修正前は不合格)。ctest 19/19 (`-j4`)。既存サンプル 33 本
  (1,895 データセット) はビット一致。CUDA の模擬実行 29 条件と `check_mpi_ranks.py` は全件合格。`obpm_cuda` は CUDA 12.0 で
  コンパイル確認 (GPU 実機は未検証)

# 第 44 回: コマンドライン引数

- [x] **値の抜け・誤りを黙って別の値で計算する、または異常終了する** ✅ 対応済み (`src/*Main*`、`sol/utils.c`)
  - `obpm_mpi` / `obpm_cuda_mpi` の `-p` は、値が足りないと引数の配列の外を読んで落ちた
  - `-n abc`、`-n 2x`、値の抜けた `-n` は 1 スレッドで、`-device` は 0 番の GPU で計算していた
  - `obpm_cuda_mpi` の `-hosts` は 257 以上で配列の外へ書き込んだ
  - 対応内容: 使い方を表示して終了コード 1 で終わる。`-n 0` や負の値は従来どおり 1 とする
- [x] **長いファイル名で固定長の領域を越えて書き込む** ✅ 対応済み
  - 場所: `src/*Main*`、`InputPath` (`include/obpm.h`)、`ripfile` を含むログの行 (`sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`)
  - 影響: Linux では 1,024 文字以上の入力パスで異常終了。Windows (`BUFSIZ` = 512) では 512 文字以上のファイル名と、
    約 500 文字以上の `ripfile` も該当する
  - 対応内容: 上限を 4,096 文字 (`PATHSIZE`) にそろえ、超えたらエラーで終わる
- [x] **MPI 版の `-p` とプロセス数が合わないと、黙って別の分割で計算する** ✅ 対応済み : 従来どおり x 方向だけの分割で続けるが、警告を出す
- 検証: `tests/check_input.py` にコマンドラインの 11 件を追加 (修正前は 7 件が不合格)、`tools/check_mpi_ranks.py` に `-p` の 2 件を追加。
  ctest 19/19、`check_mpi_ranks.py` 全件合格。`obpm_cuda` / `obpm_cuda_mpi` は CUDA 12.0 でコンパイル確認 (実行は未検証)

# 第 45 回: 入出力の点検 (14 件)

入力・出力・後処理を別の担当が実際に動かして点検し、さらに別の担当が再現した。長い入力パスの 1 件は第 44 回で対応済み。

- [x] **`ripfile` の CSV が転置でも警告なしに受理される** ✅ 対応済み (`sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`)
  - 原因: 値の総数 (Nx x Ny) だけを検査していたため、行と列を取り違えると分布が斜めに崩れたまま計算した
  - 対応内容: 値のある行ごとに列数が Nx かを検査して止める。1 行に全部の値を並べたファイルも、以前は正しく読めたがエラーになる
- [x] **ビームの中心を省略すると、`feed` の座標が格子点に丸められる** ✅ 対応済み
  - 影響: Z 向きで最大半セル、X / Y 向きで最大 1 セルずれ、対称な構造に偏心して入射していた
  - 対応内容: 入力した座標をそのまま使う (`BPM.feedx`、`BPM.feedy`)
- [x] **`modes = <n> excite` でモードが見つからないと、黙ってガウシアンで励振する** ✅ 対応済み : `launch = mode` と同じ警告を出す
- [x] **1 セルしかない軸で `taper` / `twist` を使うと配列の外を読む** ✅ 対応済み
  - 影響: `tpa` を併用すると、でたらめな材料番号で係数表を引いて異常終了することがあった
- [x] **4 次元以上の `.h5` の `ripfile` で配列の外へ書き込む** ✅ 対応済み : 次元数を確かめてから寸法を読む
- [x] **`obpm_post` の電力比が、入射電力ではなく第 1 ステップ後の値を基準にしていた** ✅ 対応済み
  - 影響: z の刻みが粗い吸収媒質で、損失を小さく表示した。`tools/plot_ixz.py` の `*_trace.png` も同じ
  - 対応内容: 入射電力を `/metadata/power_in` に出力し、`P(end)/P(in)` と表示する。無い古いファイルでは `P(end)/P(first step)` と表示する
- [x] **`obpm_post` の等高線図が半セルずれる** ✅ 対応済み (`post/postbpm.c`) : 間引いたときは半ブロック、伝搬マップの z は 1 段ずれていた
- [x] **`plot_ixz.py --db` の動画がフレームごとに 0 dB を取り直し、減衰が見えない** ✅ 対応済み : 全フレームの最大値を基準にする
- [x] **`wlsweep = 1` で周波数が 1 点だと `spectrum.csv` を書かず、前回のファイルが残る** ✅ 対応済み
- [x] **`load` の R / C に「無効なキーワード」の警告が出ず、材料と形状を黙って足していた** ✅ 対応済み (MPI 版の FDTD は従来どおり)
- [x] **誤った値を黙って受理する** ✅ 対応済み (`sol/input_data.c`)
  - エラー: `wlsweep` の 0 / 1 以外、打ち消し合って励振が 0 になる `launch = mode` の係数
  - 警告: BPM のキーワードの余分な値、`powersweep` の点数 1 で Pmin と Pmax が違う場合
- [x] **HDF5 の属性が ReadMe と合わない** ✅ 対応済み : `/modes` と `frames_r` / `frames_i` の属性を補い、
  `tpa` / `powersweep` 使用時の `units` を `W`、`W/m^2`、`sqrt(W)/m` にした
- [x] **モード励振の電力の説明** ✅ 文書を修正 : `feed` 電圧^2 とログの `output power` は Σ|E|^2、`/trace/power` は dx dy を掛けた値で、
  絶対値は格子に依る。正規化を変えると既存の出力値が変わるため、計算は変えていない
- [x] **ReadMe とサンプルの古い数値・説明** ✅ 対応済み
- 検証: 吸収媒質 (5 ステップ) の電力比は表示 0.4707 に対し理論 exp(-2 k0 n'' z) = 0.47074。中心対称の入力で図の重心と枠の中心の差は
  枠の 1e-6 以下 (粗い 80 x 40 セル)。既存サンプル 33 本 (1,895 データセット) はビット一致で、差は `beam_x0` / `beam_y0` の丸め
  (3 本) と追加した `power_in` だけ。`tests/check_input.py` に 29 件、`check_post.py` に 2 件、`check_wlsweep.py` に 1 件を追加。
  CUDA の模擬実行 31 条件 (2 条件を追加。`feed` の座標、1 点の掃引、`load`、1 セルの軸) は全件合格。`obpm_cuda` は CUDA 12.0 で
  コンパイル確認 (GPU 実機は未検証)

# 第 46 回: 近軸カーネル (既定の経路) の吸収と電力の計算 (13 件)

スカラー伝搬と CUDA 版を別の担当が実際に動かして点検し、さらに別の担当が再現した。

- [x] **1 ステップの減衰が大きいと界が全部 NaN になる** ✅ 対応済み (`bpm/FDBPMpropagator.c/.cu`)
  - 条件: 金属 (ビームから離れていても)、強い吸収、mm 級の領域の端部吸収体。界が 0 になったセルで 0 除算していた
- [x] **弱い吸収が消える** ✅ 対応済み
  - 条件: 1 ステップの減衰が約 1.2e-6 未満。dz を細かくするほど損失が小さくなる (5 /m、dz = 0.1 um で減衰量が 1/460)
  - 原因: 減衰率が 1 に近いと無損失とみなし、次のステップの補正が界を元の電力へ戻していた
  - 対応内容: 電力の帳簿は、減衰の前後の電力の比を倍精度で掛ける方式に変えた。上の 0 除算も無くなる
- [x] **吸収と位相の指数が弱導波の近似** ✅ 対応済み
  - 影響: 高屈折率差の導波路や金属で損失が大きくずれた (Si 細線相当のスラブで 12% 小さい)
  - 対応内容: 複素屈折率の 2 乗から計算する (損失 nr ni / n0、位相 (nr^2 - ni^2 - n0^2) / (2 n0))。上流 BPM-Matlab
    (Release、`src/FDBPMpropagator.c` 474 行付近) も修正前と同じ近似で、意図して変えた
- [x] **弱い吸収で、材料の n'' が桁落ちする** ✅ 対応済み (`bpm_material_index`、`sol/setup.c`)
  - 影響: 約 1 dB/m で 1 割の誤差、0.2 dB/m では 0 になった。広角・ベクトルの経路とモード解析にも共通
- [x] **セル数の多い断面で電力が 0.1% ずれる** ✅ 対応済み : 電力の和を倍精度にした
- [x] **`-n` が近軸の伝搬で無視され、常にコア数 - 1 で動く** ✅ 対応済み (`sol/solve_bpm.cpp`)
- [x] **`symmetry` 使用時、`beam` を省略したビームの幅が全領域の計算より狭い** ✅ 対応済み (CPU / CUDA)
- [x] **方式に向かない材料でも警告が無い** ✅ 対応済み (`bpm_check_scheme`、`sol/setup.c`)
  - 近軸 + 金属: 交互に解く誤差で損失が大きく出る。`wideangle = 1` + 屈折率比 1.2 超: 無損失でも電力が増減する。
    どちらも `wideangle = 2` を案内する
- [x] **領域の端の条件が経路で違うことの説明が無い** ✅ ReadMe に記載 (計算は変えていない)
  - 近軸は勾配 0、広角・ベクトル・モード解析は E = 0。界が端に届くスラブのモードは近軸では保たれない
    (400 um 後の重なり 0.83、広角は 1.00)。第 18 回などの記述で近軸の端を Dirichlet としているのは誤り
- [x] **CUDA 版が z の全断面の屈折率を GPU に置く** ✅ 対応済み : 1 断面だけを置き、変わったときだけ送り直す
  - この変更のときに `Nx_n` / `Ny_n` の代入を消してしまい、未初期化の値で配列を確保していた (確保不足によるメモリ破壊)。
    模擬実行はスタックに残った値で偶然通っていた。代入を戻し、模擬実行では未初期化の変数に決まった値を入れて
    ビルドするようにした (修正前のコードは異常終了する)。`run.py --asan` も追加し、35 条件で検出なし
- [x] **CUDA 版が GPU の無い環境や GPU メモリ不足で止まらない** ✅ 対応済み
  - 影響: キー入力待ちや無限ループになり、GUI やバッチから起動すると終わらなかった。原因を表示して終了コード 1 で終わる
- [x] **モードが 0 本のときに空の `/trace/overlap` を書く** ✅ 対応済み (`tools/plot_ixz.py` も対応)
- [x] **`pml` 使用時の近軸は単精度の丸めが蓄積する** ✅ 第 48 回で対応 : 電力が 1 ステップあたり 1e-7 〜 2e-7 ずつ動く。ReadMe に記載し、
  長い伝搬では倍精度の経路を案内した。直すには近軸の ADI を倍精度にする必要がある
- 既存の結果への影響: 無損失のサンプルは単精度の最終桁 (相対 1e-4 以下)。吸収のあるサンプルは `fiber_attenuator` の透過率が
  0.58131 → 0.57993 (倍精度の `evdamp` 経路は 0.58009)、`nonuniform_mesh` が 0.08070 → 0.07965 (同 0.07965) と、倍精度の経路に近づいた。
  広角・ベクトルのサンプルはビット一致。`fiber` の `output power` は 3.122506e+02 のまま、`bpm_ixz.csv` の md5 は変わる
- 検証: `tests/check_absorption.py` を追加 (10 件。修正前は 9 件が不合格)。弱い吸収 5 /m の減衰量は理論と 5e-5、強い吸収は ln T で 2e-8、
  Si 細線相当のスラブのモード損失は固有値 8,287 /m に対し近軸 8,281、広角 8,301。`check_threads.py` にスレッド数の検査、
  `check_input.py` に警告 2 件を追加。ctest 20/20、アドレスサニタイザの検出なし、CUDA の模擬実行 35 条件 (4 条件を追加) 全件合格。
  `obpm_cuda` は CUDA 12.0 でコンパイル確認 (GPU 実機は未検証)

# 第 47 回: モードソルバと完全ベクトルの励振 (17 件)

別の担当による点検 (2 回) で見つかり、入力ファイルで再現を確認したもの。

- [x] **`polarization = full 90` が、屈折率差の大きい細線で x 偏波のモードを励振する** ✅ 対応済み (`bpm/vmodes.cpp`)
  - 虚軸伝搬法は、初期値の偏波に依らず neff が最大のモードへ寄っていくため。Si 細線 (450 × 220 nm) の y 偏波で
    neff = 2.272 (x 偏波のモード) を返していた。正しくは 1.602
  - 半ベクトルの x / y 偏波の基本モードを目標にし、それに最も近い界を固有モードの線形結合で作って cos, sin で足す。
    固有モードの偏波の軸が x, y から傾く構造 (中心が格子からずれた円形コアで約 26 度) でも指定した角度になる
  - 使ったモードの neff・電力の割合・うなりの長さをログに出す。片方の偏波が導波しなければ、その偏波を示して警告する
    (収束しなかった場合とは別の文面)
- [x] **`modes = <n>` が、近接した組のある構造でモードを取りこぼす・順番が入れ替わる** ✅ 対応済み
  - スカラーはモードを 1 本ずつ求めていたため、縮退に近い組で収束判定に届かず打ち切っていた。中心が格子から半端に
    ずれた SiN の円形コアでは 8 本中 1 本しか返らず、警告も無かった
  - 全偏波でブロック Davidson 法に統一し、虚軸伝搬法 (`bpm/modes.cpp`) は削除した。収束しなかった本数は警告に出す
- [x] **対称性の高い構造で上位のモードを警告なしに見落とす** ✅ 対応済み (リング形のコアでは HE11 が 2 本とも抜けた)
  - 演算子が対称性を保つため、初めの反復で落とした対称性のモードは二度と現れない。初めの 6 回は初期空間の全部を改良する
  - 計算時間はスカラーでほぼ変わらず、完全ベクトルで 1.1 〜 1.7 倍
- [x] **離れた 2 コアの `launch = mode 0` (スカラー / 半ベクトル) が左右で偏る** ✅ 対応済み
  - 偶奇のモードの差が小さいと、虚軸伝搬法が混ざったまま収束したと誤判定していた (間隔 24 um では 99% が奇モード)
- [x] **金属の表面波 (`y` / `full`) が 0 本になる** ✅ 対応済み
  - neff の上限を誘電体の屈折率としていた。平らな境界の理論値から始め、足りなければ反復の中で上げる
- [x] **`modes = 1 excite` の偏波が格子によって変わる** ✅ 対応済み : 縮退した組は、要求した本数の境目でも必ず揃えてから返す
- [x] **`excite` で、偏波の違うモードを励振しても警告しない場合がある** ✅ 対応済み
  - 離れた 2 コアでは同じ偏波の 2 本を合成し、対称境界では警告自体が出なかった
  - `launch = mode 0` と同じ方法で偏波角の基本モードを選ぶようにした。**動作の変更** : 縮退の無い構造でも、
    モード 1 ではなく偏波角のモードを使う (円形・正方形のコアでは以前と同じ)
- [x] **縮退した LP11 の向きが乱数の初期値で決まる** ✅ 対応済み : x 軸の上に強い順に揃える
- [x] **基板の屈折率より neff が低い状態を導波モードとして返す** ✅ 対応済み
  - しきい値に領域の端の最小値を使っていた。向かい合う 2 辺の大きい方、その x / y の小さい方に変更。リブ導波路のスラブ層と、
    領域に入れた Si 基板は判定できないので ReadMe に記載
- [x] **金属に接する構造で neff が領域の比誘電率の符号を失う** ✅ 対応済み : 実部は nr² − ni² (以前は nr² だけ)
- [x] **導波域に複素数の固有値があると、実部だけを導波モードとして返す・その下のモードを取りこぼす** ✅ 対応済み
  - 完全ベクトルの演算子は非対称なので、粗い格子では複素共役の組が現れる。返さずに数をログに出し、探索は続ける
- [x] **`launch = mode <m>` が見つからないときの警告が、番号と求まった本数を示さない** ✅ 対応済み
- [x] **近軸でモードが領域の端に届いているときに警告が無い** ✅ 対応済み (近軸は勾配 0、モード解析は E = 0 で端の条件が違う)
- [x] **`/trace/overlap` を占有率と説明している** ✅ ReadMe・HDF5 の属性・グラフの軸名を修正 : 占有率に等しいのはスカラーだけ。
  Si / 空気の完全ベクトルでは、単独のモードを励振しても別のモードに 0.26 が現れる (Σ = 1.4)
- [x] **`findModes()` (`include/bpm/allset.hpp`) も 1 本ずつ求める方法を使う** ✅ 対応済み (同じソルバに統一)
- [x] **CI・テスト・文書に古い neff (1.179163) が残っている** ✅ 1.179144 に修正
  - 以前の値は虚軸伝搬法の ADI の分離誤差 (+2e-5) を含んでいた。新しい値は疎行列の固有値 1.1791435 と一致する。
    誤差を見込んで緩めていた `test_fullvec` の許容値を厳しくした (縮退 1e-4 → 1e-8、位相の neff 5e-5 → 1e-8、広角 2e-6 → 5e-7)
- [x] **CUDA の模擬実行が警告の有無を比べていない** ✅ 対応済み (`tools/cuda_emu/run.py`)
- 残る制約: 格子が数十 nm 以下で比誘電率が -10 〜 -3 程度の金属では、収束しないことがある (無作為に作った、導波モードのある 117 構造のうち 4 つ。
  いずれも「収束しなかった」と警告が出る)。Si / 空気の非対称なコアはモード自体が直線偏波でないので、偏波角は最大 8 度ずれる
- 既存の結果への影響: サンプル 33 件のうち、向きが変わるのは `fiber_mode_superposition` (LP11 が約 24 度傾いていたのが x 軸に揃う)。
  `nonuniform_mesh` は界が最大値の 1.8e-3 動く (対称な構造なのに残っていた左右の非対称 1.9e-3 が 1.6e-6 になる。
  透過率の差は 3e-7 以下)。ほかに 6 件が相対 4e-4 以下、4 件が 1e-6 以下で動き、残りはビット一致
- 検証: `tests/check_mode_select.py` を追加 (33 件。修正前は 28 件が不合格)。差分演算子を疎行列に組んで直接解いた固有値と、
  無作為に作った約 3,900 構造・17,400 回の計算で本数・順番・値が一致し、警告なしの誤りは 0 件 (点検時は 2,449 回中 26 件)。
  偏波角は無作為な断面 871 回のうち 853 回が 2 度以内。CUDA の模擬実行 41 条件 (`--asan`) が CPU 版と一致。**GPU 実機は未検証**
  - **訂正 (第 49 回)** : 「警告なしの誤りは 0 件」は、この無作為な構造の範囲だけの結果だった。独立した点検で見落としなどが見つかり、第 49 回で直した

# 第 48 回: 近軸の `pml` で溜まる丸め (第 46 回の残件)

- [x] **`pml` 使用時の近軸で、単精度の丸めが溜まる** ✅ 対応済み (`bpm/FDBPMpropagator.c/.cu`)
  - 影響: 無損失の導波モードの電力が 1 ステップあたり 1e-7 〜 2e-7 ずつ増減し、1 万ステップで 0.1 〜 0.2% になる
  - 原因: 三重対角の係数と位相の因子は毎ステップ同じ値なので、単精度に丸めた誤差がいつも同じ向きに効く。`pml` が無いときは
    電力の補正で消えるが、`pml` の吸収と区別できないので `pml` 使用時は補正できない
  - 対応内容: `pml` 使用時だけ、三重対角の係数を起動時に倍精度で求めておき (`bpm_pml_pivots`)、位相の因子も倍精度で掛ける。
    界の保存は単精度のまま。すべてを倍精度で解いた場合との差は 4 万ステップで 1e-5
- [x] **導波路と `pml` が近いと、無損失でも電力がゆっくり増減する** ✅ ReadMe に記載 (計算は変えていない)
  - 丸めとは別の原因で、裾が `pml` の外側の壁に届くため。領域の半幅を 15 → 21 um にすると 1 mm あたり 5e-4 → 5e-6 に減り、
    `dz` には依らない。広角 (`wideangle = 1`) でも起きる
- 既存の結果への影響: `pml` を使わない計算はビット一致。`pml_tilt` は電力が 1 ステップあたり 1e-7 程度動く
- 検証: `check_absorption.py` に、`pml` を使った導波モードの伝搬を追加 (後半 1500 ステップの電力の変化。修正前 2e-4、修正後 3e-6)。
  PML の反射の単体テストは 1.04e-7 のまま。対称・反対称の鏡像面を含めて修正前との差は単精度の範囲。
  CUDA の模擬実行 (`--asan`) と CPU 版の差は 2e-6 以下 (反対称の条件を追加)

# 第 49 回: モードソルバの点検で見つかった不具合 (17 件)

第 47 回の変更を、作成者とは別の 3 つの視点 (ソルバ・偏波角・配線) で点検し、再現できたものを直した。

ソルバ (`bpm/vmodes.cpp`)

- [x] **多数のコアの列で最上位のモードを見落とす・求まらない** ✅ 対応済み
  - 環状の 8 コアでは上位の組が警告なしに抜け、5 x 5 の列では 0 本 (未収束の警告あり) だった。原因は、モードが近接しているのに
    反復の途中で保持する本数が少ないことと、前処理 (ADI の陰的部分) が弱いこと
  - 前処理を、求める固有値のすぐ上に基準を置いた演算子の逆行列 (疎行列の LU 分解) に替えた。反復は 40 〜 60 回から 7 〜 20 回に減る。
    保持する本数を増やし、初期空間に対角線について奇のモードも加えた
- [x] **階段状の角の見かけの状態を導波モードとして返す** ✅ 対応済み
  - 空気中の Si の円柱で、Si の屈折率 3.48 を超える neff 4.64 を返していた。neff の上限 (誘電体だけなら最大の屈折率) を超えるものを
    除き、数をログに出す
- [x] **幅の広い Si で、y 偏波の基本モードが見つからない** ✅ 対応済み (上から 36 番目にあった)
  - 8 本調べても無ければ、半ベクトルの neff の近くを直接解く
- [x] **複素の固有値のログが「格子を細かくする」と案内する** ✅ 修正 : 細かくしても無くならない。ReadMe にも記載

偏波角の基本モード (`launch = mode 0` / `modes ... excite`、`polarization = full`)

- [x] **斜めの細線で導波モードが 1 つだけのとき「導波しない」と誤る** ✅ 対応済み (第 47 回で入った不具合)
- [x] **指定と違う角度のモードを警告なしに励振する** ✅ 対応済み
  - 30 度に傾いた細線で角度 0 を指定すると、29.5 度のモードを励振しながら 0 度と表示していた。5 度を超えて違えば実際の角度を警告する
- [x] **高次モードと混成した構造で、0 / 90 度でも 2 つのモードが混ざりうなりが出る** ✅ 対応済み
  - 固有モードは多くて 2 組とし、2 組目は目標をよりよく表す場合だけ使う
- [x] **反対称の鏡像面で TE01 と HE21 (TM01 と HE21) が半分ずつ混ざる** ✅ 対応済み : 1 つだけを選ぶ
- [x] **半ベクトルの計算が収束しなかったことを「導波しない」と表示する** ✅ 対応済み
- [x] **片方の偏波だけを励振しても、ログが指定した角度のまま** ✅ 対応済み (実際の角度を表示)
- [x] **`/metadata/mode_neff` が 45 度で丸めによって入れ替わる** ✅ 対応済み (割合が同じなら neff の大きい方)

配線

- [x] **`modes` で 33 本以上を求めたときと、警告の文が長いときの文字列の長さ** ✅ 対応済み
- [x] **`excite` で偏波角のモードが無いとき、代わりにモード 1 を使ったことを示さない** ✅ 対応済み
- [x] **導波モードが `pml` に届いていても警告が無い** ✅ 対応済み (無損失でも電力がゆっくり増減する)
- [x] **偏波角に有限でない値や 360 度を超える値を指定できる** ✅ 入力エラーにした
- [x] **ReadMe・サンプル・テストの規約の記述が古い** ✅ 修正
- [x] **`threads` のテストが、計算機が混んでいると失敗する** ✅ 測り直すようにした

- 残る制約: 境界が曲面や斜めの Si / 空気では、`full` の neff は階段の影響で格子を細かくしても正確になるとは限らない (ReadMe に記載)。
  400 x 400 の完全ベクトルのモード解析は約 1 分・2 GB (疎行列の分解の分、メモリを使う)
- 既存の結果への影響: サンプル 33 件のうち 21 件はビット一致。モードを使う 12 件は反復の経路が変わり、相対 1.7e-5 以内で動く
- 検証: `check_mode_select.py` を 33 → 48 件に増やした (この回の修正前は 14 件が不合格)。疎行列を直接解いた固有値と、
  無作為な約 4,000 構造・18,000 回の計算で本数・順番・値が一致し、誤り 0 件 (不一致だった 1 構造は、参照側が取りこぼしていたことを
  密行列の固有値で確認)。環状・格子状のコアの列 345 回も誤り 0 件。偏波角は無作為な断面で両偏波が導波する 708 回のうち 699 回が
  2 度以内、残りも 7 度以内。CUDA の模擬実行 43 条件 (`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**

# 第 50 回: 境界のセルの平均化 (`smooth = <n>`)

- [x] **曲面・斜めの境界と、格子線に載らない境界の誤差が大きい** ✅ 対応済み (新しいキーワード。第 49 回の残る制約への対応)
  - 以前はセル中心の材料だけを使うので、境界が階段状になり、構造の寸法がセル単位に丸められていた。格子を細かくしても誤差は
    不規則にしか減らない (SiN の円形細線で 80 / 48 / 30 / 20 nm : +7.2e-3 / -5.3e-4 / -4.7e-5 / +1.8e-3)
  - 対応内容: `smooth = <n>` で、セルを n x n 点に分けて比誘電率 (損失を含む) を面積で平均する。屈折率の断面を作る関数だけの変更なので、
    近軸・広角・全偏波・モード解析・テーパに共通で効く。z で断面が変わらない区間では計算し直さない
  - 変更ファイル: `include/obpm.h`、`sol/input_data.c`、`sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`、`data/sample/smooth_nanowire.ofd`、
    `tests/check_smooth.py`
  - 金属・PEC を含むセルは平均しない (平均すると 0 に近い比誘電率になり共鳴する)。`ripfile` には使えない (警告)。TPA の β はセル中心のまま (→ 第 53 回で平均化)
- 残る制約: Si / 空気の円柱 (直径 0.5 um、厳密値 2.754) の完全ベクトルでは、見かけの状態と格子ごとのばらつき (2.62 〜 3.38) は
  消えるが、21 〜 6 nm の格子で 2.78 〜 2.82 になり、細かくしても約 2% の誤差が残る。電界の 2 成分を同じ点に置く差分式の側の問題で、
  平均化では解消しない (SiN / SiO2 では起きない)。**→ 第 52 回の `yee = 1` で解消**
- 検証: 厳密解との差は、円形細線 (HE11) で 3.5e-3 → 7.6e-4 (80 → 20 nm、次数 1.1)、SMF (LP01) で最大 2.6e-5 → 5.8e-6、
  格子線に載らない平板 (TE0 / TM0) で最大 5e-3 → 4e-4。断面積と損失の面積平均は 1e-4 以内。キーワードを省略すると
  サンプル 33 件がすべてビット一致。格子線に載った矩形・金属でも平均化しない場合とビット一致。ctest 22 本合格。
  CUDA の模擬実行 45 条件 (`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**

# 第 51 回: macOS の CI で `input_check` が失敗する

- [x] **長い入力パスの検査が macOS で実行できない** ✅ 対応済み (`tests/check_input.py`。プログラムの変更なし)
  - 原因: 1200 文字の階層を作る検査だが、macOS のパスの上限は 1024 文字で、`os.makedirs` が ENAMETOOLONG になる。
    macOS のビルドは PR では実行しないため、main へのマージ後に見つかった
  - 対応内容: `os.pathconf` の上限に収まる深さまでにする。Linux では従来と同じ 1200 文字、macOS では約 1000 文字の検査になる
- 検証: 上限 1024 文字を手元で再現し、修正前は CI と同じエラー、修正後は 100 項目すべて合格。Linux の通常の条件も 100 項目合格。
  **macOS の実機での確認は、main の CI が次に動いたとき**

# 第 52 回: 完全ベクトルの Yee 格子 (`yee = 1`)

- [x] **Si / 空気の曲面で、完全ベクトルの neff が格子を細かくしても厳密解に近づかない** ✅ 対応済み (新しいキーワード。第 50 回の残る制約への対応)
  - 原因: Ex と Ey を同じ点に置く差分では、界の不連続な所をまたいだ差分が交差項に入る
  - 対応内容: Ex を x に垂直な面、Ey を y に垂直な面の上に置く (Yee 格子)。面の比誘電率は両側のセルの調和平均。
    x・y それぞれ三重対角のままなので、ADI・交差項の反復・分離しない広角・モードソルバの枠組みは変えていない。出力はセル中心の値に直す
  - 副次的な効果: シリコン細線の偽の成長モードが `evdamp = 0.6` で止まる (24 〜 50 分割、dz 0.0125 〜 0.2 um で確認)。
    従来の式は dz が細かいと上限の 1 でも止まらない。ReadMe の目安 (0.4 の見積もり) を実測に直した
  - 変更ファイル: `bpm/wabpm.cpp`・`.cu`、`include/bpm/wabpm.h`、`include/bpm/yee.h` (新規)、`include/obpm.h`、`sol/input_data.c`、
    `sol/solve_bpm.cpp`、`cuda/solve_bpm.cu`、`data/sample/yee_si_nanowire.ofd`、`tests/check_yee.py`、`tests/test_fullvec.cpp` (テスト 14)
- 残る制約: `smooth` を付けないと階段の影響 (0.2% 程度の不規則な誤差) が残る。半ベクトル・スカラーには効かない
- 検証 (直径 0.5 um のシリコン細線、厳密解 2.754070): HE11 の誤差は 25 / 15 nm で -3.7e-4 / -2.4e-4 (従来 +1.4e-2 / +1.6e-2)。
  直径 0.8 um の HE11 / TE01 / HE21 / TM01 は 2.7e-3 以内。1/4 領域と全領域の neff の差 1.5e-13。基本モードの伝搬で電力の変化 1.7e-9、
  弱い吸収での透過率 0.972508 (厳密解の固有値方程式から 0.972420)。金属の平らな境界の表面波の誤差は従来と同程度か小さい。
  弱い屈折率差では従来の格子との差が格子の幅の 2 乗で減る。省略時はサンプル 33 件がビット一致、fiber の output power 3.122506e+02。
  ctest 23 本合格。CUDA の模擬実行 48 条件 (`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**

# 第 53 回: TPA の減衰式と、`smooth` での TPA 係数の面積平均

- [x] **TPA の 1 ステップの減衰に、z の刻みに比例する誤差がある** ✅ 対応済み
  - 原因: `dI/dz = -beta*I^2` の減衰を、ステップの始めの強度のまま `exp(-beta*I*dz)` で掛けていたので、吸収を多く見積もっていた
  - 対応内容: 厳密解 `I/(1 + beta*I*dz)` を使う (界には `1/sqrt(1 + beta*I*dz)`)。近軸・広角・完全ベクトル・Yee 格子、CPU と CUDA の全経路
  - `data/sample/onn_activation.ofd` を広角で計算したときの最深飽和点 (200 W) の透過率:
    50 / 200 / 800 ステップで 修正前 0.29817 / 0.30077 / 0.30141、修正後 0.30161 / 0.30162 / 0.30162
- [x] **`smooth` を付けても TPA 係数はセル中心の材料で決まる** ✅ 対応済み (第 50 回の残り)
  - 対応内容: 屈折率と同じセル・同じ規則で β を面積平均する。テーパ・ツイストは平均した入力断面を変換する
- 既存の結果への影響: `tpa` を使う計算は値が変わる。`onn_activation.ofd` (近軸) の透過率は最大 +0.3% (200 W で 0.30125 → 0.30210)。
  `tpa` を使わない残りのサンプル 32 件はビット一致、fiber の output power 3.122506e+02
- 残る制約: 近軸の伝搬そのものに z の刻みに比例する誤差がある (上流と同じ分割)。同じサンプルの 200 W では、200 ステップで +0.3%。
  修正前は 2 つの誤差が逆向きで一部打ち消し合っていたため、近軸ではこの点だけ誤差が増えて見える。広角にするか、刻みを細かくする
- 検証: 一様媒質のガウシアンの厳密解 ln(1+s)/s (s = 2) = 0.54931 に、2 ステップでも 20 ステップでも 1e-5 以内 (Yee 格子は 7e-4)。
  直径 4 セル程度の円の吸収率の誤差は 8% → 0.5% (Yee 格子 1.3%、テーパ 1.7%。格子を半分にすると約 1/5)。ctest 23 本合格。
  CUDA の模擬実行 50 条件 (`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**
- [x] **`wideangle = 2` の反復の上限 (500 回) が、収束に必要な回数とほとんど同じ条件がある** ✅ 対応済み (この回の PR の CI で見つかった)
  - 症状: CUDA の模擬実行 `fullvec_sym_angle90` が、CI の計算機でだけ警告の違いで不合格。残差は順調に減っているのに 1 ステップが
    500 回で打ち切られ、丸めの違いで警告の出方が CPU 版と CUDA 版で分かれた (TPA の修正前は最大 473 回)
  - 対応内容: 上限を 1000 回にした (CPU / CUDA。収束の判定 1e-10 は変えていない)。同じ条件で必要なのは最大 512 回で、
    入力を 1e-13 ずつ変えた 30 通りなどがすべて収束する。サンプル 33 件の結果はこの変更では変わらない

# 第 54 回: 完全ベクトルの交差項の反復の発散と、数値的な電力の増加の警告

無作為に組み合わせた入力 (形状・偏波角・`yee`・`smooth`・`wideangle`・`evdamp`・励振・`pml`・テーパ・ツイスト・曲げ・TPA・波長掃引) で点検した。
x と y を入れ替えた入力との比較 (`wideangle = 2`、80 条件) と、CUDA の模擬実行と CPU 版の比較 (50 条件) では、数値の不一致は無かった。

- [x] **完全ベクトルの交差項の反復が発散したとき、発散した値を次のステップに渡していた** ✅ 対応済み
  - 症状: シリコン / 空気の `wideangle = 1` では、電力が 10 ステップで 1e51 倍以上になることがあった (警告は出ていた)。
    近軸でも、`smooth` なし・`yee` なしの粗い格子では収束しないステップがあった
  - 対応内容: 50 回の不動点反復で収束しないときだけ、同じ式を BiCGSTAB で解き直す (`fv_krylov`。CPU / CUDA)。収束する条件の結果は変わらない
- [x] **偽の成分の増加で結果が無効になっても、有限の値なら警告が無かった** ✅ 対応済み
  - 対応内容: 利得の無い構造で電力が入力より大きく増えたら、倍率を示して警告する。許容する範囲は、スカラーで 1.05 倍、
    半ベクトル・完全ベクトル・`wideangle = 1` では |E|^2 の和が保存量ではないので、比誘電率の比の 1.5 倍まで
- 残る制約: `wideangle = 1` の半ベクトル・完全ベクトルは、反復が収束しても、大きい屈折率差では分離した式の性質で偽の成分が増える
  (`evdamp` も使えない)。`0` か `2` を使う (ReadMe に記載、実行時に警告)
- 検証: 1 ステップ進めて dz の符号を変えて戻すと厳密に元の界に戻る性質で、修正前は誤差 1e69、修正後は 4e-10 (`test_fullvec` テスト 15)。
  シリコンの無作為な形状 144 条件で、収束しない計算は 36 件から 0 件。警告は `yee_check` で、出る条件と出ない条件の両方を確認。
  サンプル 33 件の結果はこの変更では変わらず、新しい警告も出ない。fiber の output power 3.122506e+02。ctest 23 本合格。
  CUDA の模擬実行 52 条件 (`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**

# 第 55 回: 直交しないモードの電力 (`/trace/modal_power`) と、発散した結果での `obpm_post` の異常終了

- [x] **半ベクトル・完全ベクトルのモード結合率 `/trace/overlap` が、無損失の直線導波路でも z によって振れる** ✅ 対応済み (新しい出力)
  - 症状: SiO2 中の 700 × 220 nm のシリコン細線に y 偏波のガウシアンを入れると 0.28 〜 0.90。モードが直交しないので、
    単純な内積には放射と他のモードの成分が混ざる。割る側の |E|^2 の総和も保存しない
  - 対応内容: 演算子の左固有ベクトル (`wabpm_left_modes`、転置した疎行列の逆反復) で各モードの振幅を求め、`/trace/modal_power` に
    出力する (CPU / CUDA。ログ、`obpm_post`、`tools/plot_ixz.py` にも追加)。`/trace/overlap` は変えていない
  - 計算時間: 120 × 120 格子の完全ベクトルで、モード解析の 1 〜 3 割程度の増加
- [x] **計算が発散した結果 (inf / NaN) を `obpm_post` で描くと、メモリを使い切って落ちる** ✅ 対応済み
  - 入力を無作為に変形して ASan / UBSan 付きで実行した点検 (600 条件) で見つかった。ほかにメモリの誤りは無かった
  - 対応内容: 等高線では有限の最大値を基準にし、inf / NaN は最大の色で描く。折れ線グラフは描かずに、その旨を表示する
- 残る制約: `modal_power` は |E|^2 の面積分なので、屈折率差が大きいと違うモードの間や入射ガウシアンとの比は電力の比からずれる
  (1 を超えることもある)。モードは入力断面を実部だけで解いたものなので、テーパ・ツイスト・曲げ・損失では近似
- 検証: 新しい `modal_power_check` で、ガウシアン励振の z での変化は 7 条件とも 1e-7 以下 (`overlap` は最大で 0.001 〜 0.88 と振れる)、
  1 : 0.5 の重ね合わせの電力比の誤差 1e-8 以下、スカラーは overlap x power と一致。`post_check` に inf / NaN の検査を追加。
  ctest 24 本合格、サンプル 33 件の既存の出力はこの変更では変わらず、fiber の output power 3.122506e+02。
  CUDA の模擬実行 52 条件 (`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**

# 第 56 回: 対称境界でのビーム幅と、`ripfile` での警告漏れ

無作為に組み合わせた入力で、同じ結果になるはずの計算を比べて点検した。波長掃引の最終波長と単独の波長、全寸法と波長を 2 倍にした相似の構造、
対称境界の半領域と全領域 (合わせて 150 条件)、`ripfile` と `geometry` (60 条件)。界・電力・neff の不一致は、
半領域に無い奇モードの番号がずれるもの (仕様) だけだった。それ以外に見つかったのは次の 2 件。

- [x] **`symmetry` を使うと、`/trace` の重心と幅が半分だけのビームの統計になる** ✅ 対応済み
  - 症状: 鏡像面の中心に入れたガウシアンで、幅がビーム全体の値と 4 割違う。重心も鏡像面からずれた値になる (文書にも書かれていなかった)
  - 対応内容: 鏡像を含めたビーム全体の値にする (CPU / CUDA)。電力は従来どおり計算領域内の値 (ReadMe に明記済みの仕様)
- [x] **`wideangle = 1` のスカラーが大きい屈折率差で電力を保存しないという警告が、`ripfile` では出ない** ✅ 対応済み
  - 原因: 材料の屈折率だけを見ていた。`ripfile` があるときは、その値の範囲で判定する
- 検証: `symmetry_check` に全領域との比較を追加 (差は幅の 2e-6 以下。修正前は 0.41 で不合格)、`input_check` に警告の検査を追加 (修正前は不合格)。
  ctest 24 本合格。サンプル 33 件は、対称境界を使うものの重心と幅以外は変わらず、fiber の output power 3.122506e+02。
  CUDA の模擬実行 52 条件 (`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**
- [x] **CUDA の模擬実行の検査が、CI の計算機によって `fullvec_tall_excite` で不合格になる** ✅ 対応済み (PR #36 のマージ後の main の CI で見つかった)
  - 原因: y 偏波のモードだけを求めて x 偏波を入れる条件なので、`/trace/modal_power` の真の値は 0 で、丸めの残り (総パワーの 1e-31 倍) しか
    入らない。第 55 回で出力を足したとき、この量の尺度に下限を付けていなかった。計算の結果に問題は無い
  - 対応内容: `overlap` と同じ規則で、総パワーの 1e-6 倍を尺度の下限にする。総パワーの 1e-11 倍の差は引き続き不合格になる

# 第 57 回: 2 次元 (スラブ) の計算と曲げ損失

曲げの放射損失を、等角写像した 1 次元の固有値問題 (複素座標伸長) と比べたところ、近軸のスカラー以外が 24〜28 倍になった。
原因は曲げではなく、x か y が 1 セルの入力の扱いだった。

- [x] **x か y が 1 セルのとき、その方向が一様にならない** ✅ 対応済み
  - 症状 (コア 2 um、1.5 / 1.45 のスラブ):
    - モードの neff が 1 セルの幅で変わる (幅 2 um で 1.47205、厳密値 1.48234)。幅が狭いとモードが見つからない
    - 広角・半ベクトル・完全ベクトルで `pml` を付けると、無損失のまっすぐな導波路が 3.6e4 /m で減衰する
    - 近軸で x が 1 セルのとき、幅が狭いと界の形が崩れる (幅 0.1 um で基本モードとの重なりが 4e-6。電力は変わらない)。
      y が 1 セルのときは位相が違う
  - 原因: 拡張カーネルとモードソルバは領域外を 0 とし、PML も置いていた。近軸カーネルは三重対角行列の対角に余分な 1 + a が残っていた
  - 対応内容: 1 セルの方向の微分を 0 にする (CPU / CUDA)。`pml` の幅の警告もその方向では出さない
- 検証: `tests/check_slab.py` (`slab_check`) を追加。neff は分散方程式の厳密解と 1e-5、曲げの放射損失は固有値と 1% 以内で一致し、
  1 セルの幅と x / y の入れ替えに依らない (修正前のプログラムでは 59 項目が不合格)。ctest 25 本合格。サンプル 33 件に変化は無く、
  fiber の output power 3.122506e+02。CUDA の模擬実行 56 条件 (4 条件を追加、`--asan`) が CPU 版と一致、CUDA 12.0 でコンパイル。**GPU 実機は未検証**
- [x] **CUDA の模擬実行の検査が、CI の計算機によって `slab_full_x1` で不合格になる** ✅ 対応済み (PR #38 のマージ後の main の CI で見つかった)
  - 原因: 第 56 回の `modal_power` と同じ種類。真の値が 0 の Ey に丸めの残り (Ex の 1e-15 倍) しか入らず、相対値で比べていた。計算の結果に問題は無い
  - 対応内容: 界の成分・フレーム・伝搬マップも、全成分の最大値の 1e-6 倍を尺度の下限にする。Ex の 1e-11 倍の差は引き続き不合格になる
  - 再発防止: 丸めの違う CPU 版 (`-march=native`) と比べる手順を `.claude/rules/cuda.md` に追加。CI の不合格を手元で再現でき、修正後は 56 条件とも合格

# 第 58 回: 境界への斜め入射と、2 次元の広角

平らな境界に斜めに入射したビームの反射率を、横波数ごとの Fresnel の式と比べた (スカラー・半ベクトル・完全ベクトル、1.5 / 1.45・1.5 / 1.6)。
`wideangle = 0` と `2` は 1% 以内で一致し、高コントラスト (1.5 / 2.5) の差も格子を半分にすると 6.3% → 1.6% と 2 次で減る。
`wideangle = 1` だけが 3〜6% 低かった。

- [x] **2 次元 (x か y が 1 セル) の `wideangle = 1` に、x と y の分離の誤差が残る** ✅ 対応済み
  - 原因: 屈折率の項を x と y に半分ずつ割り振っており、一様な方向にも残っていた。2 次元では本来、分離の誤差は無い
  - 対応内容: 1 セルの方向には割り振らず、もう一方にまとめる (CPU / CUDA)。`wideangle = 1` が `2` と同じ結果になり、
    3.48 / 1.0 のスカラーでも電力を保存する (修正前は最大 6% 増減)。電力を保存しないという警告も 2 次元では出さない
- 検証: `slab_check` に反射率・高コントラストの電力・`wideangle = 1` の曲げ損失を追加 (修正前のプログラムでは 7 項目が不合格)。ctest 26 本合格。
  サンプル 33 件に変化は無く、fiber の output power 3.122506e+02。CUDA の模擬実行 57 条件 (1 条件を追加、`--asan`) が CPU 版と一致し、
  丸めの違う CPU 版とも一致。CUDA 12.0 でコンパイル。**GPU 実機は未検証**

# 第 59 回: 伝搬の全経路を、独立に書いた基準解と比べる

これまでの検証は、解析解のある構造か、CPU 版と CUDA 版の比較だった。機能を組み合わせた入力には、独立な正解が無かった。
式の定義だけから差分の行列を組み立てて解く基準解 (numpy) を作り、無作為に作った入力で最後の断面の複素電界 (位相を含む) を比べた。

- 結果: **不具合は見つからなかった**。偏波 4 種 × `wideangle` 3 種、`evdamp`・`yee`・`symmetry`・`bend`・`taper`・`twist`・`tpa`・
  `beamtilt`・`pml`・損失・z 方向の変化の組み合わせで、差は最大 2e-6 (単精度の丸め)
- [x] **機能を組み合わせた伝搬に、独立な検証が無い** ✅ `tests/check_reference.py` (`reference_check`) を追加
  - 104 件を約 5 秒で実行する。どの計算経路でも各機能を必ず通るように割り当てる。許容値は 1e-5
  - 検出力の確認: 式を 9 か所わざと壊したプログラム (ねじりの向き、テーパの刻み、TPA・`evdamp`・曲げの係数 1〜2%、交差項の分母、
    対称境界の符号など) が、すべて不合格になる
  - CI では CUDA の模擬実行版にも同じ基準解を当てる (手元で 104 件とも一致)。**GPU 実機は未検証**
- 分かったこと: 同じ離散式で z だけを厳密に解いた解との差は、`dz` を 100 nm から 25 nm にしても縮まないことがある (半ベクトルで約 2%)。
  界面で不連続な界は横波数の高い成分を含み、その位相が `dz` に追いつかないため。1 nm 以下では dz^2 で収束する。
  Crank-Nicolson 型の解法の性質で、実装の誤りではない
- 対象外: `smooth`、`ripfile`、モードによる励振、`pml` を使わない吸収体、`wlsweep` (第 60 回で対象に加えた)

# 第 60 回: 独立な基準解の対象を、残りの機能と出力に広げる

第 59 回の対象外だった機能と、最後の断面以外の出力を、同じ基準解と比べた。

- 結果: **不具合は見つからなかった**。食い違いはすべて基準側の都合だった (形状の境界から 1e-6 以内の標本点の扱い、真の値がほぼ 0 の量を相対値で比べたこと)
- [x] **モード・平均化・吸収体・途中の断面の出力に、独立な検証が無い** ✅ `reference_check` を 104 件から 143 件に拡張 (約 7 秒)
  - 追加した対象: `smooth`、`ripfile` (`.h5` の 3 次元と `.csv`)、`pml` を使わない吸収体、`wlsweep` / `powersweep` の最後の点、
    `frames` (複素電界を含む)・`Ixz`・`Iyz`・`/trace` の電力、ピーク、重心、幅、`modes` の neff と本数、`launch = mode`
  - 許容値は 1e-5。吸収体の入力は効き目を出すため寸法を 30 倍にしており、位相の丸めも大きいので 3e-5
  - 検出力の確認: 吸収係数の 3%、平均化の損失と TPA 係数、`/trace/z` の 1 段のずれ、近軸のテーパの 1 段のずれ、`ripfile` の z の添字を
    壊したプログラムが、すべて不合格になる
  - モード解析は別に、無作為な 130 断面の 605 本で、本数と neff が密行列の固有値と一致 (差は最大 2e-7)
- 対象外: 完全ベクトルの基本モードを偏波角で合成する励振 (`mode_select_check`)、`/trace/overlap` と `/trace/modal_power` (`modal_power_check`)。
  CUDA の模擬実行版も 143 件とも一致。**GPU 実機は未検証**
