# Kria KV260 Real-Time Karman Vortex Simulation (D2Q9 LBM)

**Language:** [English](./README.md) | 日本語

AMD Kria KV260 Vision AI Starter Kit を用いた，2次元9速度モデル（D2Q9）の格子ボルツマン法（LBM）によるカルマン渦列の流れをリアルタイムで描画するプロジェクトです．

# Demo

![Karman Vortex Demo](images/karman_speed_comparison_512x320.png)

https://github.com/user-attachments/assets/1b99cba1-96be-43eb-a599-2564d0701502

### プロジェクトの「意外性」
Kria KV260は一般的にエッジAIやコンピュータビジョンの用途で使用されますが，本プロジェクトでは「AIアクセラレータ」としての使用ではなく，**自己完結型のFPGAベースの流体シミュレーションの実装**に取り組みました．

設計では，**Kriaが持つ高速オンチップメモリ（UltraRAM）とFPGAの並列計算を使うことで，シミュレーションの作業データをオンチップ上に保持し，外部DDRメモリへのアクセスを大幅に低減**しています．

512 × 160セルのシミュレーション格子において，並列パイプライン処理とコンパクトなデータ構造を組み合わせることで，125 MHzの安定したクロック周波数で毎秒500ステップ以上のシミュレーション処理を達成しています．

また，実機ハードウェア上で24時間以上の安定した連続稼働も実証しています．実測されたボードレベルの消費電力は，アイドル状態からシミュレーション稼働状態への移行で約2Wの増加にとどまっています．

最大の計算スループット（処理能力）を追求するのではなく，限られた（適度な）FPGAリソースを活用して，リアルタイムの流体シミュレーションを低消費電力で実現することに取り組みました．

## Repository Structure（ファイル構成）

```text
.
├── hls/
│   ├── Karman_hls.cpp                           # Vitis HLS カーネルソースコード
│   ├── run_hls.tcl                              # Vitis HLS 合成・export.xo 生成用 Tcl スクリプト
│   └── design_utils.cfg                         # v++ リンク用 AXIポート割り当て・Vivado最適化設定
├── host/
│   └── main.cpp                                 # ホスト側 C++ アプリケーション (XRT + OpenCV)
├── images/
│   └── karman_speed_comparison_512x320.png      # 速度比較のスクリーンショット
├── hardware/
│   ├── karman.xclbin                            # ビルド済み XRT カーネルバイナリ
│   ├── karman.bit.bin                           # ビルド済み FPGA ビットストリーム
│   ├── karman.dtbo                              # ビルド済み デバイスツリーオーバーレイ
│   └── shell.json                               # xmutil ロード用設定ファイル
├── scripts/
│   ├── build_xclbin.sh                          # v++ リンクコマンド例
│   └── run_karman.sh                            # KV260 実機でのファームウェアロード＆実行スクリプト
├── videos/
│   └── karman_fpga_vs_cpu_512x320.mp4           # 実証ビデオ(FPGA vs CPU)
├── Makefile                                     # ホストアプリケーションビルド用 Makefile
├── LICENSE                                      # ライセンスファイル (MIT License)
├── README.md                                    # 英語版 README
└── README_ja.md                                 # 日本語版 README（本ファイル）
```

## Architecture Overview

* **オンチップ完結型のデータ保持（Cell180 / Cell360 パッキング）**
  * 2次元9速度（D2Q9）モデルの9方向の分布関数から，平衡状態との差分だけを抽出し，1方向あたり20bit（1セル合計20bit × 9方向=180bit）の固定小数点データに圧縮（量子化）することで，計算精度を向上．
  * 2セル分（360bit）を1ワードとしてまとめることで，KV260搭載の UltraRAM（50ブロック使用）に全 81,920 セルを格納し，計算ステップごとのDDR読み書きをなくし，高速化を実現．
* **3ラインバッファによる並進（Streaming）処理**
  * 隣接セルからのデータ収集をFPGA内メモリ（BRAM）上の3行分の循環バッファで行い，データを順にずらしながら処理することで，同じメモリ領域の上書き更新時に起きるデータ競合を防止．
* **ハードウェア内での渦度計算・カラーマッピング**
  * 20ステップに1回，FPGA内で流速場から渦度を算出して3×3平滑化とLUTによるRGBA変換を行い，描画用フレーム（約328KB）のみをDDRへ書き出すことで，CPU側の負荷とデータ転送量を大幅に抑制．
* **AXI HP/HPC ポートの分散配置（`design_utils.cfg`）**
  * 初期データ（HP1ポート），描画出力（HP3ポート），円柱マスク・カラーLUT（HPC1ポート）のメモリポートを分離し，配線混雑を避けることでタイミング収束性とバス効率を向上．
* **CPUリファレンス実装との比較モード**
  * プログラム起動時の引数を変えるだけで，同じ量子化精度や境界条件を使ったCPU（OpenMP並列処理）版とFPGA版の動作を切り替えて比較が可能．
* **画像分解能 512 × 160超への挑戦**
  * 今回は ultraRAM を50ブロック使用しましたが，KV260には14ブロック残っています．原理的には画像分解能を 512 × 192 まで上げ，ultraRAM を60ブロック使用という可能性がありますが，タイミング収束と配線混雑の難易度が急激に増加すると推測．

## Getting Started

同梱のビルド済みハードウェアバイナリ（`karman.xclbin`, `karman.bit.bin`, `karman.dtbo`）を使用することで，Vitis 開発環境がなくても Kria KV260 実機上で動作の再現が可能．

### Prerequisites

* **ハードウェア**
  * AMD Kria KV260 Vision AI Starter Kit
  * HDMI対応ディスプレイおよびHDMIケーブル
  * USBキーボード・マウス（またはSSH接続環境）
* **ソフトウェア（KV260 実機側）**
  * 公式 Ubuntu 22.04 LTS イメージ（`iot-limerick-kria-classic-desktop-2204-20240304-165.img.xz` 等）
  * XRT (Xilinx Runtime) および `xmutil` パッケージ
  * OpenCV 4，OpenMP 対応の `g++`，および各種開発用ライブラリ

*(※ソースコードからハードウェアを再ビルドする場合は，ホストPC側に Vitis / Vivado 2022.2 および KV260 ベースプラットフォームが必要です)*

### Installing & Running on Kria KV260

#### Step 1: KV260 の初期セットアップと XRT 環境の構築

公式 SD カードイメージ（`iot-limerick-kria-classic-desktop-2204-20240304-165.img.xz`）で KV260 を起動した直後の環境では，カーネル更新と XRT ランタイムの導入を正しい順序で行う必要があります．

1. **システム全体の更新と先行再起動**
   カーネルの更新を確実に反映させてから XRT ドライバ（DKMS）をビルドするため，最初にシステムを更新して一度再起動します．
   ```bash
   sudo apt update && sudo apt upgrade -y
   sudo reboot
   ```

2. **開発ツール・ライブラリ・XRT ランタイムのインストール**
   再起動後，ビルドに必要なパッケージと `xrt` / `xmutil` をインストールし，設定反映のため再度再起動します．
   ```bash
   sudo apt update
   sudo apt install -y \
     git \
     build-essential \
     pkg-config \
     libopencv-dev \
     uuid-dev \
     ocl-icd-opencl-dev \
     xrt \
     xmutil
   sudo reboot
   ```

#### Step 2: アプリケーションのビルドと実行

再起動後，以下の手順でリポジトリの取得から実行までを行います．

1. **リポジトリのクローン**
   ```bash
   git clone https://github.com/pb-127-deep/kria-kv260-karman-lbm.git
   cd kria-kv260-karman-lbm
   ```

2. **ファームウェアファイルの配置**
   ビルド済みのバイナリ一式を `/usr/lib/firmware/xilinx/karman/` に配置します（`make install-fw` でも実行可能です）．
   ```bash
   sudo mkdir -p /usr/lib/firmware/xilinx/karman
   sudo cp hardware/karman.xclbin hardware/karman.bit.bin hardware/karman.dtbo hardware/shell.json /usr/lib/firmware/xilinx/karman/
   ```

3. **ホストアプリケーションのビルド**
   同梱の `Makefile` を使用して `main.cpp` をコンパイルし，実行ファイル `karman` を生成します．
   ```bash
   make
   ```
   *(※`make` を使わずに直接コンパイルする場合は以下のコマンドを実行してください)*
   ```bash
   g++ -O3 -std=c++17 -fopenmp -pthread host/main.cpp -o karman \
       -I/usr/include/xrt -I/opt/xilinx/xrt/include -I/opt/xilinx/xrt/include/xrt \
       -L/opt/xilinx/xrt/lib -lxrt_coreutil \
       $(pkg-config --cflags --libs opencv4)
   ```

4. **実行（ファームウェアのロードと HDMI リアルタイム描画）**
   同梱の `run_karman.sh` を実行すると，既存アプリのアンロード，`xmutil loadapp karman` による回路書き込み，`xbutil examine` での認識確認の後，シミュレーションが起動します．終了する場合はウィンドウ上で `q` または `ESC` キーを押してください．
   ```bash
   chmod +x scripts/run_karman.sh
   sudo ./scripts/run_karman.sh
   ```

## Running the tests

引数を指定せずに `./karman` を実行すると，KV260 の ARM Cortex-A53（CPU）のみで計算と描画を行う比較モードが起動します．FPGA版と同じカルマン渦のパターンが生成されること，およびステップ実行速度（steps/sec）の違いを確認できます．

```bash
# CPU モードでの実行（比較用）
DISPLAY=${DISPLAY:-:1} ./karman
```

## Rebuilding Hardware from Source (Optional)

Vitis HLS ソースコード（`Karman_hls.cpp`）を変更してハードウェアを再生成する手順は以下の通りです．

1. **Vitis HLS による RTL 合成（`export.xo` の生成）**
   Vitis IDE の Terminal で，Karman_hls.cppを置いてあるディレクトリ`hls/`に移動し，Tcl スクリプトを実行します（ターゲットクロック 125MHz / ターゲットデバイス`xck26-sfvc784-2LV-c`）．
   ```bash
   vitis_hls -f run_hls.tcl
   ```

2. **`v++` によるリンクと `karman.xclbin` の生成**
   プラットフォームのパスをご自身の環境に合わせて書き換えた上で，`design_utils.cfg` を指定して `v++` リンクを実行します．
   ```bash
   v++ -l -t hw \
     --platform /home/<user>/platforms/xilinx_kv260_ispMipiRx_vcu_DP_202220_1/kv260_ispMipiRx_vcu_DP.xpfm \
     --clock.defaultFreqHz 125000000 \
     --save-temps \
     --advanced.param compiler.addOutputTypes=hw_export \
     -o karman.xclbin export.xo \
     --config design_utils.cfg
   ```

   ```bash
   echo "Extracting bit.bin from xclbin..."
   xclbinutil --dump-section BITSTREAM:RAW:karman.bit.bin --input karman.xclbin
   echo "Done!"
   ```

   **重要: `design_utils.cfg` の設定内容**
   AXIポートの帯域分散（`HP1` / `HP3` / `HPC1` への割り当て）と，配置配線後のタイミング収束を高める Vivado 実装戦略を指定するため，`design_utils.cfg` に以下の内容を記述しておきます．
   ```ini
   [connectivity]
   sp=lbm_step_kernel_linebuffer_1.F_init:HP1
   sp=lbm_step_kernel_linebuffer_1.rgba_out:HP3
   sp=lbm_step_kernel_linebuffer_1.cylinder:HPC1
   sp=lbm_step_kernel_linebuffer_1.color_lut_in:HPC1

   [vivado]
   prop=run.impl_1.STRATEGY=Performance_ExplorePostRoutePhysOpt
   ```

3. **`.dtbo` の生成（および .xsa からの作成手順）**
   生成されたハードウェアエクスポート（.xsa）から Vitis / XSCT および Device Tree Compiler (dtc) を用いて karman.dtbo を作成し，`shell.json` とともに KV260 へ転送します．

## Deployment

* **連続稼働時の注意**
  * 本プログラムはデフォルトで `500,000,000` ステップ（500 steps/sec 換算で約200時間）実行されるように設定されています．
  * 長時間の連続テストを行う場合は，KV260 の冷却ファンが正常に動作していることを確認し，SSH経由で実行する際は `tmux` や `screen` などのご利用を推奨します．

## Built With

* [Vitis HLS / Vitis 2022.2](https://www.amd.com/ja/support/downloads/adaptive-socs-and-fpgas/development-tools/2022-2.html) - 高位合成およびハードウェアリンク
* [XRT (Xilinx Runtime)](https://github.com/xilinx/xrt) - ホストCPUとFPGAカーネル間の制御・メモリ管理
* [OpenCV](https://opencv.org) - 描画フレームの拡大表示およびリアルタイムHDMI出力

## Contributing（フィードバック・貢献について）

「動かしてみた」「役に立った」といったご感想や，バグの報告，ドキュメントの改善提案，異なる格子サイズや境界条件での実験結果などの共有（Issue や Pull Request）は歓迎します．皆さまからのフィードバックは，本リポジトリの再現性や品質を高める上で大変参考になります．

なお，公開者は FPGA やソフトウェア開発の専門家ではないため，**個別の環境構築に関するご質問や，エラー・バグに対する技術的なサポート・アドバイス等にはお答えできかねます．** 恐れ入りますが，あらかじめご了承いただけますと幸いです．

## License

* **ソースコードおよびスクリプト類（Vitis HLS, C++, Tcl, Shell, Makefile）:** [MIT License](LICENSE) のもとで公開されています．
* **ビルド済みバイナリ（`.xclbin`, `.bit.bin`, `.dtbo`）:** AMD Vitis/Vivado を用いて生成されたファイルです．これらには AMD/Xilinx のプロプライエタリ IP が含まれており，AMD の利用規約に基づき対象の AMD/Xilinx ハードウェアプラットフォーム上での実行のみを目的として提供されています．

## Acknowledgments（謝辞）

* **ACRiルーム**: FPGA学習の初期（2024年9月〜）に実機に触れる貴重な環境を提供していただきました．
* **『FPGAプログラミング大全 Xilinx編 第2版』（小林優 著）**: 基礎からの学習を支えてくれた道標となった一冊です．
* **オープンソース・フリーウェアコミュニティ**: GitHubをはじめ，開発環境や知見を無償で支えるすべてのコミュニティに感謝します．
* **家族へ**: 日々の試行錯誤を温かく支えてくれた家族，とりわけ妻に心より感謝します．

