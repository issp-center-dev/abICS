# 192個の陽イオンを含むスピネルをGPU 1枚で計算する

[English](README.md) · [入門チュートリアル](../README.ja.md)

MgAl₂O₄の2 × 2 × 2スーパーセル（Mg 64個、Al 128個、O 256個）で、
能動学習を1サイクル実行します。参照計算1回につき、SevenNet-Omniで
**300配置**を緩和します。TorchSimを使ってGPU 1枚で**同時に4構造**を処理し、
cuEquivarianceでSevenNetを高速化します。ænetは固定格子上の陽イオン配置から
構造緩和後のエネルギーを予測するモデルを訓練します。付属の設定では、
訓練用に300配置、モデルの評価用に300配置の**合計600配置**を緩和します。

## 新しい作業ディレクトリを準備する

[入門チュートリアル](../README.ja.md)の第1～3節に従って、abICSとSevenNetの
インストール、`active_learning_umlp`ディレクトリ**全体**の新しい場所へのコピー、
ænetの逐次版のビルドを済ませてください。すでに済んでいる手順は省けます。
以下のコマンドはコピー先の`calc_DOI.py`と`MgAl2O4.vasp`があるディレクトリで
実行します。入門例と同じ名前の`AL0`や`MC0`などが作られるので、計算結果が
混ざらないよう作業ディレクトリを分けてください。

入門例のPython 3.12とCUDA 12対応PyTorchの環境に、TorchSimと
cuEquivarianceを追加します。データ生成と予測には逐次版を使うため、
訓練用のMPI版を別のディレクトリにビルドします。

```sh
python -m pip install -r requirements-torchsim-base.txt 'sevenn[cueq12]==0.13.0'
cmake -S ../aenet -B ../aenet/build-mpi -DBUILD_AENET=ON -DUSE_MPI=ON -DCMAKE_Fortran_COMPILER=gfortran
cmake --build ../aenet/build-mpi --target train.x --parallel 8
realpath ../aenet
```

[spinel192/input.toml](input.toml)の3か所の`/path/to/aenet`を表示されたパスに
置き換えます。`predict.x_serial`、`generate.x_serial`、`train.x_mpi`の
ファイル名が手元の実行形式と一致しているか確認してください。必要に応じて
訓練とサンプリングの両方のMPI起動コマンドを環境に合わせます
（[Slurm](../docs/reference.ja.md#slurm)参照）。
インターネットに接続でき、GPUノードとストレージを共有しているマシンで、
次のコマンドを一度実行してモデルを準備します。

```sh
abics_download_model spinel192/input.toml
```

## 計算を実行して結果を確認する

**CPU 15プロセス分とNVIDIA GPU 1枚**を確保し、同じ環境を有効にして、
作業ディレクトリからドライバーを1つ起動します。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TORCHDYNAMO_DISABLE=1
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
abics_al spinel192/input.toml
```

1. **AL0** で15 × 20個のランダムな配置を生成します。対称性の低下を許すために
   原子を0.01 Åずらし、FIRE、L-BFGSの順で原子位置とセルを緩和します。
   ドライバーはænetの入力を生成し、最初のモデルを訓練します。
2. **MC0** でそのモデルを使い、400～1,900 Kでレプリカ交換モンテカルロ計算を
   各レプリカ6,400ステップ実行します。`MC0/DOI.dat`の第2列が反転度の平均値です。
   反転度は四面体サイト64個のうちAlが占める割合です。
3. **AL1** では`evaluate_final_model = true`の指定により、MC0の各レプリカから
   20配置ずつ選んで参照計算を行います。`AL1/convergence.dat`の`all`行で
   予測誤差を確認できます。セルあたりのRMSE（eV）に1,000/192を掛けると
   陽イオン1個あたりの誤差（meV）になります。

AL0とAL1を合わせて訓練するには、`[al]`の`max_iterations`を2に増やして
ドライバーを再実行します。参照モデルと緩和条件は変えないでください。
1サイクルでは収束を判断できません。まずサイクルを重ねて反転度が安定するかを
確認し、次に同じモデルで計算を長くして[サンプリングの収束](../docs/reference.ja.md#サンプリングの収束を確認する)
を確認します。この例では収束確認用に`spinel192/input.toml`を`input.toml`として
コピーし、MPI 15プロセスで実行してください。サンプリングの乱数の種は
すでに設定してあります。

## バッチサイズの選び方

NVIDIA RTX 6000 Adaで同じ300配置について、起動とファイル入出力を含む
**AL1のみ**の所要時間を測りました。PyTorch 2.8.0+cu126、TorchSim 0.6.0、
SevenNet 0.13.0を使い、各条件で1回ずつ測定しました。FlashTPを基準にすると、
緩和後のエネルギーの差は最大でも陽イオン1個あたり0.025 meV以下でした。

| アクセラレータ | バッチサイズ | 所要時間 | GPUメモリ使用量の最大値 |
|---|---:|---:|---:|
| cuEquivariance 0.9.1 | 4 | 12分13秒 | 11.0 GiB |
| cuEquivariance 0.9.1 | 8 | 12分36秒 | 20.5 GiB |
| OpenEquivariance 0.6.8 | 4 | 13分09秒 | 10.3 GiB |
| FlashTP 0.1.0 | 2 | 22分15秒 | 5.6 GiB |

cuEquivarianceではバッチサイズ4と8で所要時間がほぼ同じで、4のメモリ使用量は
約半分でした。GPUメモリが足りない場合は`[mlref.batch]`の`size`を2に下げます。
参照計算の配置数を維持するには、`[mlref]`の`ndata`は20のままにしてください。
