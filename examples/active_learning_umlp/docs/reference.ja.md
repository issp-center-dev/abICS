# 詳しい設定と使い方

[入門チュートリアル](../README.ja.md) · [English](reference.md)

コマンドは[入門チュートリアル](../README.ja.md)の第2節で用意した、
コピー先の作業ディレクトリ（例：`~/abics-work/spinel`）から実行します。

## 追加パッケージ

入門ガイドではPython 3.12と`requirements-sevennet.txt`に記載した版を使います。
CUDA対応のPyTorchを先に入れてください。参照計算にはASEとSevenNetを使います。
バッチ計算を行う場合は、下の[TorchSimの設定](#torchsimで複数の構造をまとめて計算する)に従ってください。
[外部スクリプト](../standalone/README.ja.md)用の`requirements-torchsim.txt`ではOrbもインストールします。

## Slurm

ジョブの投入前にモデルをダウンロードします。`run.sh`に環境を有効にするコマンド、
入門ガイド第5節の`export`と`abics_al input.toml`を記入し、作業ディレクトリから
投入します。次は1ノードでCPU 8タスクとGPU 1枚を確保する例です。

```sh
sbatch --nodes=1 --ntasks=8 --cpus-per-task=1 --gres=gpu:1 \
    --time=04:00:00 --wrap='bash run.sh'
```

Slurmが割り当てたGPUを使い、`abics_al`を直接起動します。
MPIの起動に`srun`を使う計算機では、次の行を**既存の`[al]`セクション内**に追加します。
プロセス数と入力ファイル名は`abics_al`が補います。

```toml
sampling_command = "srun -n {nprocs} abics_sampling {input}"
```

4時間のジョブ内で次の段階を終えられるか`abics_al`が判断できるように、
既存の`[al]`セクションに次の設定を追加します。時間の単位はすべて秒です。
各段階の所要時間の見積もりは実行環境に合わせて調整してください。

```toml
walltime = 14400
walltime_margin = 600
stage_estimates = { mlref = 240, train = 20, sampling = 105 }
```

各段階を始める前に、所要時間の見積もりに10分の余裕を加えても残り時間に
収まるかを確認します。見積もりがない段階は、残り時間が10分を超えていれば
初回の計算を開始します。次のサイクルからは、各段階でこれまでにかかった
最長の時間を使います。

## 手元の重みを使う

`abics_download_model input.toml`が表示したファイルを、必要に応じて共有領域にコピーします。
コピーを使うには、`[mlref.solver]`の`pretrained`の行を次の2行に置き換え、
実際のファイルのパスに変更してください。同じセクションの`modal = "mpa"`はそのまま残します。

```toml
use_pretrained = false
checkpoint = "/shared/models/checkpoint_sevennet_omni.pth"
```

計算ノードからこのファイルを読めることを確認してください。

## 各段階を個別に実行する

新しい作業用コピーを用意し、[入門ガイド](../README.ja.md)に従ってænetのパスと
モデルを準備します。訓練前にænetの設定を確認・変更したいときに便利な方法です。
最初に1回だけ入力ファイルを生成します。

```sh
export OMP_NUM_THREADS=1
abics_gen_aenet_input input.toml
```

次の3つのコマンドを、各段階の正常終了を確認しながら順に実行します。
2サイクル目はこの3つを繰り返します。

```sh
abics_mlref input.toml
abics_train input.toml
mpiexec -n 8 abics_sampling input.toml
```

`exec_mode = "integrated"`では、1プロセスの`abics_mlref`が構造の用意、緩和、
エネルギーの回収をまとめて行います。訓練時には緩和後の構造を格子にマッピングし、
ænetのモデルを`baseinput/`に保存します。サンプリングはMPI 8プロセスで実行します。
自動実行の場合、マッピングの失敗は`al_driver/train_0.log`で、最初のサンプリングの
経過は`al_driver/sampling_0.log`で確認できます。2回目のファイル名の末尾は`_1.log`です。

## 配置ごとの構造緩和

サンプリングでは、どのサイトをMgとAlが占めるかを決めます。参照エネルギーは、その配置で
すべての原子とセルがどう緩和するかにも依存します。対称性の高い位置から始めると、
歪みによってエネルギーが下がる場合でも、力がゼロのまま緩和が進まないことがあります。
初期構造で対称性が等価なサイトには、その対称性に従う力が働く必要があります。
それでも、緩和後の構造では対称性が下がることがあります。各原子をランダムな方向に
0.01 Åずつ動かしてから緩和することで、そのような歪みを探索できます。
ただし、最低エネルギーに到達する保証はありません。複数の歪み方が競合する場合は、
同じ占有配置で初期変位を何通りか試し、緩和後の構造とエネルギーを比較してから
訓練データを選ぶとよいでしょう。

`input.toml`内の2つの`[[mlref.solver.relaxation_stages]]`で緩和の順序を指定します。
まずFIREで`fmax = 0.2`として最大200ステップ進め、次にBFGSで最大1,000ステップ以内に
`fmax = 0.04` eV/Åを満たすまで緩和します。最終段階では原子とセルの両方に働く力で
収束を判定します。未収束の構造のエネルギーは訓練に使いません。

CPUで実行するには、新しい作業用コピーの`[mlref.solver]`で`device = "cpu"`とし、
CUDAの確認を省略します。各段階の実行コマンドは同じです。

## GPUでの高速化

新しい作業用コピーで始めてください。TorchSimによるバッチ計算とSevenNetのテンソル積の
高速化は個別にも組み合わせても使えます。バッチ計算だけでは効果が小さい場合があります。
[計算時間の比較](validation.ja.md#sevennetの計算時間)も参照してください。

### TorchSimで複数の構造をまとめて計算する

入門ガイドで準備したPython 3.12環境で次を実行します。インストール済みの
PyTorch 2.8.0を維持できるように、同梱のファイルでTorchSimと依存パッケージの版を指定しています。

```sh
python -m pip install -r requirements-torchsim-base.txt
```

`input.toml`の最後の緩和段階の後に次を追加します。

```toml
[mlref.batch]
backend = "torchsim"
size = 8
```

検証したPyTorchとTorchSimの組み合わせでは、バッチ内の構造数が変わると
コンパイルに失敗することがあります。各シェルやジョブスクリプトで
`abics_al`または`abics_mlref`を実行する前にTorchDynamoを無効にしてください。

```sh
export TORCHDYNAMO_DISABLE=1
```

この設定では、レプリカをまたいで最大8構造ずつGPU 1枚で計算します。メモリ不足の場合は`size`を
減らして中断したコマンドを再実行してください。`size = 1`でもTorchSimを使います。
ASEを使うときはこのセクションを省きます。MPIによるサンプリングのコマンドは同じです。

### SevenNetのテンソル積を高速化する

FlashTPを使う場合は[SevenNetのインストールガイド](https://sevennet.readthedocs.io/en/stable/user_guide/accelerator.html)
に従って導入し、`[mlref.solver]`内の`device = "cuda"`の直下（最初の緩和段階の前）に
`accelerator = "flash"`を追加します。

代わりに入門ガイドのCUDA 12環境でcuEquivarianceを使うには、次を実行します。

```sh
python -m pip install 'sevenn[cueq12]==0.13.0'
```

続いて同じ位置に`accelerator = "cueq"`を指定します。初回のコンパイルには数分かかる
場合があります。高速化機能は1つだけ選び、入門ガイドと同じく`abics_al input.toml`を
実行します。

## 出力と再開方法

| ファイル | 確認できる内容 |
| --- | --- |
| `AL0/mlip.json` | 参照モデルと計算条件 |
| `AL0/batch.json` | TorchSim使用時のみ。実際の最大バッチサイズ、モデル呼び出し回数、分割・再試行回数 |
| `AL0/0/input0/initial.vasp` | 変位を加える前の配置 |
| `AL0/0/input0/baseinput0/input.json` | 変位を加えた実際の緩和開始構造 |
| `AL0/0/input0/baseinput0/stdout` | 緩和のステップ数と力の最大値 |
| `AL0/0/input0/baseinput0/result.json` | 緩和後の構造と全エネルギー（eV） |
| `AL1/parity.png` | 最初のモデルの予測と参照値の比較（Matplotlibがある場合） |
| `al_summary.dat` | 予測値がある各参照計算の誤差 |

サイクルの途中や合間に、参照モデル、緩和条件、計算方法（ASEまたはTorchSim）、
高速化機能、パッケージのバージョンを変更しないでください。
[計算を再開・延長する](../README.ja.md#計算を再開延長する)も参照してください。

## 2回目のモデルを評価する

2サイクルを終えた時点で、最後の参照計算（`AL1`）で評価したのは`MC0`で使ったモデルです。
`MC1`で使ったモデルも評価する場合は、`max_iterations = 2`のまま次を実行します。

```sh
abics_al input.toml --evaluate-final-model
```

`AL2`に40件の参照計算が追加され、`al_summary.dat`が更新されます。
訓練とサンプリングは次のサイクルに進むまで行いません。2つの誤差の評価には
それぞれ異なるサンプルを使っています。

## サンプリングの収束を確認する

サンプリングによる反転度のばらつきを調べるには、訓練済みのænetモデルを固定します。
`abics_al`の終了後、学習ループとは別に計算できるよう、モデルと入力ファイルを
新しいディレクトリにコピーします。

```sh
mkdir sampling-check
cp -r baseinput input.toml calc_DOI.py MgAl2O4.vasp sampling-check/
cd sampling-check
```

コピーした`input.toml`の`[sampling]`で、まず`nsteps = 6400`を
`nsteps = 25600`に変更してみます。
同じセクションに`seed = 12345`を追加し、`reload = false`のままサンプリングを実行します。

```sh
export OMP_NUM_THREADS=1
mpiexec -n 8 abics_sampling input.toml
```

別の新しいディレクトリで乱数の種を変えて再度計算し、各温度で`DOI.dat`の反転度の
平均値を比較します。さらに`nsteps`を2倍にして、乱数の種を変えたときの差と計算を
長くしたときの変化が、目的に照らして十分小さいか確認します。サンプル間の時間相関により、
`DOI.dat`の誤差が過小になることがあります。

レプリカが低温と高温の間をなかなか行き来しない場合は、温度間隔を狭めてみてください。
例えば`[sampling]`で`nreplicas = 15`にすると、元の8点を含む600～2,000 Kの範囲を
100 K刻みで計算できます。この場合はCPUを15タスク分確保し、`mpiexec -n 15`で実行します。
独立な計算の比較と誤差の評価については、[Orbでの7サイクルの検証例](validation.ja.md#doiの収束確認)も参照してください。

## 別のポテンシャルと自作スクリプト

新しいコピーで`[mlref.solver]`の`type`を選び、必要なパッケージを導入し、
`pretrained`を変更します。SevenNet以外では`modal`を削除します。新しいモデルについて
`abics_download_model input.toml`を実行してください。MACEとOrbはASEとTorchSimの
両方に対応しています。CHGNetではASEを使います。セルを緩和する前に、対象元素と応力への
対応を確認してください。Orbについては[近傍数の比較](validation.ja.md#orbの比較)も参照してください。

自作の計算プログラムを使う場合は[外部スクリプトの例](../standalone/README.ja.md)を参照してください。
スピネルの入力とon-latticeモデルの訓練手順は
[原典のチュートリアル](https://github.com/skasamatsu/abics_umlp)をもとにしています。
