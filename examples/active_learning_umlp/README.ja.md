# 機械学習ポテンシャルではじめるabICS

[English](README.md)

MgAl<sub>2</sub>O<sub>4</sub>スピネルのMgとAlの並び方は、温度によってどう変わるでしょうか。
正常スピネルでMgが占める8サイトのうち、Alが占める割合を**反転度（DOI）**と呼びます。
例えば、8サイトのうち2つをAlが占めると、反転度は2/8 = 0.25です。
ここでは600～2,000 Kで反転度を求め、訓練データを増やしたときに曲線がどう変わるかを調べます。

使うモデルは2つです。学習済みの汎用機械学習ポテンシャル **SevenNet-Omni** で、原子位置とセルを
動かして安定な構造に近づけ（構造緩和）、エネルギーを計算します。そのデータから
**ænet** で、固定した格子上の原子配置を入力として、**構造緩和後のエネルギー**を
すばやく予測する **on-latticeモデル**を訓練します。abICSはこのモデルを使い、
試行ごとに構造緩和を繰り返すことなく、Monte Carlo計算で各温度の原子配置を
サンプリングします。ここでのMonte Carlo計算では、格子上のMgとAlを入れ替える
試行を繰り返し、温度によってどのような配置が現れるかを調べます。

ここでは **Linux・NVIDIA GPU 1枚・CPU 8プロセス分・Python 3.12** を使い、
ASE（Atomic Simulation Environment）で構造を1つずつ緩和します。
CPUでの実行、別のポテンシャルの利用、TorchSimで複数の構造をまとめて計算する方法は
[詳細ガイド](docs/reference.ja.md)にまとめています。

より大きな系を扱う[陽イオン192個のスピネルの例](spinel192/README.ja.md)では、
TorchSimとcuEquivarianceを使って、参照計算1回につき300配置を緩和します。

## 1. 計算機を準備する

Git、MPI（8プロセスでサンプリングするため）、CMake、Fortranコンパイラ、BLAS/LAPACK
（ænetをビルドするため）が必要です。Ubuntuでは次でインストールできます。

```sh
sudo apt install git cmake build-essential gfortran libblas-dev liblapack-dev openmpi-bin libopenmpi-dev
```

共同利用計算機では、これらがすでに用意されている場合があります。その場合は計算機の
案内に従ってMPIとコンパイラの環境をロードしてください。計算は **CPU 8タスク・GPU 1枚**を
確保したジョブ内で実行します。[クラスタでの実行例](docs/reference.ja.md#slurm)
にSlurmの指定例があります。

以下の手順ではcondaを使います。未導入なら、先に
[Miniforge](https://github.com/conda-forge/miniforge#install)をインストールしてください。

## 2. abICSをインストールし、作業ディレクトリにコピーする

以下は検証に使った **PyTorch 2.8.0のCUDA 12.6版（`cu126`）**をインストールする例です。
[PyTorch公式のインストール手順](https://pytorch.org/get-started/previous-versions/)の**v2.8.0**の項目と
[NVIDIAのCUDA互換性ガイド](https://docs.nvidia.com/deploy/cuda-compatibility/minor-version-compatibility.html)で、
GPUとドライバーに対応したCUDA版を確認し、必要に応じて`--index-url`を変更してください。
同梱のrequirementsに合わせて`torch==2.8.0`は維持します。PyTorchの版を変更する場合は、
他のパッケージとの互換性も確認する必要があります。

このガイドを含むabICSのローカルリポジトリの最上位ディレクトリで作業を始めます。
手元にない場合は[abICSのリポジトリ](https://github.com/issp-center-dev/abICS)から
このガイドと同じ版を取得してください。コピー先には、まだ存在しないディレクトリを指定します。
ここでは`~/abics-work/spinel`を使います。

```sh
abics_src="$PWD"
conda create -n abics_spinel python=3.12
conda activate abics_spinel
python -m pip install "$abics_src"
mkdir -p ~/abics-work
cp -r "$abics_src/examples/active_learning_umlp" ~/abics-work/spinel
cd ~/abics-work/spinel
python -m pip install 'torch==2.8.0' --index-url https://download.pytorch.org/whl/cu126
python -m pip install -r requirements-sevennet.txt
```

以降もこの環境を有効にし、コピー先の作業ディレクトリ（`~/abics-work/spinel`）から
コマンドを実行してください。`abics_src`にはローカルのabICSリポジトリのフルパスを保存し、
`python -m pip install "$abics_src"`でそこからabICSをインストールします。
入力ファイルの編集と計算結果の保存は、コピー先で行います。
requirementsファイルには、このチュートリアルに追加で必要なパッケージの版を指定しています。
複数の構造をまとめて計算する場合は[詳細ガイド](docs/reference.ja.md#追加パッケージ)を参照してください。

## 3. ænetをビルドする

ænetの3つのプログラムのうち、`generate`は訓練用データの準備、`train`はモデルの訓練、
`predict`はサンプリング中のエネルギー予測に使います。
作業ディレクトリから、`../aenet`（上記の手順では`~/abics-work/aenet`）にænetを取得し、
CMakeでこれらのプログラムをコンパイルします。

```sh
git clone https://github.com/atomisticnet/aenet.git ../aenet
git -C ../aenet checkout --detach 8f35990f5e3dd6cb296b953448cb11694d0cff3d
cmake -S ../aenet -B ../aenet/build -DBUILD_AENET=ON -DUSE_MPI=OFF -DCMAKE_Fortran_COMPILER=gfortran
cmake --build ../aenet/build --target main --parallel 8
```

検証に使ったænet 2.0.5のコミットを指定しています。

すでにænetをインストールしている場合は、その実行ファイルを使うこともできます。
次のコマンドで、ビルドしたプログラムがある`build/bin`のフルパスを表示します。

```sh
realpath ../aenet/build/bin
```

表示されたパスを、次の設定で使います。別のコンパイラを使う場合やビルドでエラーが
出た場合は、[ænetのインストール手順](https://github.com/atomisticnet/aenet#installation)を参照してください。

## 4. ænetのパスを設定し、SevenNet-Omniをダウンロードする

テキストエディタで`input.toml`を開き、下に示す3つの実行ファイルのパスを変更します。
`/your/path/aenet/build/bin`の部分は、先ほど表示したフルパスに置き換えてください。

```toml
[sampling.solver]
path = '/your/path/aenet/build/bin/predict.x_serial'

[train.exe_command]
generate = '/your/path/aenet/build/bin/generate.x_serial'
train = '/your/path/aenet/build/bin/train.x_serial'
```

**既存のセクション内の値**を変更し、他の設定はそのままにします。
ログインノードなど、インターネットに接続できる環境で次のコマンドを1回実行します。

```sh
abics_download_model input.toml
```

`[mlref.solver]`のモデル名に従ってSevenNet-Omniの重みを取得し、保存先のパスを表示します。
計算ノードからもこのファイルを読めるようにしてください。キャッシュを共有していない場合は
[手元の重みを使う方法](docs/reference.ja.md#手元の重みを使う)を参照してください。
計算中はインターネット接続が不要です。SevenNet-Omniの複数の予測モードのうち、
今回の計算では一貫して`modal = "mpa"`を使います。

## 5. 学習を2サイクル実行する

GPUを確保した環境で、同じconda環境を有効にし、作業ディレクトリに移動します。
次のコマンドで`True`と表示されることを確認します。

```sh
python -c 'import torch; print(torch.cuda.is_available())'
```

訓練に使うエネルギーを同じ条件で比較できるように、**全サイクルで同じ参照モデルと
緩和条件を使います**。`ALloop.progress`や`AL0/`、`MC0/`などの計算ディレクトリ内の
ファイルは編集しないでください。

`abics_al`は**1プロセスだけ**起動してください。サンプリングに必要なMPIプロセスは
`abics_al`が起動します。

```sh
export OMP_NUM_THREADS=1
abics_al input.toml
```

SevenNetがテンソル積の高速化機能を使っていないという警告を出しても、この設定では正常です。
セルの緩和中にSciPyが`logm result may be inaccurate`と表示する場合があります。
検証時の推定誤差は10⁻¹³程度で、すべての緩和が収束しました。

`[al]`の`max_iterations = 2`という指定に従い、次の3段階を2回繰り返します。

| 段階 | 1サイクル目 | 2サイクル目 |
| --- | --- | --- |
| 参照計算 | MgとAlをランダムに配置した40構造をSevenNet-Omniで緩和します（`AL0/`）。 | 1回目のサンプリングから選んだ40構造をSevenNet-Omniで緩和します（`AL1/`）。 |
| 訓練 | 最初の40構造の緩和後のエネルギーを使ってænetを訓練します。 | 2回分のデータを合わせて訓練します。 |
| サンプリング | 最初のモデルで反転度を求めます（`MC0/DOI.dat`）。 | 更新したモデルで再び反転度を求めます（`MC1/DOI.dat`）。 |

このようにサンプリング結果を使って次に追加する訓練データを選ぶ方法を
**能動学習（active learning）**と呼びます。各サイクルでは、8つのシミュレーション
（**レプリカ**）を並列に実行し、互いに温度を交換します。
参照計算は1レプリカあたり5構造、合計40構造です。

**なぜ緩和前に原子を少し動かすのでしょうか。** MgとAlの配置が同じでも、
結晶の対称性が下がるように構造が歪むと、エネルギーが下がることがあります。
ところが、対称性の高い位置から緩和を始めると、その歪みを生じさせる方向の力が
ゼロになり、歪みを見逃す場合があります。そこで、参照計算では`[mlref.solver]`の
`perturb = 0.01`で各原子をランダムな方向に0.01 Åずつ動かしてから緩和します。
Monte Carlo計算では、元の格子上のMgとAlの配置からænetで緩和後のエネルギーを
予測するため、`[sampling.solver]`では`perturb = 0.0`にします。

最初の訓練時に、`abics_gen_aenet_input`の機能で`aenet_train_input/`が自動生成されます。
SevenNet-Omniの緩和には酸素も含めます。酸素サイトの占有は変わらないので、
on-latticeモデルにはMgとAlの占有状態だけを入力します。

端末には実行中の段階が表示されます。最初のサンプリング中は別の端末で作業ディレクトリに移動し、
`tail MC0/0/obs.dat`で進み具合を確認できます。2サイクルとも終了するまでお待ちください。
各段階を個別に実行する方法やTorchSimでまとめて計算する方法は[詳細ガイド](docs/reference.ja.md)にあります。

## 6. 2つの予測を比べる

```sh
cat MC0/DOI.dat
cat MC1/DOI.dat
cat AL1/convergence.dat
```

`DOI.dat`の先頭3列は、温度（K）、反転度の平均、平均の推定誤差です。
同じ温度の行を見比べてください。訓練データを増やしたときに最も反転度が変化したのは
どの温度でしょうか。初期配置、訓練、サンプリングに乱数を使うので、値は実行ごとに変わります。

![訓練用の構造を40件追加する前後の反転度の曲線](docs/doi-two-cycles.png)

[この計算例](docs/validation.ja.md)では800 Kで変化が最も大きく、0.241から0.053に下がりました。
誤差棒は各ファイルの3列目の値です。

`AL1/convergence.dat`では、**最初のモデル**が追加の40構造のSevenNet-Omniエネルギーを
再訓練前にどれだけ正確に予測できたかを確認できます。`all`行の二乗平均平方根誤差（RMSE）を
見てください。個々の値は例えば`AL1/0/energy_corr.dat`に、レプリカ0でのænetの予測値、
SevenNet-Omniの参照値（いずれもセルあたりのeV）、サンプル番号の順で記録されます。
`AL0`では訓練済みのモデルがまだないため、予測値は`NaN`です。

2回目のモデルの誤差も調べる場合は、[追加の参照計算](docs/reference.ja.md#2回目のモデルを評価する)を参照してください。

**2サイクルは手順を学ぶための例です。** 反転度の曲線が安定するまで学習サイクルを
増やしましょう。その後、訓練済みのænetモデルを固定して**より長いMonte Carlo計算**を
行い、サンプリングの収束を確認します。レプリカ間の温度交換があまり起きない場合は、
レプリカ数を増やしてみてください。手順は詳細ガイドの
[サンプリングの収束を確認する](docs/reference.ja.md#サンプリングの収束を確認する)を参照してください。

## 計算を再開・延長する

- **再開** — まず、前回のMPIプロセスがすべて終了し、サンプリング用の
  ディレクトリ（例：`MC0`）にもう書き込まないことを確認してください。
  作業ディレクトリで`abics_al input.toml`を再実行します。サンプリング中に
  中断した場合、安全のため最後の書き込みから**120秒**は再開できません。
  サンプリングの終了を確認済みであれば、`abics_al input.toml --force-sampling-restart`
  でこの待ち時間を省けます。途中結果は`al_driver/`に退避され、中断した
  サンプリングを最初からやり直します。
- **延長** — 2サイクルが終わったら、`[al]`で`max_iterations = 3`に変更し、
  同じコマンドを実行すると3サイクル目を追加できます。再実行する前に
  `[sampling]`の`nsteps`を増減すると、次のサンプリングから反映されます。

| 症状 | 確認すること |
| --- | --- |
| GPUの確認結果が`False` | conda環境を有効にし、GPUを確保したジョブ内で確認します。 |
| SevenNet-Omniの重みが見つからない | `abics_download_model input.toml`が表示したパスを計算ノードから読めるか確認します。 |
| GPUメモリ不足 | 他のジョブのGPU使用状況を確認します。CPUを使う場合は新しいコピーの`[mlref.solver]`で`device = "cpu"`に変更します。 |
| 緩和や訓練に失敗 | 緩和は`al_driver/mlref_*.log`、訓練は`al_driver/train_*.log`を読み、ænetの3つのパスを確認します。 |
| MPIのスロット不足 | 8タスクを確保し、[Slurmの設定](docs/reference.ja.md#slurm)を確認します。 |
