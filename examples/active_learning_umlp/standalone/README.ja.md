# 外部スクリプトで構造を緩和する

[English](README.md) · [入門ガイド](../README.ja.md)

ファイルを介して自作のプログラムと連携するための例です。入門ガイドではabICSから
SevenNet-Omniを直接呼び出します。ここでは`type = "user"`を指定し、2回の`abics_mlref`の間に
Orbを使う外部プログラムでエネルギーと緩和後の構造を用意します。

入門ガイドに従って環境とænetを準備し、**親ディレクトリを丸ごと新しくコピー**します。
`calc_DOI.py`と`MgAl2O4.vasp`があるディレクトリから実行してください。
入門ガイドの`requirements-sevennet.txt`を以下の`requirements-torchsim.txt`に置き換えます。
ænetの3つの実行ファイルのパスは`standalone/input.toml`に設定し、以降もこの入力を使います。
最初に1回だけ重みを取得し、モデル名の後に表示されたパスを`ORB_WEIGHTS_PATH`に指定します。
計算ノードからも読めるパスを使ってください。

```sh
python -m pip install -r requirements-torchsim.txt
abics_download_model orb orb-v3-conservative-20-omat
export ORB_WEIGHTS_PATH=/absolute/path/to/the/downloaded/file
export OMP_NUM_THREADS=1
export TORCHDYNAMO_DISABLE=1
abics_gen_aenet_input standalone/input.toml
```

各サイクルの最初に、計算する配置とディレクトリ一覧`rundirs.txt`を用意します。

```sh
mpiexec -n 8 abics_mlref standalone/input.toml
```

一覧にあるディレクトリの処理には、以下の**どちらか一方**を選びます。
GPU 1枚でまとめて計算する場合はTorchSimを使います。

```sh
python standalone/run_umlp_torchsim.py --batch-size 8
```

CPUで1構造ずつ計算する場合はASEを使います。

```sh
while IFS= read -r directory; do
    python standalone/run_umlp_ase.py "$directory" || exit 1
done < rundirs.txt
```

スクリプトは入力の`structure.vasp`を`structure_norel.vasp`として保存します。
成功した場合は原子順を保った緩和後の`structure.vasp`と、全エネルギー（eV）を記した
`energy.dat`を出力します。自作スクリプトでも同じ出力を用意してください。
計算方法を変更するときは単位、対応元素、応力への対応を確認します。
この例のスクリプトは既存の結果があると停止します。緩和が失敗したら
`torchsim_relaxation.json`または`ase_relaxation.json`を確認し、新しいコピーでやり直します。
すべての参照計算が成功したら、結果の回収、訓練、サンプリングを実行します。

```sh
mpiexec -n 8 abics_mlref standalone/input.toml
abics_train standalone/input.toml
mpiexec -n 8 abics_sampling standalone/input.toml
```

2サイクル目は配置を用意するところから繰り返します。入門ガイドに従って
`MC0/DOI.dat`と`MC1/DOI.dat`を見比べてください。
