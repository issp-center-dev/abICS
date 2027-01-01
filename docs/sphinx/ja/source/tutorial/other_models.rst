.. _tutorial_nequip:

*************************************
他のモデルを利用したサンプリング
*************************************

abICSでは、機械学習モデルとして、aenet以外にも、
NequIP, Allegro, MLIP-3, SevenNet, MACE, CHGNet, Orbを利用したサンプリングが可能となっています。
本項では、それぞれのモデルの学習およびサンプリングの方法について説明します。
各モデルの入力ファイル例 ( ``input-<モデル名>.toml`` と学習用の入力ディレクトリ) は
``examples/active_learning_qe/`` にあります。

NequIPを利用したサンプリング
----------------------------------------------

NequIP のインストール
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``nequip`` の利用には、 NequIPのインストールが必要です。
2025年6月現在、NequIP 0.6.2 がサポートされています。

.. note::

   サポートされている NequIP (< 0.7) は、NumPy 2 で削除された ``numpy.in1d``
   を利用するため、 ``numpy<2`` の環境が必要です。Python 3.13 には NumPy 1.x の
   wheel が存在しないため、現状 NequIP 経路は Python 3.13 では利用できません
   (Python 3.12 以前をご利用ください)。

下記コマンドにてインストールします。

.. code-block:: bash

   $ python3 -m pip install wandb
   $ python3 -m pip install nequip==0.6.2
   $ python3 -m pip install "numpy<2"

また、abICSインストール時に ``[nequip]`` オプションを指定すれば、NequIPもインストールされます。

.. code-block:: bash

   $ cd /path/to/abics
   $ python3 -m pip install '.[nequip]'
   $ python3 -m pip install "numpy<2"

いずれのインストール方法でも、上記の ``numpy<2`` 制約が必要です（``[nequip]``
オプションは numpy のバージョンを制約しないため、別途指定してください）。

インプットファイルの準備
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

まず、input_nequip.tomlを準備し、NequIPの実行に必要なパラメータを設定します。
下では、aenetのインプットから変更のある ``[sampling.solver]`` と ``[train]`` を抜粋しています。

.. code-block:: toml

   [sampling.solver]
   type = 'nequip'
   base_input_dir = './baseinput_nequip'
   perturb = 0.0
   ignore_species = ["O"]

   [train]
   type = 'nequip'
   base_input_dir = './nequip_train_input'
   exe_command = { train = 'nequip-train'}
   ignore_species = ["O"]
   vac_map = []
   restart = false

また、NequIPのインプットファイルinput.yamlをnequip_train_input/trainディレクトリに作成します。

.. code-block:: yaml

   root: results/spinel
   run_name: run
   seed: 123
   dataset_seed: 456

   # network
   AllegroBesselBasis_trainable: true
   bessel_frequency_cutoff: 4
   PolynomialCutoff_p: 6
   l_max: 1
   r_max: 8.0
   parity: o3_full
   num_layers: 2

   num_tensor_features: 16
   tensors_mixing_mode: p
   two_body_latent_mlp_latent_dimensions: [32, 64]
   two_body_latent_mlp_nonlinearity: silu
   latent_mlp_latent_dimensions: [64, 64]
   latent_mlp_nonlinearity: silu
   latent_mlp_initialization: uniform
   latent_resnet: true
   env_embed_mlp_latent_dimensions: []
   env_embed_mlp_nonlinearity: null
   env_embed_mlp_initialization: uniform
   edge_eng_mlp_latent_dimensions: [16]
   edge_eng_mlp_nonlinearity: null
   edge_eng_mlp_initialization: uniform

   model_builders:
   - allegro.model.Allegro
   - PerSpeciesRescale
   - RescaleEnergyEtc


   dataset: ase
   dataset_file_name: structure.xyz
   chemical_symbols:
   - Mg
   - Al

   # logging
   wandb: false
   # verbose: debug

   # training
   n_train: 80%
   n_val: 20%
   batch_size: 5
   train_val_split: random
   #shuffle: true
   metrics_key: validation_loss
   use_ema: true
   ema_decay: 0.99
   ema_use_num_updates: true
   max_epochs: 100
   learning_rate: 0.01
   # loss function
   loss_coeffs: total_energy

モデル学習、サンプリングの方法に関してはaenetと同様です。


Allegroを利用したサンプリング
----------------------------------------------

NequIPの拡張として実装されたモデルも、拡張パッケージをインストールし、NequIPの入力ファイルを適切に設定することで、そのまま利用可能です。Allegroは拡張パッケージの一つです。

Allegro のインストール
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

下記コマンドにてインストールします。

2025年6月現在、nequip-allegro 0.3.0 がサポートされています。

.. code-block:: bash

   $ python3 -m pip install nequip-allegro==0.3.0
   $ python3 -m pip install "numpy<2"

.. note::

   Allegro は上記の NequIP (< 0.7) スタック上で動作するため、NequIP と同じく
   ``numpy<2`` の環境が必要で、Python 3.13 では利用できません。

インプットファイルの準備
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

まず、input_allegro.tomlを準備し、Allegroの実行に必要なパラメータを設定します。
下では、aenetのインプットから変更のある ``[sampling.solver]`` と ``[train]`` を抜粋しています。

.. code-block:: toml

   [sampling.solver]
   type = 'allegro'
   base_input_dir = './baseinput_allegro'
   perturb = 0.0
   ignore_species = ["O"]

   [train]
   type = 'allegro'
   base_input_dir = './allegro_train_input'
   exe_command = { train =  'nequip-train' }
   ignore_species = ["O"]
   vac_map = []
   restart = false

また、Allegroのインプットファイル ``input.yaml`` を ``allegro_train_input/train`` ディレクトリに作成します。

.. code-block:: yaml

   root: results/spinel
   run_name: run
   seed: 123
   dataset_seed: 456

   # network
   AllegroBesselBasis_trainable: true
   bessel_frequency_cutoff: 4
   PolynomialCutoff_p: 6
   l_max: 1
   r_max: 8.0
   parity: o3_full
   num_layers: 2

   num_tensor_features: 16
   tensors_mixing_mode: p
   two_body_latent_mlp_latent_dimensions: [32, 64]
   two_body_latent_mlp_nonlinearity: silu
   latent_mlp_latent_dimensions: [64, 64]
   latent_mlp_nonlinearity: silu
   latent_mlp_initialization: uniform
   latent_resnet: true
   env_embed_mlp_latent_dimensions: []
   env_embed_mlp_nonlinearity: null
   env_embed_mlp_initialization: uniform
   edge_eng_mlp_latent_dimensions: [16]
   edge_eng_mlp_nonlinearity: null
   edge_eng_mlp_initialization: uniform

   model_builders:
   - allegro.model.Allegro
   - PerSpeciesRescale
   - RescaleEnergyEtc


   dataset: ase
   dataset_file_name: structure.xyz
   chemical_symbols:
   - Mg
   - Al

   # logging
   wandb: false
   # verbose: debug

   # training
   n_train: 80%
   n_val: 20%
   batch_size: 5
   train_val_split: random
   #shuffle: true
   metrics_key: validation_loss
   use_ema: true
   ema_decay: 0.99
   ema_use_num_updates: true
   max_epochs: 100
   learning_rate: 0.01
   # loss function
   loss_coeffs: total_energy

モデル学習、サンプリングの方法に関してはaenetと同様です。


MLIP-3を利用したサンプリング
----------------------------------------------

MLIP-3 のインストール
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``mlip-3`` の利用には、 MLIP-3のインストールが必要です。

下記コマンドにてインストールします。

.. code-block:: bash

   $ git clone https://gitlab.com/ashapeev/mlip-3.git
   $ cd mlip-3
   $ ./configure --no-mpi
   $ make mlp


インプットファイルの準備
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

まず、input_mlip3.tomlを準備し、mlip-3の実行に必要なパラメータを設定します。
下では、aenetのインプットから変更のある ``[sampling.solver]`` と ``[train]`` を抜粋しています。

.. code-block:: toml

   [sampling.solver]
   type = 'mlip_3'
   path= '~/git/mlip-3/bin/mlp'
   base_input_dir = './baseinput'
   perturb = 0.0
   run_scheme = 'subprocess'
   ignore_species = ["O"]

   [train]
   type = 'mlip_3'
   base_input_dir = './mlip_3_train_input'
   exe_command = { train = '~/git/mlip-3/bin/mlp'}
   ignore_species = ["O"]
   vac_map = []
   restart = false

上記の内、 ``[sampling.solver]`` の ``path`` と ``[train]`` の ``exe_command`` では
MLIP-3の実行ファイル ``mlp`` のパスを指定します。お使いの環境に合わせて変更してください。

また、MLIP-3のインプットファイル ``input.almtp`` を ``mlip_3_train_input/train`` ディレクトリに作成します。

.. code-block:: none

   MTP
   version = 1.1.0
   potential_name = MTP1m
   species_count = 3
   potential_tag =
   radial_basis_type = RBChebyshev
      min_dist = 2.3
      max_dist = 5
      radial_basis_size = 8
   radial_funcs_count = 2
   alpha_moments_count = 8
   alpha_index_basic_count = 5
   alpha_index_basic = {{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, 0, 0, 0}}
   alpha_index_times_count = 5
   alpha_index_times = {{0, 0, 1, 5}, {1, 1, 1, 6}, {2, 2, 1, 6}, {3, 3, 1, 6}, {0, 5, 1, 7}}
   alpha_scalar_moments = 5
   alpha_moment_mapping = {0, 4, 5, 6, 7}

モデル学習、サンプリングの方法に関してはaenetと同様です。

.. _mlip-environments:

SevenNet、MACE、CHGNet 用の Python 環境の準備
------------------------------------------------------

まず、使いたいモデルを一つ選びます。SevenNet 0.13.0 は ``e3nn>=0.5.0`` を、
MACE 0.3.17 は ``e3nn==0.4.4`` を必要とします。
両方を試す場合は、それぞれ別の Python 環境を用意してください。

:doc:`../install/install` で MPI の準備を確認し、abICS のソースツリーの
ルートディレクトリで、モデルごとに仮想環境を作成します。
以下は Python 3.12 で SevenNet を使う例です。MACE または CHGNet を使う場合は、
最初の 2 行の ``abics-sevennet`` を ``abics-mace`` または ``abics-chgnet`` に置き換えてください。

.. code-block:: bash

    $ python3.12 -m venv ~/abics-sevennet
    $ source ~/abics-sevennet/bin/activate
    $ python -m pip install .

GPU を使う場合は、モデルのパッケージをインストールする前に、
GPU とドライバーに対応した PyTorch をインストールしてください。
`PyTorch のインストールガイド <https://pytorch.org/get-started/locally/>`_ と
`過去のバージョンの一覧 <https://pytorch.org/get-started/previous-versions/>`_ を参照してください。
以下の例の SevenNet と MACE は ``torch.jit.script`` に依存するため、``torch<2.16`` を使います。
3 種類のモデルすべてについて、Python 3.12 と PyTorch 2.8.0 の組み合わせで動作を確認しています。

次に、選んだモデルの節にあるインストールコマンドを実行します。
学習とサンプリングには同じ環境を使ってください。
新しいシェルを開いたときは、上記の ``source`` コマンドで再び環境を有効にします。

SevenNetを利用したサンプリング
----------------------------------------------

SevenNetのインストール
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:ref:`準備した仮想環境 <mlip-environments>` で、動作確認済みの SevenNet をインストールし、
abICS からソルバーを読み込めることを確認します。
デフォルトの学習済みモデル ``7net-0`` はパッケージに含まれています。

.. code-block:: bash

    $ python -m pip install "torch<2.16" sevenn==0.13.0
    $ python -m pip check
    $ python -c "from abics.applications.latgas_abinitio_interface.sevennet import SevennetSolver"

学習済みモデルの利用
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

SevenNetでは、モデルを学習してからサンプリングを行う事以外に、
学習済みモデルを利用してサンプリングを行う事も可能です。

学習済みモデルを用いる場合は、 ``[sampling.solver]`` セクションを下記のように設定します。

.. code-block:: toml

   [sampling.solver]
   type = 'sevennet'
   perturb = 0.0

利用する学習済みモデルは ``pretrained`` で指定できます (デフォルト値: ``'7net-0'``)。
指定できるモデル名については SevenNet のドキュメントを参照してください。
複数の計算条件で学習したモデルでは、どの条件に対応する予測を使うかも指定します。
例えば、``[sampling.solver]`` に次の 2 行を追加すると、PBE に対応する予測を使えます。

.. code-block:: toml

   pretrained = "7net-mf-0"
   modal = "PBE"

このモデルで r²SCAN に対応する予測を使う場合は ``modal = "R2SCAN"`` とします。

デフォルトのモデルはそのまま使えます。パッケージに含まれないモデルを使う場合は、
例えば ``pretrained = "7net-omat"`` と指定し、``modal`` は省略します。
ジョブの投入前に、ログインノードでジョブと同じ Python 環境を有効にし、
``mpiexec`` を付けずに次のコマンドを一度実行してください。

.. code-block:: console

    $ abics_download_model sevennet 7net-omat

``abics_download_model input.toml`` でも、``[sampling.solver]`` と
``[[observer.solver]]``、および事前学習済みモデルを使う ``[mlref.solver]`` で
指定したモデルをまとめて準備できます。
SevenNet の保存先はパッケージ内または ``~/.cache/sevennet`` です。
表示されたファイルをすべての計算ノードから読み込めることを確認してください。
``abics_sampling`` と ``abics_postproc`` はモデルをダウンロードしません。
モデルが見つからない場合はエラーで停止します。

デフォルトでは、セルを固定して原子位置を最適化してからエネルギーを評価します。
セルの形状と体積も最適化するには、``[sampling.solver]`` に ``relax_cell = true`` を追加してください。
デフォルトでは BFGS 法を使い、力のしきい値 (``fmax``) を 0.02 eV/Å、ステップ数の上限 (``max_steps``) を 500 とします。
最適化手法とその設定は ``optimizer`` と ``optimizer_options`` で変更できます。
入力座標のままエネルギーを評価するには、``relax = false`` を指定し、
上の例の ``perturb = 0.0`` を残してください。``perturb`` を省略すると、
固定されていない各原子に 0.1 Å のランダムな変位が加わります。
FIRE 法の後に BFGS 法を実行する例は :doc:`../inputfiles/parameter_solver` の ``relaxation_stages`` を参照してください。
GPU を利用する場合は ``device = 'cuda'`` を指定してください。

サンプリングの方法については、aenetと同様です。

モデル学習から実行する場合
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

モデルの学習から実行する場合は、 ``[train]`` セクションを適切に設定の上で、
``[sampling.solver]`` セクションに、
``use_pretrained = false`` を追加する必要があります。
abICS では、格子上の各原子配置から構造緩和後のエネルギーを予測するように SevenNet を学習させます。
学習に使うのはエネルギーのみなので、サンプリング時には ``relax = false`` を指定して
構造最適化を省きます。原子を格子点からずらさないよう、``perturb = 0.0`` も指定します。

.. code-block:: toml

   [sampling.solver]
   type = 'sevennet'
   perturb = 0.0
   base_input_dir = './baseinput_sevennet'
   use_pretrained = false
   relax = false

   [train]
   type = 'sevennet'
   base_input_dir = './sevennet_train_input'
   exe_command = { train = 'sevenn' }
   vac_map = []
   restart = false

以下の例に従って ``sevennet_train_input/train/input.yaml`` を作成します。
この例は SevenNet 0.13.0 で動作を確認しています。原子に働く力のデータがなくても
読み込めるように ``allow_unlabeled: true`` を指定し、``force_loss_weight: 0.0`` と
``is_train_stress: false`` で力と応力の学習を無効にします。

abICS は、今回の学習で検証データに対する評価が最も良かったモデル
(``checkpoint_best.pth``) をサンプリングに使います。SevenNet の既定の評価基準は
検証データに対する ``TotalLoss`` の最小値です。検証データがない場合など、
このモデルが保存されなかったときは、abICS は警告を出して最終エポックのモデルを使います。
``per_epoch: 1`` にしておくと、最終エポックを含む各エポックのモデルが保存されます。
どちらのモデルも利用できない場合は、既存のモデルを更新せずに停止します。

学習済みモデルをファインチューニングする場合、SevenNet はチェックポイントに保存された
正規化パラメータを使います。

一から学習する場合は、``train`` 内の ``continue`` セクションを削除します。
格子上のモデルでは、特に組成が一定の場合、原子配置による原子あたりのエネルギーの差が
非常に小さいことがあります。このような場合に ``scale: per_atom_energy_std`` を指定すると、
どの配置に対しても予測エネルギーがほぼ同じになることがあります。
``scale: 0.1`` のように固定値を指定すると、学習が改善する場合があります。
適切な値は対象とする系によって異なります。

.. code-block:: yaml

   model:  # model keys should be consistent except for train_* keys
       chemical_species: 'Auto'
       cutoff: 5.0
       channel: 128
       is_parity: False
       lmax: 2
       num_convolution_layer: 5
       irreps_manual:
           - "128x0e"
           - "128x0e+64x1e+32x2e"
           - "128x0e+64x1e+32x2e"
           - "128x0e+64x1e+32x2e"
           - "128x0e+64x1e+32x2e"
           - "128x0e"

       weight_nn_hidden_neurons: [64, 64]
       radial_basis:
           radial_basis_name: 'bessel'
           bessel_basis_num: 8
       cutoff_function:
           cutoff_function_name: 'XPLOR'
           cutoff_on: 4.5
       self_connection_type: 'linear'

       train_shift_scale: False   # customizable (True | False)
       train_denominator: False   # customizable (True | False)

   train:  # Customizable
       random_seed: 1
       is_train_stress: False
       epoch: 5

       optimizer: 'adam'
       optim_param:
           lr: 0.004
       scheduler: 'exponentiallr'
       scheduler_param:
           gamma: 0.99

       force_loss_weight: 0.0

       per_epoch: 1  # 各エポックの終了時にモデルを保存

       # ['target y', 'metric']
       # Target y: TotalEnergy, Energy, Force, Stress, Stress_GPa, TotalLoss
       # Metric  : RMSE, MAE, or Loss
       error_record:
           - ['Energy', 'RMSE']
           - ['TotalLoss', 'None']

       continue:
           reset_optimizer: True
           reset_scheduler: True
           reset_epoch: True
           checkpoint: 'SevenNet-0_11July2024'

   data:  # Customizable
       batch_size: 4
       data_divide_ratio: 0.1

       scale: 0.1
       data_format_args:
           allow_unlabeled: true
           index: ':'

       # 検証データがある場合、SevenNet は checkpoint_best.pth を保存します。
       load_trainset_path: ['./structure.xyz']  # Example of using ase as data_format, support multiple files and expansion(*)

モデル学習、サンプリングの方法に関してはaenetと同様です。

MACEを利用したサンプリング
----------------------------------------------

MACEのインストール
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:ref:`準備した仮想環境 <mlip-environments>` で、動作確認済みの MACE をインストールし、
abICS からソルバーを読み込めることを確認します。
PyPI でのパッケージ名は ``mace-torch`` です。

.. code-block:: bash

    $ python -m pip install "torch<2.16" mace-torch==0.3.17
    $ python -m pip check
    $ python -c "from abics.applications.latgas_abinitio_interface.mace import MaceSolver"

学習済みモデルの利用
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

MACEでは、モデルを学習してからサンプリングを行う事以外に、
学習済みモデルを利用してサンプリングを行う事も可能です。

学習済みモデルを用いる場合は、 ``[sampling.solver]`` セクションを下記のように設定します。

.. code-block:: toml

   [sampling.solver]
   type = 'mace'
   perturb = 0.0

mace-torch 0.3.17 のデフォルトは ``"medium-mpa-0"`` です。小さいモデルを使う場合は、
``[sampling.solver]`` に ``pretrained = "small"`` を追加します。

ジョブの投入前に、ログインノードでジョブと同じ Python 環境を有効にし、
``mpiexec`` を付けずに次のコマンドを一度実行してください。

.. code-block:: console

    $ abics_download_model input.toml

``[sampling.solver]`` と ``[[observer.solver]]``、および事前学習済みモデルを使う
``[mlref.solver]`` で指定したモデルをまとめて準備できます。
モデル名が分かっていれば、例えば ``abics_download_model mace small`` と直接指定することもできます。

``abics_sampling`` と ``abics_postproc`` はモデルをダウンロードしません。
モデルが見つからない場合はエラーで停止します。MACE の標準の保存先は ``~/.cache/mace`` です。
ホームディレクトリが共有されていない場合は、モデルの準備時とジョブの実行時の両方で
``XDG_CACHE_HOME`` に同じ共有ディレクトリを指定してください。
表示されたファイルを共有ディレクトリにコピーして使うこともできます。
その場合は ``use_pretrained = false`` とし、``checkpoint`` にコピー先のファイルを指定して、
``pretrained`` は省略します。

デフォルトでは、セルを固定して原子位置を最適化してからエネルギーを評価します。
セルの形状と体積も最適化するには、``[sampling.solver]`` に ``relax_cell = true`` を追加してください。
デフォルトでは BFGS 法を使い、力のしきい値 (``fmax``) を 0.02 eV/Å、ステップ数の上限 (``max_steps``) を 500 とします。
最適化手法とその設定は ``optimizer`` と ``optimizer_options`` で変更できます。
入力座標のままエネルギーを評価するには、``relax = false`` を指定し、
上の例の ``perturb = 0.0`` を残してください。``perturb`` を省略すると、
固定されていない各原子に 0.1 Å のランダムな変位が加わります。
FIRE 法の後に BFGS 法を実行する例は :doc:`../inputfiles/parameter_solver` の ``relaxation_stages`` を参照してください。

サンプリングの方法については、aenetと同様です。

モデル学習から実行する場合
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

モデルの学習から実行する場合は、 ``[train]`` セクションを適切に設定の上で、
``[sampling.solver]`` セクションに、
``use_pretrained = false`` を追加する必要があります。
下の例では、サンプリング時に原子を格子点からずらさないよう ``perturb = 0.0`` とし、
``relax = false`` で構造最適化を省いています。
学習データがエネルギーのみで原子に働く力を含まない場合、学習したモデルの力は信頼できず、
``relax = true`` (デフォルト) では構造最適化が収束しないことがあります。

.. code-block:: toml

   [sampling.solver]
   type = 'mace'
   perturb = 0.0
   base_input_dir = './baseinput_mace'
   use_pretrained = false
   relax = false

   [train]
   type = 'mace'
   base_input_dir = './mace_train_input'
   exe_command = { train = 'mace_run_train' }
   vac_map = []
   restart = false

``mace_train_input/train/input.yaml`` で ``mace_run_train`` の設定を指定します。
以下の例では、構造緩和後のエネルギーを使って MACE-MP の small モデルをファインチューニングします。
ファインチューニングと一からの学習は、どちらも ``mace-torch`` 0.3.17 で動作を確認しました。

.. code-block:: yaml

   name: spinel
   foundation_model: "small"
   multiheads_finetuning: False
   E0s: estimated
   seed: 2024
   train_file: structure.xyz
   max_num_epochs: 5
   device: cpu
   energy_weight: 1.0
   forces_weight: 0.0
   stress_weight: 0.0

``multiheads_finetuning: False`` を指定すると、用意したデータだけでファインチューニングします。
これにより、Materials Project のデータもあわせて学習する計算コストを省けます。

``E0s`` は元素ごとの基準エネルギーを指定するパラメータです。
以下のどちらの方法でも、MACE は訓練用に分けたデータだけを使って基準エネルギーを求めます。

- **ファインチューニングする場合** は、上の例のように ``E0s: estimated`` を指定します。
  MACE は訓練データのエネルギーと学習済みモデルの予測値との差にフィットするように、
  学習済みモデルの基準エネルギーを補正します。
- **一から学習する場合** は、``foundation_model`` と ``multiheads_finetuning`` の行を削除し、
  ``E0s: estimated`` を ``E0s: average`` に変更します。
  MACE は訓練データのエネルギーに基準エネルギーを直接フィットします。

組成が一定の場合、その組成における基準エネルギーの総和だけが決まり、元素ごとの値は一意に決まりません。
どちらの場合も、学習したモデルでサンプリングするために ``use_pretrained = false`` のままにしてください。

この例では動作確認のため、学習を 5 エポックに設定しています。
サンプリングを始める前に、学習に使っていない構造間のエネルギー差の予測精度を確認し、
必要に応じて学習条件を調整してください。その他の学習設定は MACE のドキュメントを参照してください。

モデル学習、サンプリングの方法に関してはaenetと同様です。

Orbを利用したサンプリング
----------------------------------------------

Python 3.10 以上の abICS 環境に ``orb-models`` をインストールします。
以下は Orb v3 で構造を緩和せずにエネルギーを計算する例です。

.. code-block:: bash

    $ python -m pip install orb-models==0.5.5

.. code-block:: toml

    [sampling.solver]
    type = "orb"
    pretrained = "orb-v3-conservative-20-omat"
    device = "cpu"
    relax = false
    perturb = 0.0

ログインノードで ``abics_download_model input.toml`` を一度実行します。
全ランクからキャッシュを参照できるよう、ダウンロード時と計算時に
``CACHED_PATH_CACHE_ROOT`` に同じ共有ディレクトリを設定してください。
GPU では ``device = "cuda"`` を指定します。原子位置の緩和には ``relax = true``、
格子も緩和する場合はさらに ``relax_cell = true`` を指定します。

周期系の Orb v2 または v3 (OMAT/MPA) のモデル名を指定できます。
デフォルトと同じ構成のローカルの重みを使う場合は ``pretrained`` を省略し、
``use_pretrained = false`` と ``checkpoint = "path/to/model.ckpt"`` を指定します。

CHGNetを利用したサンプリング
----------------------------------------------

CHGNetのインストール
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:ref:`準備した仮想環境 <mlip-environments>` で、動作確認済みの CHGNet をインストールし、
abICS からソルバーを読み込めることを確認します。
デフォルトの学習済みモデルはパッケージに含まれています。

.. code-block:: bash

    $ python -m pip install chgnet==0.4.2
    $ python -m pip check
    $ python -c "from abics.applications.latgas_abinitio_interface.chgnet import CHGNetSolver"

学習済みモデルの利用
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CHGNetでは、モデルを学習してからサンプリングを行う事以外に、
学習済みモデルを利用してサンプリングを行う事も可能です。

学習済みモデルを用いる場合は、 ``[sampling.solver]`` セクションを下記のように設定します。

.. code-block:: toml

   [sampling.solver]
   type = 'chgnet'
   perturb = 0.0

この場合、``CHGNet.load()`` のデフォルトモデルを使います。
r²SCAN のデータで追加学習したモデルを選ぶには、``[sampling.solver]`` に ``pretrained = "r2scan"`` を追加します。
これらのモデルは CHGNet に含まれているため、ダウンロードは不要です。
``abics_download_model input.toml`` や ``abics_download_model chgnet r2scan`` で
ファイルの場所を確認できます。

デフォルトでは、セルを固定して原子位置を最適化してからエネルギーを評価します。
セルの形状と体積も最適化するには、``[sampling.solver]`` に ``relax_cell = true`` を追加してください。
デフォルトでは BFGS 法を使い、力のしきい値 (``fmax``) を 0.02 eV/Å、ステップ数の上限 (``max_steps``) を 500 とします。
最適化手法とその設定は ``optimizer`` と ``optimizer_options`` で変更できます。
入力座標のままエネルギーを評価するには、``relax = false`` を指定し、
上の例の ``perturb = 0.0`` を残してください。``perturb`` を省略すると、
固定されていない各原子に 0.1 Å のランダムな変位が加わります。
FIRE 法の後に BFGS 法を実行する例は :doc:`../inputfiles/parameter_solver` の ``relaxation_stages`` を参照してください。

サンプリングの方法については、aenetと同様です。

モデル学習から実行する場合
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

モデルの学習から実行する場合は、 ``[train]`` セクションを適切に設定の上で、
``[sampling.solver]`` セクションに、
``use_pretrained = false`` を追加する必要があります。
下の例では、サンプリング時に原子を格子点からずらさないよう ``perturb = 0.0`` とし、
``relax = false`` で構造最適化を省いています。
学習データがエネルギーのみで原子に働く力を含まない場合、学習したモデルの力は信頼できず、
``relax = true`` (デフォルト) では構造最適化が収束しないことがあります。

.. code-block:: toml

   [sampling.solver]
   type = 'chgnet'
   perturb = 0.0
   base_input_dir = './baseinput_chgnet'
   use_pretrained = false
   relax = false

   [train]
   type = 'chgnet'
   base_input_dir = './chgnet_train_input'
   exe_command = { train = '' }
   vac_map = []
   restart = false

CHGNet の学習は外部コマンドではなく abICS 内部で実行されるため、 ``exe_command`` の値は使われません
(ただし ``exe_command`` キー自体は省略できません)。

また、CHGNetのインプットファイル ``input.yaml`` を ``chgnet_train_input/train`` ディレクトリに作成します。

.. code-block:: yaml

   finetuning : False
   # fit_atomref : True
   batch_size : 4
   train_ratio : 0.9
   val_ratio : 0.05
   learning_rate : 0.004
   epochs : 100
   model_params:
     atom_fea_dim : 8
     bond_fea_dim : 8
     angle_fea_dim : 8
     num_radial : 9
     num_angular : 9
     num_conv : 2
     atom_conv_hidden_dim : 4
     bond_conv_hidden_dim : 4
     mlp_hidden_dims :
       - 16
       - 16
     atom_graph_cutoff : 7.5
     bond_graph_cutoff : 6.0

このインプットファイルは、CHGNetの学習に必要なパラメータを設定するものであり、
abICS側で定義されているものとなります。
各ファイルのパラメータは下記の通りとなります。

- finetuning : ファインチューニングを行うかどうか。デフォルト値: True
- ``fit_atomref`` は学習前に元素ごとの参照エネルギーをフィットするかどうかを指定します。デフォルトはゼロから学習する場合は ``True`` 、ファインチューニングの場合は ``False`` です。
- batch_size : バッチサイズ。デフォルト値: 4
- train_ratio : 学習データの割合。デフォルト値: 0.9
- val_ratio : 検証データの割合。デフォルト値: 0.05
- learning_rate : 学習率。デフォルト値: 0.01
- epochs : エポック数。デフォルト値: 5
- model_params: finetuningがFalseの時に、CHGNetのパラメータとして使用されます。パラメータに関しては https://chgnet.lbl.gov/api#class-chgnet を参照してください。

abICS ではエネルギーのみを使って CHGNet を学習します。
``fit_atomref: True`` の場合、まず学習用に分割したデータだけを使って、元素ごとの参照エネルギー（AtomRef）をフィットします。

- ゼロから学習する場合（``finetuning: False``）は、各元素の原子分率と原子あたりのエネルギーから
  AtomRef を最小二乗法で求めます。
- ファインチューニングする場合（``finetuning: True``）は、事前学習済みモデルで学習用の各構造の
  エネルギーを一度予測します。原子あたりのエネルギーの正解値と予測値の差から元素ごとの補正量を求め、
  事前学習済みモデルの AtomRef に加えます。

.. note::

   **ファインチューニング時の残差フィッティングは実験的な機能です。**
   現時点では予測精度の向上は確認できていません。Orb の参照エネルギーを使い、
   組成を MgAl₂O₄ に固定したベンチマークでは、補正を加えると学習に使っていない構造間の
   エネルギー差の予測誤差が大きくなりました。ファインチューニングでは、ご自身のデータで
   改善を確認できるまではデフォルトの ``fit_atomref: False`` を推奨します。

どちらの学習方法でも、CHGNet の初期値をそのまま使うには ``fit_atomref: False`` を指定します。
上の例のようにこの行をコメントアウトしておくと、学習方法に応じたデフォルト値が使われます。
いずれの場合も学習中は AtomRef を固定し、保存したモデルの予測値にはその寄与が含まれます。

AtomRef を求める際に組成行列のランクをログに出力します。
組成が一定の場合はランクが 1 となり、その組成での平均参照エネルギーだけが決まります。
グランドカノニカルサンプリングを行う場合は、想定する組成変化を学習データに含め、
学習に使っていない構造でその変化に伴うエネルギー差を検証してください。

モデル学習、サンプリングの方法に関してはaenetと同様です。
