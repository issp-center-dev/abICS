.. _sec_tutorial_potts:

***********************************
Potts 模型による入門
***********************************

ここでは、abICS に組み込まれている Potts 模型を用いて、abICS によるサンプリング計算の実行と解析の方法を説明します。
第一原理計算ソルバーも機械学習モデルも不要で、実行時間は計算機や Numba の有無に依存します。
インストールの確認と作業の流れの把握のため、以降の節に進む前にまずこの節を試すことをお勧めします。

入力ファイルは ``examples/potts`` (レプリカ交換モンテカルロ法) および
``examples/potts_pamc`` (ポピュレーションアニーリングモンテカルロ法) にあります。

模型
-------------------------

超立方格子上の強磁性 :math:`Q` 状態 Potts 模型は

.. math::

   \mathcal{H} = -\sum_{\langle i j \rangle} \delta_{\sigma_i, \sigma_j},
   \qquad \sigma_i = 0, 1, \dots, Q-1

で定義されます。和は周期境界条件のもとでの最近接対についてとります。
例題では正方格子上の :math:`Q=2` の場合を扱います。これは Ising 模型と等価で、
熱力学極限では :math:`k_B T_c = 1/\log(1+\sqrt{2}) \simeq 1.135` で相転移を示します。

秩序変数として、abICS は :math:`m = N_0/N - 1/Q` を記録します。
ここで :math:`N` はサイト数、 :math:`N_0` は :math:`\sigma_i = 0` であるサイトの数です。

レプリカ交換モンテカルロ法
--------------------------------------

入力ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~

:math:`8 \times 8` 格子の入力ファイル ``examples/potts/L8/input.toml`` は以下の通りです。

.. code-block:: toml

   [sampling]
   nreplicas = 8
   nprocs_per_replica = 1
   kTstart = 0.9
   kTend = 1.3
   nsteps = 8192 # Number of steps for sampling
   RXtrial_frequency = 64
   sample_frequency = 8
   print_frequency = 1
   reload = false

   [sampling.solver]
   type = 'potts'

   [config]
   Q = 2
   L = [8,8]

- ``[sampling]`` セクションではモンテカルロサンプリングのパラメータを指定します。
  ``kTstart`` から ``kTend`` の間の温度に8個のレプリカ (``nreplicas``) を用意します。
  各レプリカは ``nsteps`` 回のモンテカルロステップを実行し、 ``RXtrial_frequency`` ステップごとに温度の交換を試み、
  ``sample_frequency`` ステップごとに物理量を記録します。
  サンプリング手法は、デフォルトではレプリカ交換モンテカルロ法 (``sampler = "RXMC"``) です。

- ``[sampling.solver]`` セクションではエネルギーを計算するソルバーを指定します。
  ``type = 'potts'`` で組み込みの Potts 模型を選択します。

- ``[config]`` セクションでは模型、すなわち状態数 ``Q`` と格子サイズ ``L`` を指定します。

オプションの ``[config] multistep`` の既定値は ``true`` です。Numba があれば
1スイープをコンパイル済みの関数で実行し、なければ Python 版を実行します。
``multistep = "python"`` で Python 版を明示指定し、``multistep = false`` で単一試行ごとの実行を選択できます。
現行実装では同じ乱数シードで各方式の計算軌跡は一致しますが、乱数生成方法が異なる旧版との一致は保証されません。

詳細は :doc:`../inputfiles/index` を参照してください。
``L16``, ``L24`` ディレクトリには ``L`` だけが異なる入力ファイルがあります。

計算の実行
~~~~~~~~~~~~~~~~~~~~~~~~~

ディレクトリに移動して ``abics_sampling`` を実行します。
MPI プロセス数はレプリカ数以上である必要があります。

.. code-block:: bash

   $ cd examples/potts/L8
   $ mpiexec -np 8 abics_sampling input.toml

.. note::

   MPI プロセス数が ``nreplicas`` より少ない場合は、
   ``ERROR! Please run with at least as many MPI processes as the number of replicas``
   というメッセージを出力して停止します。
   お使いの MPI 実装がコア数を超えるプロセスの起動を拒否する場合は、 ``nreplicas`` を減らすか、
   MPI の対応するオプション (Open MPI では ``--oversubscribe``) を指定してください。

カレントディレクトリに以下のファイルが作成されます。

- ``energy.dat``, ``magnetization.dat``

  7列で、温度、平均値、二次モーメント、分散 (各統計量の直後にその誤差) が出力されます。

- ``logZ.dat``

  5列で、温度、累積対数比 :math:`\log[Z(T)/Z(T_{\max})]` とその誤差、
  隣り合う温度間の対数比とその誤差が出力されます。
  最初の行はサンプリングした最高温度 (ここでは :math:`k_B T_{\max}=1.3`) を基準とし、対数比は0です。
  PAMCとは異なり、RXMCの基準は無限温度ではありません。
  :math:`Z(T_{\max})` が既知でなければ、後述のPAMCの絶対自由エネルギーへの換算式は直接適用できません。

- ``kTs.npy``

  各レプリカの温度。

- ``0``, ``1``, ...

  各レプリカのディレクトリ。 ``obs.dat`` や ``acceptance_ratio.dat`` などの生データが格納されます。

結果の解析
~~~~~~~~~~~~~~~~~~~~~~~~~

レプリカ交換法では、各レプリカは計算中に温度の間を移動します。
``abicsRXsepT`` を用いると、サンプルを温度ごとに並べ直して ``Tseparate`` ディレクトリに格納できます。
プロセス数は ``abics_sampling`` と同じにしてください。

.. code-block:: bash

   $ mpiexec -np 8 abicsRXsepT input.toml

次に、スクリプト ``examples/potts/calc_observables.py`` を用いて、
``Tseparate/<i>/energies.dat`` から各温度での熱平均を計算します。

.. code-block:: bash

   $ python3 ../calc_observables.py

.. note::

   ``calc_observables.py`` を実行する前に ``abicsRXsepT`` を実行しておく必要があります。
   ``Tseparate`` が見つからない場合は、メッセージを表示して終了します。

温度ごとに1行が出力されます (ここでは桁を省略しています。結果は実行ごとに異なります)。

.. code-block:: none

   # 1: T
   # 2,3: e
   # 4,5: spec
   # 6,7: m
   # 8,9: m2
   # 10,11: chi
   # 12,13: u
   0.9 -123.85 0.14 22.58 1.89 0.193 0.013 0.2316 0.0008 0.216 0.006 1.008 0.001
   ...
   1.3 -99.95 0.44 61.74 3.35 0.037 0.012 0.0904 0.0023 0.068 0.002 1.550 0.034

各列は、温度と、それに続く以下の物理量およびその誤差です:
系全体のエネルギー :math:`\langle E \rangle`、
熱容量 :math:`(\langle E^2 \rangle - \langle E \rangle^2)/T^2`、
秩序変数 :math:`\langle m \rangle`、
:math:`\langle m^2 \rangle`、
感受率 :math:`(\langle m^2 \rangle - \langle m \rangle^2)/T`、
Binder 比 :math:`\langle m^4 \rangle/\langle m^2 \rangle^2`。
サンプルの前半は熱平衡化として捨てられ、誤差はブートストラップ法で見積もられます。
この方法ではサンプルを独立とみなすため、連続するサンプルに相関がある場合は不確かさを過小評価することがあります。

エネルギーは基底状態の値 :math:`-2N = -128` に近い値から高温に向かって上昇し、
Binder 比は温度が :math:`T_c` を横切るにつれて1 (秩序相) から増大します。
``L16``, ``L24`` で同じ手順を繰り返すと、サイズ依存性を調べることができます。

ポピュレーションアニーリングモンテカルロ法
--------------------------------------------

ポピュレーションアニーリングモンテカルロ (PAMC) 法では、レプリカを高温から段階的に冷却し、途中でリサンプリングを行います。
副産物として各温度での自由エネルギーが得られます。

入力ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~

入力ファイル ``examples/potts_pamc/L8/input.toml`` は以下の通りです。

.. code-block:: toml

   [sampling]
   sampler = "PAMC"
   nreplicas = 4
   nprocs_per_replica = 1
   kTstart = 2.0
   kTend = 0.5
   kTnum = 16
   nsteps = 16384
   resample_frequency = 4
   sample_frequency = 128
   print_frequency = 1
   reload = false

   [sampling.solver]
   type = 'potts'

   [config]
   Q = 2
   L = [8, 8]

レプリカ交換法との違いは ``[sampling]`` セクションにあります。
``sampler = "PAMC"`` で手法を選択し、温度を ``kTstart`` から ``kTend`` まで ``kTnum`` 点の温度を経て下げていきます。
``resample_frequency`` はレプリカのリサンプリングを行う頻度 (温度点の数を単位とする) を指定します。

計算の実行
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   $ cd examples/potts_pamc/L8
   $ mpiexec -np 4 abics_sampling input.toml

この場合も、MPI プロセス数は ``nreplicas`` 以上である必要があります。
後処理ツールは不要で、以下のファイルが ``abics_sampling`` によって出力されます。

- ``energy.dat``

  温度、 :math:`\langle E \rangle`、 :math:`\langle E^2 \rangle`、
  :math:`\langle E^2 \rangle - \langle E \rangle^2` (それぞれの直後に誤差)。

- ``magnetization.dat``

  秩序変数 :math:`m` についての同様の量。

- ``logZ.dat``

  温度、 :math:`\log Z` とその誤差、隣り合う温度の間の :math:`\log (Z/Z')` とその誤差。

厳密解との比較
~~~~~~~~~~~~~~~~~~~~~~~~~

``logZ.dat`` の :math:`\log Z` は温度無限大の極限を基準としています
(ファイルの最初の行は ``inf 0.0 ...`` です)。
したがって、サイトあたりの自由エネルギーは

.. math::

   -\beta f = \frac{\log Z + N \log Q}{N}

で得られます。

スクリプト ``examples/potts_pamc/exact_ising.py`` (SciPy が必要です) は、
熱力学極限でのサイトあたりのエネルギー、 :math:`-\beta f`、磁化の2乗の厳密な値を :math:`\beta` の関数として出力します。

.. code-block:: bash

   $ python3 ../exact_ising.py > exact.dat

:math:`L=8` (:math:`N=64`) での比較の例を以下に示します。値は実行ごとに変わります。

.. csv-table::
   :header: ":math:`k_B T`", ":math:`(\log Z + N \log 2)/N`", "厳密解", ":math:`\langle E \rangle/N`", "厳密解"
   :widths: 10, 20, 10, 15, 10

   2.0, 1.22, 1.259, -1.26, -1.279
   1.0, 1.98, 2.026, -1.88, -1.873
   0.5, 3.96, 4.000, -2.00, -1.999

結果は厳密な値と数パーセント以内で一致します。
残りの差は、レプリカ数が少ないことと格子サイズが有限であることによるものです。
``nreplicas`` (およびそれに合わせて MPI プロセス数) を増やすと、特に :math:`\log Z` の見積もりが改善します。
