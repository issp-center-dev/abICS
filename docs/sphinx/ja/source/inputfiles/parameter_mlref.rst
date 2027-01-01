.. highlight:: none

[mlref] セクション
-------------------------------

格子上モデルの訓練と精度評価に使う参照データの作成方法を設定します.
初回 (AL0) はランダムに作成した配置を使います. 2 回目以降は直前の
モンテカルロ計算の各レプリカから配置を選びます.

  ::
  
        [mlref]
        nreplicas = 3
        ndata = 50


入力形式
^^^^^^^^^^^^
``keyword = value`` の形式でキーワードとその値を指定します.
また, #をつけることでコメントを入力することができます(それ以降の文字は無視されます).

キーワード
^^^^^^^^^^

- レプリカに関する指定

    -  ``nreplicas``

       **形式 :** int型 (自然数)

       **説明 :** レプリカ数を指定します.

    -  ``ndata``

       **形式 :** int型 (自然数)

       **説明 :** 取り出すデータ（原子配位）の数
    
    -  ``sampler``

       **形式 :** 文字列 ("linspace" or "random", デフォルトは "linspace")

       **説明 :** :math:`N` 個生成されている MC サンプルから :math:`N_\text{data}` のデータをどのようにして取り出すか. 

          - "linspace"

            ``numpy.linspace(0, N-1, num=ndata, dtype=int)`` を用いて等間隔に取り出す

          - "random"

            ``numpy.random.choice(range(N), size=ndata, replace=False)`` を用いたランダムサンプリング

    -  ``seed``

       **形式 :** int型 (デフォルトは 0)

       **説明 :** 乱数のシード. 正の値を指定すると, 初回の原子配置の生成, 原子座標の摂動(``perturb``), ``sampler = "random"`` のサンプリングが再現可能になります(レプリカごとに ``seed + 137 * (レプリカ番号)`` が用いられます). 0 の場合はシードを固定しません.

- 実行方式に関する指定

    -  ``exec_mode``

       **形式 :** 文字列 ("staged" or "integrated", デフォルトは "staged")

       **説明 :** ``abics_mlref`` の実行方式.

          - "staged"

            従来の方式. ``abics_mlref`` は第一原理計算ソルバーの入力ファイルを書き出して終了し,
            ユーザーがソルバーを実行したあと, 再度 ``abics_mlref`` を実行して結果を回収します
            (``abics_mlref`` は ``[mlref]`` の ``nreplicas`` 個の MPI プロセスで実行します).

          - "integrated"

            各ステップで **mpiexec や srun を付けずに** ``abics_mlref input.toml`` を 1 回実行します.
            このプロセスが配置の生成から参照計算, 結果の回収までを行います.
            ``[log]`` を省略すると MPI を使わずにログを出力します.

            SevenNet, MACE, CHGNet, Orb はこのプロセス内で実行します. 下記の設定例を参照してください.
            外部ソルバーを使う場合は libEnsemble をインストールし (``pip install libensemble``),
            ``[mlref.solver]`` に ``path`` と ``run_scheme = "subprocess"`` を指定します.
            MPI での起動方法は ``[mlref.integrated]`` で設定します. libEnsemble はコマンドを
            空白で分割するので, 作業ディレクトリと ``scratch_dir`` のパスに空白を含めないでください.
            再実行時には完了した段階をスキップします.

- ``[mlref.integrated]`` サブセクション(``exec_mode = "integrated"`` のとき)

    SevenNet, MACE, CHGNet, Orb では ``retries`` のみ指定できます. 他の項目は外部ソルバー用で,
    指定するとエラーで停止します.

    -  ``nworkers``

       **形式 :** int型 (自然数, デフォルトは 1)

       **説明 :** 同時に実行するソルバーの本数(libEnsemble のワーカー数).

    -  ``nprocs``

       **形式 :** int型 (自然数, デフォルトは 1)

       **説明 :** ソルバー 1 本あたりの MPI プロセス数.

    -  ``nthreads``

       **形式 :** int型 (自然数, デフォルトは 1)

       **説明 :** MPI プロセスあたりのスレッド数(ソルバーのコマンドライン生成に渡されます).

    -  ``timeout``

       **形式 :** float型 (秒, デフォルトは 0)

       **説明 :** ソルバー 1 本の実行時間の上限. 超えると強制終了して失敗扱いにします. 0 は無制限.

    -  ``retries``

       **形式 :** int型 (0 以上, デフォルトは SevenNet, MACE, CHGNet, Orb では 0, 外部ソルバーでは 1)

       **説明 :** ソルバーが失敗したときに追加で試行する回数.
       上記の MLIP では毎回同じ保存済みの初期構造から計算します.
       構造緩和が ``max_steps`` までに収束しなかった場合, 再試行しても通常は同じ結果になります.
       TorchSim では ``retries = 0`` でも, バッチ計算が失敗するとバッチを分割して計算します.

       それでも失敗した配置があると ``abics_mlref`` は原因を表示して終了コード 1 で終わり,
       ``ALloop.progress`` は更新しません. 原因を取り除いて再実行すると失敗した配置だけが計算されます.

       この回数とは別に, libEnsemble の ``MPIExecutor`` は起動から 2 秒以内に終了したソルバーを
       「起動失敗」とみなし, 5 秒, 10 秒, 15 秒, 20 秒の待ち時間をおいて最大 5 回まで同じ出力ファイルの
       まま起動し直します. この再起動は ``retries`` には数えられず, ``abics_mlref.done`` やエラーメッセージの
       試行回数にも現れません. 実行ファイルや入力の欠落などで即座に終了するソルバーでは,
       1 回の試行に約 50 秒かかり, エラーが報告されるまで時間がかかります
       (``AL<n>/libE/ensemble.log`` に ``(Retry n)`` として記録されます).

    -  ``output_wait``

       **形式 :** float型 (秒, デフォルトは 10)

       **説明 :** ソルバーの終了後, 出力ファイルが読めるようになるまで待つ最大時間.
       共有ファイルシステムでは別ノードが書いたファイルが見えるまでに遅れがあるため,
       この時間内は読み直しを繰り返します.

    -  ``scratch_dir``

       **形式 :** 文字列 (デフォルトは空. ``~`` と環境変数を展開します)

       **説明 :** 指定すると, ソルバーの入力をこのディレクトリの下の ``abics_mlref_ALn_<unique>/`` に
       コピーしてそこで実行し, 終了後に出力を ``ALn/RANK/inputXX/baseinputK`` へコピーして
       スクラッチ側を削除します(実行ごとに独立したディレクトリを作成します。強制終了時に残った領域は手動で削除してください).
       空の場合はその場で実行します.
       コピーは ``abics_mlref`` が動いているノードで行われるため, **このディレクトリはソルバーが
       実行されるノードからも同じパスで見える必要があります** (共有のスクラッチ領域, または
       1 ノードのジョブでのノードローカル領域). 複数ノードのジョブでノードローカルな領域を
       使うことは現状できません.

    -  ``copy_back_exclude``

       **形式 :** 文字列のリスト (デフォルトは空)

       **説明 :** ``scratch_dir`` からコピーして戻さないファイルのパターン(例: ``["*.wfc*", "*.save"]``).
       パターンはファイル名, 相対パス, および途中のディレクトリ名のそれぞれと照合されるので,
       ``"*.save"`` は ``pwscf.save/`` 以下全体を除外します. MPI ランチャの machinefile は常に除外されます.

    -  ``cores``

       **形式 :** int型 (デフォルトは 0)

       **説明 :** ソルバーの実行に割り当てるコアの総数(libEnsemble の resource set の数.
       各ソルバー実行が ``nprocs`` 個を使います). 0 のときは ``nworkers * nprocs`` とみなします.
       ``nprocs`` 未満の値は指定できません. ジョブで確保したコア数に ``nworkers * nprocs``
       (または ``cores``)が収まるように設定してください. 複数ノードにまたがる割り当ての検査は行いません.

  例::

        [mlref]
        nreplicas = 8
        ndata = 50
        exec_mode = "integrated"

        [mlref.integrated]
        nworkers = 16     # 16 本の DFT を同時に実行
        nprocs = 8        # 1 本あたり 8 MPI プロセス
        timeout = 3600
        retries = 1
        scratch_dir = "/scratch/$USER"
        copy_back_exclude = ["*.wfc*"]

        [mlref.solver]
        type = "qe"
        path = "pw.x"
        run_scheme = "subprocess"
        base_input_dir = "./baseinput_ref"
        perturb = 0.05

.. - その他
..
..     -  ``output_frequency``
..
..        **形式 :** list型 (自然数)
..
..        **説明 :**  ``nsteps`` をRXMC計算で出力される配置の数（ ``[replica]`` セクションの ``nsteps/sample_frequency`` の値）のうち何ステップまでを取り出すかのステップ数、 ``sample_frequency`` を配置を抜き出してくる間隔として、 [ ``nsteps`` , ``sample_frequency`` ] のlist形式で配置を抜き出す間隔を指定します(抜き出す最初のステップ数は0に固定しています)。その配置に対応する第一原理計算ソルバーの入力ファイルが各フォルダ内に作成されます。

学習済みポテンシャルで参照データを作る
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

例えば MACE で構造を緩和し, 緩和前の格子上の配置から緩和後のエネルギーを予測するように
ænet を訓練できます. ``input.toml`` の ``[config]``, ``[train]``, ``[sampling]`` はそのまま使い,
参照計算の設定を以下のように置き換えます. この例ではレプリカ数を 8 としています.

.. code-block:: toml

   [mlref]
   exec_mode = "integrated"
   nreplicas = 8
   ndata = 5

   [mlref.solver]
   type = "mace"
   pretrained = "small"
   device = "cuda"
   perturb = 0.01
   relax = true
   relax_cell = true

   [[mlref.solver.relaxation_stages]]
   optimizer = "FIRE"
   fmax = 0.2
   max_steps = 200

   [[mlref.solver.relaxation_stages]]
   optimizer = "BFGS"
   fmax = 0.04
   max_steps = 1000

使用するソルバーのパッケージをインストールし, ログインノードで一度
``abics_download_model input.toml`` を実行します. モデルの保存先は計算ノードからも
見えるようにしてください. ジョブ内で ``abics_mlref input.toml`` を実行すると,
モデルを一度だけ読み込み, 各レプリカ 5 配置ずつ, 計 40 配置を 1 枚の GPU で順に計算します.
CPU を使う場合は ``device = "cpu"`` とします. ソルバーの実行ファイルや入力テンプレート,
libEnsemble, ユーザー定義の Python 関数は不要です.

``type = "sevennet"``, ``"chgnet"``, ``"orb"`` でも同様です. ``pretrained = "small"`` の行を削除して
デフォルトのモデルを使うか, 各ソルバーに対応するモデル名に変更してください.
Orb のデフォルトは ``"orb-v3-conservative-20-omat"`` です. 手元の Orb の重みを使う場合は
このモデルと同じ構成のものを用意してください.
Orb の参照計算では GPU でのエネルギーのバッチサイズ依存性を抑えるため,
ASE と TorchSim の両方で ``float32-highest`` を使います.
サンプリング時の ``float32-high`` より計算に時間がかかる場合があります.

手元のファイルを使う場合は ``pretrained`` の代わりに ``use_pretrained = false`` と
``checkpoint = "./models/my_model.model"`` (MACE の例) を指定します.
参照計算中にモデルをダウンロードすることはありません.

この例では FIRE で予備緩和し, BFGS で仕上げます. 収束が必須なのは最終段階だけです.
構造を変えずにエネルギーを求める場合は両方の段階指定を削除し,
``relax = false`` と ``perturb = 0.0`` を指定します. 原子の直交座標を固定する場合は
セルも固定してください. 座標に制約がある場合, サンプリング時に出力される
``structure_norel.*.seldyn.npy`` を VASP ファイルと一緒に保存してください.
このファイルは ``[mlref.solver]`` で MLIP を指定している場合にだけ出力されるため,
``abics_sampling`` を実行する前に設定してください.

参照計算が終わったら ``abics_train input.toml`` を実行し, 通常の MPI コマンドでサンプリングします.
``[al]`` を設定して ``abics_al input.toml`` でループ全体を実行することもできます.
参照計算が中断した場合は, 同じコマンドを再実行します.
重みファイルを移動した場合は, ``checkpoint`` のみを新しいパスに変更してください.
再開時には, ファイルの SHA-256 ハッシュ値と計算の入力を ``AL<n>/mlip.json`` の記録と照合します.
元のパスは記録用に残ります.
同じ参照計算の残りの構造を計算する前に, ソルバーのパッケージ, ASE, PyTorch の
バージョンを記録と照合します. 異なる場合は元の環境に戻して再開してください.
以前の形式のファイルでバージョンが記録されていない場合は, 警告を表示して計算を続けます.

各配置について変位を加える前の ``initial.vasp`` と実際の入力 ``baseinput0/input.json`` が保存されます.
未完了の計算は変位を再度加えずに保存した入力からやり直します.

TorchSim で複数の構造をまとめて計算する
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

デフォルトでは ASE で構造を 1 つずつ計算します. SevenNet, MACE, Orb では
TorchSim を使い, 1 台のデバイスで複数の構造をまとめて計算できます.
Python 3.12 の環境に使用するソルバーと CPU または GPU に合った PyTorch 2.8.0 を用意します.
インストール済みの PyTorch を維持するため, abICS リポジトリの最上位ディレクトリで
次のコマンドを実行し, 検証済みの版をまとめてインストールしてください.

.. code-block:: sh

   python -m pip install -r examples/active_learning_umlp/requirements-torchsim-base.txt

Orb では ``orb-models==0.7.0`` を使います.
``orb-models==0.5.5`` を使う場合は ``[mlref.batch]`` を省略し, ASE で計算してください.
バッチ計算を有効にするには, 上の入力例に次の表を追加します.

.. code-block:: toml

   [mlref.batch]
   backend = "torchsim"
   size = 8

検証済みの PyTorch と TorchSim の組み合わせでは, ``abics_mlref`` や ``abics_al`` を
実行するシェルまたはジョブスクリプトで TorchDynamo を無効にしてください.
無効にしないと, バッチ内の構造数が変わったときにコンパイルが失敗することがあります.

.. code-block:: sh

   export TORCHDYNAMO_DISABLE=1

``exec_mode = "integrated"`` のまま, 同じ ``abics_mlref`` または ``abics_al``
コマンドを実行します. モデル, デバイス, 緩和条件は引き続き ``[mlref.solver]``
で設定します. この例では全レプリカの 40 配置を 8 配置ずつ 5 組に分けて計算します.
サンプリングに使う MPI プロセス数は変わりません.

``size`` は一度に計算する構造数の上限で, 正の整数を指定します (デフォルトは 1).
大きくしても速くなるとは限らないため, GPU メモリが限られる場合は小さい値から試してください.
``AL<n>/batch.json`` には指定した上限, 実際に同時に計算した構造数の最大値
(``max_systems``), モデルの呼び出し回数, 分割回数, 再試行数を記録します.
計算中に例外が発生するとバッチを二分して原因となる構造を切り分けます.
``[mlref.integrated]`` の ``retries`` に従って再試行するのは失敗した構造だけです.
再開時に ``size`` を小さくしても, 計算済みの結果は再利用できます.
バックエンド, モデル, アクセラレータは変更しないでください.

静的計算のほか, FIRE, BFGS, LBFGS を使った緩和や多段階緩和が可能です.
収束は構造ごとに判定します. 計算が完了した構造では, 各段階のステップ数と最大力を
``baseinput0/stdout`` に記録します. 収束しなかった構造では, 同じ内容がエラーメッセージに
出力されます. セルを緩和する場合はセルに働く力も収束判定に含めます.
原子を固定する場合は ``relax_cell = false`` としてください.
一部の座標成分だけを固定する場合や CHGNet を使う場合は, ``[mlref.batch]``
を省略して ASE を使います. 数値精度や最適化の経路の違いにより, 緩和後のエネルギーが
ASE と異なることがあります.

SevenNet と MACE の GPU 高速化 (任意)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

上の MACE の例で cuEquivariance を使うには, ``cuequivariance-torch`` と, CUDA の
バージョンに合った ``cuequivariance-ops-torch`` (CUDA 12 では
``cuequivariance-ops-torch-cu12``) をインストールし,
``[mlref.solver]`` の ``device = "cuda"`` の直後に ``accelerator = "cueq"`` を追加します.
最初の緩和ステージより前に記述してください. ``[mlref.batch]`` の有無にかかわらず使えます.

SevenNet では ``"oeq"`` と ``"flash"`` も選択できます.
`SevenNet のインストール手順 <https://sevennet.readthedocs.io/en/stable/user_guide/accelerator.html>`_
と :doc:`parameter_solver` の ``accelerator`` を参照してください.
例えば SevenNet 0.13.0 と CUDA 12 版の PyTorch を使う場合は
``sevenn[cueq12]==0.13.0`` をインストールし, ``accelerator = "cueq"`` を指定します.
初回はコンパイルに数分かかる場合があります. 計算済みの参照データを再利用するには,
同じアクセラレータとバージョンを使ってください.
