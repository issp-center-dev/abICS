.. highlight:: none

[sampling.solver], [mlref.solver] セクション
----------------------------------------------------

配位 (原子配置など) からエネルギーを計算するソルバーの設定を行います.
``sampling.solver`` はモンテカルロサンプリング中のエネルギー計算に,
``mlref.solver`` は機械学習モデルの訓練データ作成に使われます.

- 機械学習ポテンシャル

   - SevenNet, MACE, CHGNet, Orb で直接参照エネルギーを計算できます.
     ``[mlref] exec_mode = "integrated"`` とし, ``path`` と ``base_input_dir`` は省略します.
     サンプリングと参照計算には別々のモデルを指定できます.

- 第一原理ソルバー

   - 原子配置から DFT エネルギーを計算するソルバーです.

   - 実際には VASP など, 外部の第一原理計算ソフトウェアを利用します.

      - 収束条件など, ソフトウェア固有のパラメータなどはそれぞれの入力ファイルから読み取ります.

      - それぞれのソフトウェア固有の注意事項（入力ファイル名など）は :ref:`solver_specific_notes` を参照してください.

   - 原子の存在する座標や原子種などは ``[config]`` セクションで指定します.

- Potts 模型ソルバー

   - 超立方格子上のスピン配位 (:math:`\{\sigma_i\}`, :math:`\sigma_i = 0, 1, \dots, Q-1`) のエネルギー :math:`E = -\sum_{ij} \delta_{\sigma_i, \sigma_j} \quad (\sigma_i = 0, 1, \dots, Q-1)` を計算するソルバーです.

   - 超立方格子の次元および格子点の数, スピンの取りうる値 :math:`Q` は ``[config]`` セクションで指定します.

   - アルゴリズムのテストおよびチュートリアルを目的としたソルバーです.


ソルバーの種類 (VASP, QE, ...)、ソルバーへのパス、不変な入力ファイルのあるディレクトリなど（第一原理計算）ソルバーのパラメータを指定します.
以下のようなファイルフォーマットをしています.

  :: 
  
    [sampling.solver]
    type = 'vasp'
    path = './vasp'
    base_input_dir = './baseinput'
    perturb = 0.1
    run_scheme = 'mpi_spawn_ready'

入力形式
^^^^^^^^^^^^
``keyword = value`` の形式でキーワードとその値を指定します.
また, #をつけることでコメントを入力することができます(それ以降の文字は無視されます).

キーワード
^^^^^^^^^^

-  ``type``

   **形式 :** str型

   **説明 :**
   ソルバーの種類を指定します. 大文字小文字の区別はありません.

   -  ``OpenMX``

      - OpenMXを利用します.

   -  ``QE``

      - Quantum Espressoを利用します.

   -  ``VASP``

      - VASPを利用します.

   -  ``aenet``

      - aenetを利用します.

   -  ``aenetPyLammps``

      - LAMMPS を経由してaenetを利用します.

   -  ``nequip``

      - NequIPを利用します.

   -  ``allegro``

      - Allegroを利用します.

   -  ``mlip_3``

      - MLIP-3を利用します.

   -  ``sevennet``

      - SevenNetを利用します.

   -  ``mace``

      - MACEを利用します.

   -  ``chgnet``

      - CHGNetを利用します.

   -  ``orb``

      - Orbを利用します.

   -  ``user``
   
      - ユーザー定義のソルバーを利用します.

   -  ``potts``

      - Potts 模型ソルバーを利用します.
      - 主にアルゴリズムのテストおよびチュートリアルを目的としたソルバーです.

   ``type = "potts"`` の場合には以下のパラメータは利用しません.

-  ``path``

   **形式 :** str型

   **説明 :**
   ソルバーへのパスを指定します.

-  ``base_input_dir``

   **形式 :** str型 or str型のリスト

   **説明 :** 
   ベースとなる入力ファイルへのパスを指定します.
   リスト形式で複数設定した場合は、各々の入力を使った計算が順番に実行されます. 2番目以降の計算では、前の計算の最終ステップでの構造が初期座標として用いられ, 最後の計算のエネルギーが使用されます. 例えば、1つ目の入力ファイルで精度を犠牲にして高速な構造最適化を行い、2番目以降の入力ファイルで高精度な設定で構造最適化を行うといったことが可能にります. あるいは、格子ベクトルの緩和を行う場合に、設定した平面波カットオフに基づいて計算メッシュをリセットするために同じ入力の計算を複数回実行するといったことも可能です.

-  ``perturb``

   **形式 :** float型または ``false``

   **説明 :**
   ソルバーを呼び出す前に、abICS は移動可能な各原子をランダムな方向に
   指定した距離だけ変位させます。単位は Å、デフォルトは ``0.1`` です。
   固定された座標成分は変化しません。
   この変位により、対称性の高い構造で最適化が鞍点にとどまるのを防げる場合があります。
   変位を加えない場合は ``perturb = 0.0`` または ``perturb = false`` を指定します。

   SevenNet、MACE、CHGNet、Orb で ``relax = false`` として構造最適化を省いても、
   デフォルトでは初期変位が加わります。そのため、同じ原子配置を繰り返し評価しても
   エネルギーが異なる場合があります。

-  ``ignore_species``

   **形式 :** list型

   **説明 :**
   ``aenet`` などのニューラルネットワークモデルで「無視」する原子種を指定します. 常に占有率が1のものについては、ニューラルネットワークモデルの訓練および評価時に存在を無視した方が、計算効率が高くなります.

-  ``use_pretrained`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** bool型

   **説明 :**
   デフォルト (``true``) では, モデル名を指定して学習済みモデルを利用します.
   手元のモデルを ``checkpoint`` または ``base_input_dir`` から読み込む場合は ``false`` を指定します.

-  ``pretrained`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** str型

   **説明 :**
   ``use_pretrained = true`` の場合に利用する学習済みモデル名を指定します.
   選択できるモデルはインストールしたパッケージのバージョンによって異なります.

   ジョブの投入前に ``abics_download_model input.toml`` を一度実行してください.
   サンプリング, 後処理, 参照計算では, パッケージ内またはキャッシュ内のファイルを各ノードで読み込みます.
   モデルが見つからない場合はダウンロードせずに停止します.

   - SevenNet のデフォルトは ``"7net-0"`` です. 複数の計算条件で学習したモデルでは ``modal`` も指定します.
   - MACE のデフォルトはバージョンによって異なります. 0.3.17 では ``"medium-mpa-0"`` です. サイズを選ぶ場合は, 例えば ``pretrained = "small"`` と指定します.
   - CHGNet では ``CHGNet.load()`` のデフォルトモデルを使います. ``"0.3.0"`` や ``"r2scan"`` などを指定できます.
   - Orb のデフォルトは ``"orb-v3-conservative-20-omat"`` です。ローカルの重みにはこの構成を使ってください。

-  ``modal`` (``type = "sevennet"`` のみ)

   **形式 :** str型

   **説明 :**
   複数の計算条件で学習した SevenNet モデル (multi-fidelity モデル) で, どの条件に対応する予測を使うかを指定します.
   例えば ``"7net-mf-0"`` では ``"PBE"`` または ``"R2SCAN"`` を指定します.
   手元のモデルでも使用できます. 大文字と小文字はモデル内の表記に合わせてください.
   単一の計算条件で学習したモデルでは省略します.

-  ``checkpoint`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** str型

   **説明 :**
   選択したソルバーで読み込めるモデルファイルのパスを指定します.
   ``use_pretrained = false`` とし, ``pretrained`` は省略してください.
   相対パスの基準は abICS を起動したディレクトリです.

   .. code-block:: toml

      [sampling.solver]
      type = "mace"
      use_pretrained = false
      checkpoint = "./models/my_model.model"

   ``[mlref.solver]`` で ``use_pretrained = false`` とする場合は ``checkpoint`` が必須です.
   ``[sampling.solver]`` で ``abics_train`` が更新したモデルを使う場合や,
   複数の入力ディレクトリを使用する場合は ``checkpoint`` を省略してください.
   各 ``base_input_dir`` から ``deployed.pth`` (SevenNet), ``deployed.model`` (MACE),
   ``deployed.pth.tar`` (CHGNet), ``deployed.ckpt`` (Orb) を読み込みます.

-  ``relax`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** bool型

   **説明 :**
   デフォルト (``true``) では, 原子位置を最適化してからエネルギーを評価します.
   ``config.base_structure`` および ``config.defect_structure.groups`` の ``relaxation`` で,
   各原子が移動できる方向を直交座標系で指定します. 例えば, セルを固定した状態で
   ``[true, false, true]`` を指定すると, y 座標を固定し, x 方向と z 方向のみ移動を許します.
   ``relax = false`` を指定すると, 原子位置とセルのどちらも最適化しません.
   入力座標のままエネルギーを評価するには、併せて ``perturb = 0.0`` を指定してください。

-  ``relax_cell`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** bool型

   **説明 :**
   デフォルト (``false``) ではセルを固定します. ``relax_cell = true`` を指定すると,
   原子位置とともにセルの形状と体積を最適化します. この場合, 応力を計算できるモデルが必要です.
   ``relax = false`` の場合はこの設定を無視します.

   固定した座標成分が一つでもある場合, abICS は警告を出してセルの最適化を続けます.
   全方向に固定した原子の分率座標は保たれますが, セルの変形に伴って直交座標は変わることがあります.
   一部の方向のみ固定した場合も, 固定した座標成分が変わることがあります.
   固定した直交座標を保つには ``relax_cell = false`` を指定してください.

-  ``fmax`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** float型

   **説明 :**
   力の最大値がこのしきい値を下回ると収束と判定します (デフォルトは 0.02 eV/Å).
   ``relax_cell = true`` の場合, 応力から求めたセルに対する力にもこのしきい値を適用します.
   ``relax = true`` の場合のみ使用されます.

-  ``max_steps`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** 正の整数

   **説明 :**
   各段階の最適化におけるステップ数の上限です (デフォルトは 500).
   最終段階で上限までに収束しなかった場合, サンプリング時は計算を停止し,
   参照計算時はその配置の計算を失敗として扱います. 未収束のエネルギーは使用しません.
   モンテカルロ法のステップ数とは独立に設定できます.

-  ``optimizer`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** str型

   **説明 :**
   構造最適化に用いる ASE のアルゴリズムを
   ``"BFGS"`` (デフォルト), ``"LBFGS"``, ``"FIRE"`` から選びます.

-  ``optimizer_options`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** TOML テーブル

   **説明 :**
   選択したアルゴリズムのパラメータを指定します. 省略した項目には ASE のデフォルト値を使います.
   各パラメータには正の値を指定してください. ``relax = false`` の場合,
   アルゴリズムに関する設定と ``max_steps`` は無視されます.

   - ``BFGS`` では ``maxstep`` と ``alpha`` を指定できます.
   - ``LBFGS`` では上記に加えて ``memory`` (整数) と ``damping`` を指定できます.
   - ``FIRE`` では ``maxstep``, ``dt`` (初期時間刻み), ``dtmax`` (最大時間刻み) を指定できます.

   以下の例では, 各構造を FIRE 法で最大 500 ステップまで最適化します.
   ``maxstep`` は 1 ステップの移動量の上限 (Å), ``max_steps`` はステップ数の上限です.

   .. code-block:: toml

      [sampling.solver]
      type = "sevennet"
      relax = true
      fmax = 0.02
      max_steps = 500
      optimizer = "FIRE"
      optimizer_options = { maxstep = 0.1, dt = 0.05 }

-  ``relaxation_stages`` (SevenNet, MACE, CHGNet, Orb のみ)

   **形式 :** 1 個以上の TOML テーブルの配列

   **説明 :**
   各配置の構造最適化を複数の段階に分けるには, 実行する順に
   ``[[sampling.solver.relaxation_stages]]`` を 1 段階につき一つ記述します.
   参照計算では ``[[mlref.solver.relaxation_stages]]`` を使います.
   次の例では, まず FIRE 法で初期構造に働く大きな力を小さくし, 続いて BFGS 法で
   より厳しい収束条件まで最適化します. どちらの段階でも原子位置とセルを最適化します.

   .. code-block:: toml

      [sampling.solver]
      type = "sevennet"
      relax = true
      relax_cell = true

      [[sampling.solver.relaxation_stages]]
      optimizer = "FIRE"
      fmax = 0.2
      max_steps = 200

      [[sampling.solver.relaxation_stages]]
      optimizer = "BFGS"
      fmax = 0.04
      max_steps = 1000

   FIRE 法で 200 ステップ以内に収束しなくても, その時点の原子位置とセルを引き継いで
   BFGS 法を開始します. 最適化アルゴリズムは段階ごとに初期化し, モデル, 原子の移動制限,
   ``relax_cell`` の設定は全段階で共通です. 収束が必須なのは最終段階だけです.
   エネルギーや力の計算でエラーが発生した場合は, どの段階でも計算を停止します.

   共通の設定は最初の段階より前に記述してください. 段階を指定する場合,
   ``optimizer``, ``fmax``, ``max_steps``, ``optimizer_options`` は各段階のテーブルにのみ記述します.
   各段階で省略した項目には 1 段階の場合と同じデフォルト値を使います.
   例えば, FIRE 法の初期時間刻みを変更するには, 最初の段階のテーブルに
   ``optimizer_options = { dt = 0.05 }`` を追加します.

   段階の指定を省略すると, 該当するソルバーの設定で 1 段階の最適化を行います.
   ``relax = false`` の場合はすべての段階を省略します.

-  ``device`` (``type = "sevennet"``, ``"mace"``, ``"chgnet"``, ``"orb"`` のみ)

   **形式 :** str型

   **説明 :**
   モデルの評価に用いるデバイスを指定します (例: ``"cpu"``, ``"cuda"``). デフォルト値 = "cpu".

-  ``accelerator`` (``type = "sevennet"``, ``"mace"`` のみ)

   **形式 :** str型 (デフォルトは ``"none"``)

   **説明 :**
   ``[sampling.solver]``, 各 ``[[observer.solver]]``, ``[mlref.solver]`` で
   GPU の計算カーネルを個別に選択できます. ASE と TorchSim のバッチ参照計算で
   共通の設定です.

   - ``"none"`` は標準のカーネルを使います.
   - ``"cueq"`` は SevenNet または MACE で cuEquivariance を使います.
   - ``"oeq"`` (OpenEquivariance) と ``"flash"`` (FlashTP) は SevenNet 専用です.

   高速化するには, 対応するパッケージをインストールし, 同じソルバーのセクションに
   ``device = "cuda"`` を指定します. 例えば, サンプリングで SevenNet と FlashTP を
   使う場合は次のように設定します.

   .. code-block:: toml

      [sampling.solver]
      type = "sevennet"
      device = "cuda"
      accelerator = "flash"
      relax = false
      perturb = 0.0

   ``accelerator`` を省略すると標準のカーネルを使います. ただし, SevenNet では
   ``SEVENNET_ENABLE_CUEQ=1``, ``SEVENNET_ENABLE_OEQ=1``, ``SEVENNET_ENABLE_FLASH=1``
   のいずれかが設定されていれば, その設定を使います. これらの環境変数は同じプロセス内の
   すべての SevenNet ソルバーに適用されます. ソルバーごとに異なる設定を使う場合は
   環境変数を解除してください. 設定が矛盾する場合や指定したアクセラレータが使えない場合は
   エラーで停止します.

-  ``run_scheme``

   **形式 :** str型

   **説明 :**
   ソルバーを起動する方法を指定します.
   詳細は :ref:`solver_specific_notes` を参照してください。       

-  ``parallel_level`` (``type = "QE"`` のみ)

   **形式 :** 辞書型

   **説明 :** 
   `Parallelization levels <https://www.quantum-espresso.org/Doc/user_guide/node18.html>`_ について、各level の並列数を指定します。
   長い形式のコマンドラインオプションから ``-`` を抜いたもの、すなわち、
   ``nimage``, ``npools``, ``nband``, ``ntg``, ``ndiag`` をキーとして、各level の分割数を値とする辞書として指定します。
   指定した要素のみ、実際のコマンドラインオプションとして ``pw.x`` に渡されます。

-  ``function`` (``type = "user"`` のみ)

   **形式 :** str型

   **説明 :** 
   ユーザー定義のソルバー関数を指定します.

   - ソルバー関数は ``pymatgen.core.Structure`` を受け取って ``float`` を返す関数である必要があります.

   - ``.`` で区切られたパッケージ名を含む場合は、パッケージは自動でインポートされます.

      - 例えば ``function = "mypackage.mymodule.myfunction"`` と指定した場合、 ``mypackage.mymodule`` がインポートされ、 ``myfunction`` が呼び出されます.
      - インポートされるパッケージはカレントディレクトリからも探索されます.
