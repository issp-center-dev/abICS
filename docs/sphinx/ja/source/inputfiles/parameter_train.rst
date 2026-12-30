.. highlight:: none

[train] セクション
-------------------------------

訓練データから配置エネルギー予測モデルを学習する学習器の設定を行います。

予測モデルの作成・学習には外部のプログラムを利用します。
現在はaenet, NequIP, MLIP-3に対応しています。
ソフトウェア固有の注意事項（入力ファイル名など）は :ref:`trainer_specific_notes` を参照してください.

本セクションは以下のようなファイルフォーマットをしています.

.. code-block:: toml

    [train] # モデル学習器の設定
    type = 'aenet'
    base_input_dir = './aenet_train_input'
    ignore_species = ["O"]
    [train.exe_command]
    generate = '~/git/aenet/bin/generate.x-2.0.4-ifort_serial'
    train = 'srun ~/git/aenet/bin/train.x-2.0.4-ifort_intelmpi'

    
入力形式
^^^^^^^^^^^^
``keyword = value`` の形式でキーワードとその値を指定します.
また, #をつけることでコメントを入力することができます(それ以降の文字は無視されます).

キーワード
^^^^^^^^^^

 -  ``type``

    **形式 :** str型 
    
    **説明 :**
    訓練データから配置エネルギー予測モデルを学習する学習器の設定を行います.
    aenet, nequip, allegro, mlip_3, sevennet, mace, chgnetを利用できます.


 -  ``base_input_dir``

    **形式 :** str型 

    **説明 :**
    設定したディレクトリの中に、学習器の設定ファイルを設置します.


 -  ``exe_command``

    **形式 :** 辞書型
    
    **説明 :**
    学習器で使う実行コマンドを指定します.
    コマンドライン引数も指定できますが, それぞれの学習機の入力ファイル (``input.yaml`` など)は含めないようにしてください.
    
    - ``type = 'aenet'``

      - ``generate`` と ``train`` の2つのキーを持ちます.
      - ``generate``

         - aenetの ``generate.x`` へのパスを指定します.

      - ``train``

         - aenetの ``train.x`` へのパスを指定します.
         - MPI並列版が利用可能です. その場合、上の例で示すように、MPI実行するためのコマンド（ ``srun`` 、 ``mpirun`` など）を合わせて設定してください。
      
      - abICS 2.0 以前との互換性のために、配列形式もサポートしています.
        最初の要素が ``generate``, 2番目の要素が ``train`` です.

    - ``type = 'nequip'``

      - ``train`` 

         - ``nequip-train`` へのパスを指定します.

    - ``type = 'mlip_3'``

      - ``train``

         - ``mlp`` へのパスを指定します.

    - ``type = 'sevennet'``

      - ``train``

         - ``sevenn`` へのパスを指定します.

    - ``type = 'mace'``

      - ``train``

         - ``mace_run_train`` へのパスを指定します.

    - ``type = 'chgnet'``

      - 学習は abICS 内部で実行されるため, 値は使用されません (ただし ``exe_command`` 自体は省略できません).


 -  ``ignore_species``

    **形式 :** list型

    **説明 :**
    ``aenet`` などのニューラルネットワークモデルで「無視」する原子種を指定します. 常に占有率が1のものについては、ニューラルネットワークモデルの訓練および評価時に存在を無視した方が、計算効率が高くなります.

 -  ``energy_ref``

    **形式 :** float型 (デフォルトは 0.0)

    **説明 :**
    単位胞あたりの基準エネルギー. 訓練データの各エネルギーからこの値にスーパーセルの倍率
    (構造の体積 / ``[config]`` の単位胞の体積)を掛けた分を引いてから学習します.
    ホスト格子のエネルギーなど配置によらない大きな定数を取り除き, 配置依存の部分をモデルに学習させるために使います.
    ``abics_mlref`` が ``energy_corr.dat`` に書くモデルの予測エネルギーには同じ量が足し戻され, 参照エネルギーと比較できる値になります.

 -  ``previous_dirs``

    **形式 :** list型 (ディレクトリのリスト, デフォルトは空)

    **説明 :**
    能動学習の ``AL*`` 以外から追加する訓練データのディレクトリ. 各ディレクトリには, aenet の XSF 形式で
    1 行目にエネルギーを書いた ``structure.0.xsf``, ``structure.1.xsf``, ... だけを置きます
    (ディレクトリ内のファイル数から構造の数を数えます). これらは ``AL*`` のデータより先にデータセットに加えられ,
    ``ALloop.progress`` がない(まだ ``abics_mlref`` を実行していない)状態でも, このデータだけで ``abics_train`` を実行できます.

 -  ``prev_dirs_energy_ref``

    **形式 :** bool型 (デフォルトは false)

    **説明 :**
    ``previous_dirs`` のデータにも ``energy_ref`` を適用するかどうか. true のとき, 各構造の体積から倍率を求めて
    ``energy_ref`` を引きます(構造は ``[config]`` の単位胞のスーパーセルである必要があります).
    false のとき ``previous_dirs`` のエネルギーはそのまま使います.
