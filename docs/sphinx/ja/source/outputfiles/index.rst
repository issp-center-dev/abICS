.. highlight:: none

***************************
出力ファイルフォーマット
***************************

``RANK`` はプロセス番号＝レプリカ番号を表します。


``RANK/structure_norel.XXX.vasp`` と ``RANK/structure.XXX.vasp``
========================================================================
サンプルを出力するたびに、2つの構造を VASP の POSCAR 形式で保存します。
``XXX`` は保存した順に 0 から付ける通し番号です。

* ``structure_norel.XXX.vasp`` は、サンプリング中の物理量の計算に使った緩和前の構造です。
  ``abics_postproc`` もこのファイルを読み込みます。
* ``structure.XXX.vasp`` は、サンプリング用のソルバーが返した構造です。
  原子座標が変わったり、ソルバーが無視した元素が含まれていなかったりする場合があります。

例::

 Mg8 Al16 O32
 1.0
 8.113600 0.000000 0.000000
 0.000000 8.113600 0.000000
 0.000000 0.000000 8.113600
 Al Mg O
 16 8 32
 direct
 0.011208 0.995214 0.998158 Al
 0.758187 0.240787 0.499981 Al
 ... skipped ...
 0.746308 0.744706 0.233021 O
 0.257199 0.255424 0.771040 O

``RANK/minE.vasp``
==========================
最低エネルギーを与えた原子位置が VASP の POSCAR ファイル形式で出力されます。

``RANK/obs.dat``
=========================
各ステップごとの温度とエネルギーが電子ボルト単位で出力されます。

例::

 0	0.1034076	-41690.28269769395
 1	0.1034076	-41692.06763035158
 2	0.1034076	-41692.06763035158
 3	0.1034076	-41691.98205990787
 4	0.1034076	-41692.74143710456

``RANK/obs_save.npy``
==========================
各ステップごとのエネルギーが電子ボルト単位で出力されます。
``numpy.load('obs_save.npy')`` で、 ``darray`` として読み取ることができます。

例::

 $ python -c "import numpy; print(numpy.load('obs_save.npy'))"
 [[-41690.28269769]
  [-41692.06763035]
  [-41692.06763035]
  [-41691.98205991]
  [-41692.7414371 ]]

``RANK/kT_hist.npy``
========================
各ステップごとの温度（電子ボルト単位）が Numpy バイナリ形式で出力されます。
``numpy.load('kT_hist.npy')`` で、 ``darray`` として読み取ることができます。

例::

 $ python -c "import numpy; print(numpy.load('kT_hist.npy'))"
 [0.1034076 0.1034076 0.1034076 0.1034076 0.1034076]


``RANK/Trank_hist.npy``
===========================
（RXMC のみ）
各ステップごとの温度インデックスが Numpy バイナリ形式で出力されます。
``numpy.load('Trank_hist.npy')`` で、 ``darray`` として読み取ることができます。

例::

 $ python -c "import numpy; print(numpy.load('Trank_hist.npy'))"
 [1 1 1 1 1]


``RANK/logweight_hist.npy``
=============================
(PAMC のみ)
各ステップにおけるNeal-Jarzynski 重みの対数が Numpy バイナリ形式で出力されます。

Example::

 $ python -c "import numpy; print(numpy.load('logweight_hist.npy'))"
 [0 0 0 0 0]


``RANK/acceptance_ratio.dat``
================================
各温度におけるモンテカルロ更新の採択率と試行回数。

- 1列目は温度
- 2列目は採択率（採択回数/試行回数）
- 3列目は試行回数 ``ntrials``
- 4列目は採択回数 ``naccepted``
- 5列目は提案を生成できなかった試行の回数 ``nfail``

``nfail`` は、たとえばグランドカノニカル更新で存在しない原子種の削除を提案した場合など、
配置の更新を提案できなかった試行の数です。
これらは試行回数に含まれ、採択されることはありません。


``logZ.dat``
==============
分配関数の対数 :math:`\log Z_i/Z_0` (:math:`i` は温度点の番号)。

- 1列目は温度 :math:`T_i`
- 2列目、3列目は分配関数 :math:`\log Z_i/Z_0` とその誤差
- 4列目、5列目は直前の温度との比 :math:`\log Z_i/Z_{i-1}` とその誤差

``<name>.dat``
=================
温度ごとの物理量 :math:`O` のカノニカル平均 :math:`\langle O \rangle` とその統計誤差 :math:`\sigma[O]` 。
``name`` は ``[[observer.solver]]`` の ``name`` キーワードで指定した名前です。

- 1列目 は温度 :math:`T_i`
- 2列目、3列目は期待値 :math:`\langle O \rangle` と統計誤差
- 4列目、5列目は2乗の期待値 :math:`\langle O^2 \rangle` と統計誤差
- 6列目、7列目はゆらぎ :math:`\langle O^2 \rangle - \langle O \rangle^2` と統計誤差

- 物理量が長さ :math:`N` の配列(ユーザー関数の返り値)の場合, 1列目の温度に続いて, 要素ごとに上記の6列がこの順で :math:`N` ブロック出力されます. 要素は ``obs.dat`` およびファイルのヘッダーでは ``<name>[0]``, ``<name>[1]``, ... と表記されます.

   - 例えばエネルギーのゆらぎは熱容量 :math:`C` と次のようにして結びついています: :math:`k_B T^2 C = \left[ \langle E^2 \rangle - \langle E \rangle^2 \right]`

``<name>.npz``
=================
``<name>.dat`` と同じ内容を NumPy 配列として保存したファイルです. ``numpy.load`` で読み込めます.
以下の配列が含まれます.

- ``temperature``: 温度 :math:`T_i` , 形状は ``(nT,)``
- ``mean``, ``mean_err``: 期待値 :math:`\langle O \rangle` と統計誤差
- ``second_moment``, ``second_moment_err``: 2乗の期待値 :math:`\langle O^2 \rangle` と統計誤差
- ``fluctuation``, ``fluctuation_err``: ゆらぎ :math:`\langle O^2 \rangle - \langle O \rangle^2` と統計誤差

``temperature`` 以外の配列の形状は, スカラー量では ``(nT,)`` , 長さ :math:`N` の配列量では ``(nT, N)`` です.
