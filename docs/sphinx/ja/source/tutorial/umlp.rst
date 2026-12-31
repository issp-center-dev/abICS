汎用機械学習ポテンシャルを使う
=================================

``examples/active_learning_umlp/`` では、学習済みのSevenNet-Omniで計算した参照エネルギーから、
MgAl2O4スピネルの緩和後のエネルギーを予測するon-latticeモデルを訓練します。
``abics_al`` を1回実行すると、参照計算、ænetによる訓練、8温度でのサンプリングを
2サイクル行います。ASEを使ってGPU 1枚で1構造ずつ緩和します。
TorchSimで複数の構造をまとめて計算する方法やCPUで実行する方法も紹介します。

インストール、入力の準備、2回のactive learningサイクル、反転度の読み方は
`exampleの入門ガイド
<https://github.com/issp-center-dev/abICS/blob/develop/examples/active_learning_umlp/README.ja.md>`_
に沿って進めてください。GPU用の追加パッケージはabICSと別にインストールし、
Python 3.12を使います。
