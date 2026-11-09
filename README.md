# OESCR

低圧プラズマの発光スペクトルを、明示した電子状態・粒子密度・線形定常CR・
視線幾何・装置応答から計算する研究用Pythonライブラリです。
外部で準備した観測スペクトルから、複数観測に共通する少数の状態量を
測定誤差を使って推定できます。
現在は研究用途のリリース候補版 `0.1.0rc1` です。

## 最初の実行

Python 3.10以上の仮想環境で、リポジトリのルートから実行します。

```bash
python -m pip install .
oescr validate examples/project_quickstart_ar_o2.yaml
oescr run examples/project_quickstart_ar_o2.yaml --out .local_outputs/quickstart
```

wheelからインストールした場合も同じ`oescr`コマンドを使えます。
`python -m oescr`も同じ入口です。例、データ整形ツール、ベンチマークはソース配布に含まれます。

この例は、同じ状態を観測した五つの生成狭帯域スペクトルから、共有する
Maxwellian有効電子温度と電子密度を回復する数値確認です。
[共通状態ベンチマーク](docs/common_state_benchmark.md)

結果の入口は出力先の`result.yaml`です。最適化済みcaseと観測ごとのCSVは、
同ファイルに記載された相対パスから開けます。前向き計算は`forward_result.yaml`に
チャネル・視線ごとの予測CSVへの相対パスを記録します。
`result.yaml`の`assessment.targets`で、推定対象ごとの測定感度と境界への到達を確認できます。
観測ごとのCSVには波長チャネルごとの測定・予測・残差と採用状態を出します。

```bash
oescr run project.yaml --task forward --out .local_outputs/forward
oescr run project.yaml --audit --out .local_outputs/audited_fit
```

inverseのないprojectは、`--task`を省略するとforwardを実行します。
`--audit`で準位収支と発光の内訳、感度方向、局所曲率、設定したプロファイルを確認できます。
[入出力仕様](docs/io_spec.md)

## 実測データとの境界

`project.yaml`は物理caseを参照し、`inverse.measurements`に観測CSVを指定します。
測定、装置校正、品質と誤差の評価を外部で行い、確定した波長ビン平均値を渡します。
OESCRは装置応答を予測スペクトルに適用し、観測と同じ波長チャネルと単位で比較します。

相対形状、明示した線比、校正済み絶対強度から用途に合う比較を選びます。スペクトルfitは
既定で有効な全波長を使います。波長範囲を絞る場合は`window_selection`に窓を設定します。
[設定ガイド](docs/configuration_guide.md)、[用途別の適用範囲](docs/capability_matrix.md)

装置の`wavelength_grid_file`に、波長チャネル全体の`wavelength_nm`列を持つCSVを指定できます。
少数の中心波長は`wavelength_grid_nm`でも設定できます。外部形式の列名や観測ID・来歴を揃える場合は、
ソース配布の[入力整形例](examples/model_ready_project/README.md)を利用できます。

## Python API

```python
from oescr.api import OESCRModel

model = OESCRModel.from_yaml("case.yaml")
spectra = model.predict_spectra()
```

## 確認と拡張

計算の責務、物理データや手法の追加、テストと配布の手順は[文書索引](docs/README.md)にまとめています。
実測との比較が確認している範囲は[検証状況](docs/scientific_validation.md)を参照してください。
本体のライセンスは未指定です。公開配布には所有者による決定が必要です。
