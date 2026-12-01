# OESCR

OESCRは、低圧プラズマの準位密度、発光および観測スペクトルを計算する研究用Pythonライブラリです。電子状態、粒子密度、反応・放射データから線形定常衝突放射モデルを解き、視線と装置応答を通して検出器の波長ビン上に予測を作ります。逆解析では同じ順計算を繰り返し、整形済みの観測が指定した状態量や物理係数をどこまで拘束するかを調べます。

## 最初の実行

Python 3.10以上の仮想環境を用意し、リポジトリのルートで実行します。インストール後は `oescr` または `python -m oescr` が同じ入口になります。

```bash
python -m pip install .
oescr validate examples/project_quickstart_ar_o2.yaml
oescr run examples/project_quickstart_ar_o2.yaml --out .local_outputs/quickstart
```

この例は、同じプラズマ状態から生成した五つの狭帯域スペクトルの全有効ビンを使い、共有するMaxwellianの電子温度と電子密度を推定します。実行結果の `result.yaml` から最適化済みケースと観測ごとの波長・測定・予測・残差のCSVを開けます。`success` と `measurement_defined` で最適化と比較の成立を確認し、`assessment.targets` で測定が各対象を局所的に拘束するかを読みます。同じ生成データを使う[共通状態ベンチマーク](docs/common_state_benchmark.md)には、fit用と保留用の波長を分けた回復試験があります。

同じプロジェクトの設定状態を順計算する場合は `--task forward` を指定します。詳細を調べる逆解析では `--audit` を追加します。

```bash
oescr run examples/project_quickstart_ar_o2.yaml --task forward --out .local_outputs/quickstart_forward
oescr run examples/project_quickstart_ar_o2.yaml --audit --out .local_outputs/quickstart_audit
```

順計算の入口は `forward_result.yaml` です。監査は同じ計算の準位収支や発光の内訳を保存し、逆解析では感度や、設定に応じたプロファイルも追加します。各ファイルの読み方は[入出力仕様](docs/io_spec.md)を参照してください。

## 自分の観測を使う

装置での取得、波長・強度校正、品質判定、誤差評価は外部で行います。OESCRへは処理済みの波長ビン平均値、対応する装置応答、採用した物理ケースを渡します。プロジェクトの `inverse.measurements` で観測と装置・視線の予測を一件ずつ結び、観測と同じ軸・単位で比較します。相対形状、明示した線比、校正済み絶対強度の選び方と設定手順は[設定ガイド](docs/configuration_guide.md)を参照してください。

既存の観測ファイルを標準CSVや設定へ整形する補助ツールはソース配布に含まれます。[入力整形例](examples/model_ready_project/README.md)

## Pythonから順計算する

```python
from oescr.api import OESCRModel

model = OESCRModel.from_yaml("examples/benchmarks/common_state_ar_o2/case_init.yaml")
spectra = model.predict_spectra()
prediction = model.predict_state(audit=True)
# prediction.zones は計算した領域別状態、prediction.forward_result は詳細監査。
```

現在は研究用リリース候補版 `0.1.0rc1` です。設定、API、保存結果は現行形式を使用します。以前の実行と比較する場合は、旧結果の根拠を保持し、現在の形式に揃えた入力で再実行します。

[文書索引](docs/README.md)に、設定・計算・開発・検証の読み順を掲載しています。実測と比較した量と条件は[検証状況](docs/scientific_validation.md)で確認できます。本体のライセンスは未指定です。
