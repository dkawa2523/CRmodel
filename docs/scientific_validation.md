# 計算の確認と科学的な適用範囲

OESCRの結果は、指定したEEDF族、粒子密度、線形定常CR、幾何、装置応答に依存します。
最適化の終了状態、測定の局所感度、独立データとの一致はそれぞれ別の判定です。
実測に対するTe・neの推定精度を評価するには、対応する波長別スペクトル、装置応答、
対象量の独立参照値と不確かさが必要です。現在の実測比較は下表の範囲を扱います。

| 確認 | 比較の範囲 | 再現手順と結果 |
|---|---|---|
| 解析解と保存則 | 線形CR、放射分岐、格子と検出器ビンの積分 | [CRの解析解](../tests/test_cr_analytic.py)、[発光と装置](../tests/test_spectral_sampling.py) |
| 二バンド生成例 | 線比、actinometry、絶対強度による一変数の回復 | [二バンド例](../examples/use_cases/two_band/README.md) |
| Ar/O₂、Ar/Cl₂の生成例 | 複数観測で共有するTe・neの回復と保留波長の予測 | [共通状態ベンチマーク](common_state_benchmark.md) |
| 六カーネルArの生成例 | 広帯域スペクトルでの共有Teの回復と別励起カーネルの保留評価 | [六カーネルAr](../examples/benchmarks/ar_six_kernel_candidate/README.md) |
| NF₃/Ar、Cl₂/Arの生成例 | 文献の運転条件と特徴を参考に生成した複数視線のスペクトル比較 | [生成ベンチマーク](../examples/benchmarks/README_benchmarks.md) |
| 公開SPOESとBOSCHの測定値 | 同じ装置ビンでの反復差と、線窓面積の比較 | [SPOES](../examples/validation/yuk_2026_spoes/README.md)、[BOSCH](../examples/validation/sayyed_2025_bosch_oes/README.md) |
| ALEXISのAr線比 | 独立プローブ値を固定した直接励起モデルの線比と同一上準位の分岐比 | [Ar線比](../examples/validation/williamson_2026_alexis/README.md) |
| Ar CCPの4p準位密度 | OES由来の準位密度と、直接励起モデルが取り得る応答範囲 | [Ar準位密度](../examples/validation/tsagkaridis_2025_ar_ccp/README.md) |

SPOESとBOSCHは測定値同士を比較します。ALEXISは一条件の相対線比を比較し、
直接励起の線比では電子密度が相殺されます。Ar CCPは複数条件の準位密度を比較します。

## 生成データの維持

固定の `measurements/` と `forward_truth/` は、真値ケースと乱数seedを持つ回帰入力です。
観測演算を変更したときは生成候補を別ディレクトリで比較し、採用する入力と
`fixture_hashes.yaml` のハッシュを合わせて確認します。

```bash
python scripts/build_benchmark_measurements.py
python scripts/build_benchmark_measurements.py --two-band
python scripts/run_common_state_benchmarks.py --generate-fixtures --out .local_outputs/common_state
python scripts/check_benchmark_fixtures.py
```

`check_benchmark_fixtures.py` は指定した固定測定・真値CSVのハッシュを照合します。
科学的な一致は各比較器が出力する指標と適用範囲で読みます。

## 保存済みfitの採点と再計算

標準の分析ツールは、最適化後の予測として `result.yaml` の保存スペクトルと目的値を読みます。
初期・真値ケースの予測は現行モデルで計算します。最適化済みケースを同じパラメータのまま
現行モデルで予測するには `--replay` を指定します。

比較する分析は、共通の波長ビン、測定値、測定誤差、品質マスク、fitと保留の選択を使います。
目的関数が異なる場合は、共通画素上のスペクトル誤差を比較します。出力は各予測の由来を示し、
保存採点ではスペクトルCSVのハッシュを確認し、再計算では最適化済みケースの推定値を標準結果と照合します。
背景支持が足りない線窓の面積とピークは欠測として扱います。
[分析コマンド](../examples/benchmarks/README_benchmarks.md)
