# 生成ベンチマークの実行

解析値との一致、生成時の真値の回復、標準の利用経路を確認する例を集めています。
どの結果を実測への根拠として使えるかは[科学的な適用範囲](../../docs/scientific_validation.md)を参照してください。

| 例 | 確認する内容 |
|---|---|
| [物理帯と原子線](physical_band_analytic/combined_benchmark.yaml) | 光量の解析値と順計算結果の比較 |
| [Ar/O₂とAr/Cl₂](../../docs/common_state_benchmark.md) | 狭帯域の複数観測から共有温度と電子密度を回復し、保留した発光を予測する条件 |
| [六カーネルAr](ar_six_kernel_candidate/README.md) | 二広帯域での共有温度の回復と保留カーネルの予測 |
| [二帯域](../use_cases/two_band/README.md) | 線比、actinometry、絶対強度の目的関数と真値の回復 |
| [CF₄/O₂/Ar](../project_cf4_o2_ar.yaml) | 種パックを組み合わせた原子線と光子帯を、三殻五視線の標準CLIで計算・比較 |

リポジトリのルートから実行します。解析例は順計算結果と監査を保存します。
混合ガスの順計算にはprojectが参照する初期ケースを使い、逆解析では同じケースから開始します。

```bash
oescr forward examples/benchmarks/physical_band_analytic/combined_case.yaml --audit --out .local_outputs/analytic
oescr validate examples/project_cf4_o2_ar.yaml
oescr run examples/project_cf4_o2_ar.yaml --task forward --audit --out .local_outputs/multigas_forward
oescr run examples/project_cf4_o2_ar.yaml --audit --out .local_outputs/multigas_inverse
```

混合ガス例ではCF/CF₂の例示断面積を使い、光子収率と分岐を各1と仮定します。
五視線分の出力は、順計算の `forward_result.yaml` または逆解析の `result.yaml` を起点に開けます。
この入力の相対形状fitは収束し、`assessment.targets` では三領域すべての電子密度が
`unresolved` です。密度の絶対尺度を評価するには、測定が支持する方向と境界への到達を確認します。

## 固定入力と生成候補

共通状態の `measurements/` は、真値ケースと固定乱数シードで生成した回帰入力です。
ハッシュ検査は採用済みの入力ファイルの同一性を確認します。
生成処理を見直すときは、比較候補をローカル出力へ作ります。

```bash
python scripts/check_benchmark_fixtures.py
python scripts/build_benchmark_measurements.py --out .local_outputs/fixture_candidates
python scripts/run_common_state_benchmarks.py --generate-fixtures --out .local_outputs/common_state_candidates
```

共通状態の候補は、指定先の `fixture_candidates/` に保存されます。
固定入力を更新するときは、生成仮定と差を確認してから、対象データとハッシュを一緒に更新します。

## 逆解析結果の比較

[共通状態の実行手順](../../docs/common_state_benchmark.md)で得た `result.yaml` のディレクトリを渡します。
比較器は保存されたfitスペクトルと、現行モデルによる初期・真値ケースの予測を読み合わせます。
出力先はfitの出力先内の `analysis/` です。最適化済みケースの予測も現行モデルで再計算する場合は
`--replay` を使います。

```bash
python scripts/analyze_benchmark_results.py common_state_ar_o2 --result-dir .local_outputs/common_state/ar_o2
```
