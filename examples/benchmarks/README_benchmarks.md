# 生成ベンチマーク

これらは数値計算と利用経路を確認する生成データです。文献を運転条件や線の
位置の参考にしていても、独立した実験精度の証拠ではありません。

| 例 | 確認する内容 |
|---|---|
| physical_band_analytic | 解析的な放射量・CRの保存則 |
| common_state_ar_o2、common_state_ar_cl2 | 狭帯域の複数観測に共通するTe/ne |
| ar_six_kernel_candidate | 二広帯域channel、六kernel、共有Te、packageから標準結果まで |
| nf3_ar_ccp_clean_2023、cl2_ar_icp_fuller2001 | 五視線と既存のrelative-shape workflow |

```bash
python scripts/run_common_state_benchmarks.py --out .local_outputs/common_state
python scripts/run_argon_six_kernel_candidate.py --out .local_outputs/ar_candidate
oescr run examples/benchmarks/nf3_ar_ccp_clean_2023/project.yaml --out .local_outputs/nf3
python scripts/analyze_benchmark_results.py nf3_ar_ccp_clean_2023 --result-dir-name "$(pwd)/.local_outputs/nf3"
```

`measurements/` と `forward_truth/` は固定fixtureです。保守用の
`build_benchmark_measurements.py` とcommon-state runnerの `--generate-fixtures` は、
別ディレクトリに比較用の候補を出力します。固定fixtureを更新するときはデータと
`fixture_hashes.yaml` のハッシュを一緒にレビューします。
結果は `result.yaml` にまとめます。最適化済みcaseと観測CSVは、同ファイルの相対パスで参照できます。

NF3/Ar・Cl2/Arの追加レポートを作るときは、直前のfitの出力先をanalyzerに渡します。
analyzerはスペクトル、窓面積・ピーク、明示した線比の数値比較をCSV・YAMLと短いMarkdownに出力します。
分析結果は、同じ入力・指標で生成した要約同士を比較します。
現行の評価形式と保存済みfitの扱いは[科学的検証](../../docs/scientific_validation.md#保存済みfitの採点と再計算)を参照してください。
