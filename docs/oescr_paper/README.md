# OESCRの理論・実装と数値検証

2026年11月10日改訂。低圧プラズマの定常衝突放射モデル、波長ビンまでの順解析、観測からの推定を、現行の研究用リリース候補版とその再計算結果に沿って説明します。

[閲覧用PDF](../../output/pdf/oescr_theory_and_validation_ja.pdf) · [原稿・図表・再計算用ソースの一式](../../output/oescr_paper_bundle.zip)

## 読む順序

1. [主原稿](manuscript/main.tex)の第1〜5節では、EEDF、速度係数、準位収支、視線と装置応答、逆解析の式を扱います。
2. 第6節では、入力の準備と繰り返し計算、感度評価の責務を[計算フロー図](figures/computation_flow.pdf)で示します。
3. 第7節では、解析解、二帯域、共通状態、六カーネルAr、多視線の計算結果を比較します。Ar/Cl₂の回復未達も掲載しています。
4. 第8節では、公開実測に対する四つの比較と、電子温度・電子密度の定量推定を評価するために必要な参照を整理します。
5. [第9章のMarkdown版](chapter9.md)では、OESと補助観測を組み合わせる設計案を、全体フロー、コード構成、入力と結果、物理式、検証の順に説明します。外部swarm結果からEEDFや反応速度係数を渡す手順と、準位別反応、放射、壁輸送、観測予測の変更条件をまとめています。[組版用原稿](manuscript/design.tex)

## 現行版の再計算

リポジトリまたは配布ZIPのルートから、Python 3.10以上の環境で実行します。ZIPには図表の生成に使ったコードと入力を収録しています。

```bash
python -m pip install -e ".[dev]"
python docs/oescr_paper/reproduce/run_benchmarks.py
python docs/oescr_paper/reproduce/make_benchmark_figures.py
```

数値実験の標準出力は `.local_outputs/paper_benchmarks_current/` に生成します。この出力先が既にある場合は、両方のコマンドに同じ新しい `--out` を指定します。共通状態ランナーはAr/Cl₂が既存の回復基準を満たさないため終了値1を返します。レポート用ランナーはこの結果を記録し、他のケースを続けます。`data/benchmark_metrics.json` に本文の集計、`data/run_manifest.json` に実行と入力の情報、`data/` のCSV・YAMLに図表の根拠を収録しています。

公開実測の比較は [SPOES](../../examples/validation/yuk_2026_spoes/README.md)、[BOSCH](../../examples/validation/sayyed_2025_bosch_oes/README.md)、[ALEXIS](../../examples/validation/williamson_2026_alexis/README.md)、[Ar CCP](../../examples/validation/tsagkaridis_2025_ar_ccp/README.md) の手順で実行できます。実行コマンドと比較出力は `data/external_comparisons.json` にまとめています。

## 再組版

Tectonicで閲覧用PDFを再生成します。日本語と欧文の指定フォントはYu Mincho、Yu Gothic、Times New Roman、Arial、Consolasです。

```powershell
.\docs\oescr_paper\reproduce\build_pdf.ps1 -Compiler <tectonicの実行パス>
```

計算フロー図は、ルートから `python docs/oescr_paper/reproduce/make_computation_flow.py` を実行して再生成できます。第9章の図のうち、全体・順計算・swarm連携は [make_design_workflow_figures.py](reproduce/make_design_workflow_figures.py)、コードの依存関係は [make_design_code_layout.py](reproduce/make_design_code_layout.py)、EEDF・EEPFは [make_generalized_eedf_figure.py](reproduce/make_generalized_eedf_figure.py) で再生成できます。参考文献は[組版用ファイル](manuscript/references.tex)と[BibTeX](references.bib)で確認できます。

2026年10月27日版の数値と固定ソースは、リポジトリ内の[旧版の資料](evidence/README.md)に記録しています。
