# OESCRの理論・実装と数値検証

低圧プラズマの準位密度と発光から、装置が観測する波長ビンを予測し、その観測がどの状態量を拘束するかを扱う技術レポートです。本文はTeX原稿から組版できます。[主原稿](manuscript/main.tex)

第1〜5節で使う物理式と逆解析の前提を定め、第6節で現行の実行経路に対応づけます。第7節は解析解と生成データによる確認、第8節は公開測定との比較です。第9節は現行の観測・物理モデルを広げる条件付きの設計案と、採用時の確認方法を扱います。日常の設定と実行は[利用・開発文書](../README.md)を参照してください。

## 図表の根拠

本文の数値例は2026年11月22日の実行に基づきます。実行環境、対象コマンド、終了値とソース・入力の識別子は実行マニフェストにあります。集計からは、解析解との光量差、二帯域と六カーネルArの回復、共通状態の判定、公開データとの比較を確認できます。公開測定の出典、固定観測と独立参照、比較方法は各データの案内にあります。[実行マニフェスト](data/run_manifest.json) · [数値の集計](data/benchmark_metrics.json) · [公開測定の集計](data/external_comparisons.json) · [公開測定の再現手順](../../examples/validation/README.md)

## ベンチマークの再実行

リポジトリのルートで開発用依存を導入し、新しい出力先を指定します。

```bash
python -m pip install -e ".[dev]"
python docs/oescr_paper/reproduce/run_benchmarks.py --out .local_outputs/paper_check
```

出力先に標準結果、各コマンドのログ、`run_execution.json` が揃います。固定Ar/Cl₂の回復未達で共通状態のコマンドが終了値1を返し、上位ランナーも非ゼロを返します。他の確認は継続されます。共通状態のケース別判定と各ログを読んで、実行エラーと科学的な回復未達を区別します。[共通状態の判定](../common_state_benchmark.md)

掲載する図表を更新する際は、同じソース・入力を使い、直前の実行先を指定します。

```bash
python docs/oescr_paper/reproduce/make_benchmark_figures.py --out .local_outputs/paper_check
```

`--out` は読込先です。このコマンドは論文ディレクトリの `data/` と `figures/` に集計と図を書き出します。生成の確認だけを行う場合は、計算ソース、例、再現ツールを含む同じチェックアウトのコピーで、再実行と図表生成を行います。

## PDFの組版

チェックアウトにある図表を使って組版できます。TectonicとYu Mincho、Yu Gothic、Times New Roman、Arial、Consolasが必要です。PowerShellで次を実行すると、`.local_outputs/paper_typeset/main.pdf` に出力されます。

```powershell
.\docs\oescr_paper\reproduce\build_pdf.ps1 -Compiler tectonic
```

TectonicがPATHにない場合は、`-Compiler` に実行ファイルのパスを指定します。論文中の引用は組版用文献一覧に対応します。[組版用文献一覧](manuscript/references.tex) · [BibTeX](references.bib)
