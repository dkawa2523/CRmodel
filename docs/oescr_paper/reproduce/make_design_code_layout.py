"""Draw the proposed OESCR module dependencies for section 9."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


def main() -> None:
    output = Path(__file__).resolve().parents[1] / "figures" / "design_code_layout"
    font_families = ["Noto Sans CJK JP", "Yu Gothic", "Meiryo", "IPA Gothic"]
    regular = FontProperties(
        fname=findfont(FontProperties(family=font_families), fallback_to_default=False)
    )
    bold = FontProperties(
        fname=findfont(FontProperties(family=font_families, weight="bold"), fallback_to_default=False)
    )
    plt.rcParams["pdf.fonttype"] = 42
    figure = plt.figure(figsize=(164 / 25.4, 98 / 25.4), facecolor="white")
    axis = figure.add_axes((0, 0, 1, 1), xlim=(0, 164), ylim=(0, 98))
    axis.set_axis_off()

    ink = "#24364b"
    border = "#8494a6"
    connector = "#4e637c"

    def card(
        x: float, y: float, width: float, heading: str, detail: str, *, fill: str = "#f4f7fa"
    ) -> None:
        height = 15.0
        axis.add_patch(
            FancyBboxPatch(
                (x, y), width, height, boxstyle="round,pad=0,rounding_size=1.7",
                edgecolor=border, facecolor=fill, linewidth=0.7, zorder=2,
            )
        )
        axis.text(
            x + width / 2, y + 10.0, heading, ha="center", va="center",
            fontproperties=bold, fontsize=9.3, color=ink, zorder=3,
        )
        axis.text(
            x + width / 2, y + 4.5, detail, ha="center", va="center",
            fontproperties=regular, fontsize=8.0, color=ink, zorder=3,
        )

    def arrow(start: tuple[float, float], end: tuple[float, float]) -> None:
        axis.add_patch(
            FancyArrowPatch(
                start, end, arrowstyle="-|>", color=connector,
                linewidth=0.85, mutation_scale=8, shrinkA=0, shrinkB=0, zorder=1,
            )
        )

    card(56, 81, 107, "利用入口", "cli.py  /  api.py", fill="#e9eef5")
    card(1, 57, 49, "入力・原子分子データ", "io  /  data")
    card(56, 57, 51, "共通の問題準備・候補評価", "inverse/problem.py（案）", fill="#e2edf9")
    card(113, 57, 50, "最適化・感度", "inverse/optimize.py ほか")
    card(56, 33, 51, "順モデルと状態構築", "forward/compiled.py・model.py", fill="#e7f2ee")
    card(113, 33, 50, "観測の比較", "inverse/objectives.py ほか")
    card(1, 8, 49, "速度係数・準位収支", "physics")
    card(56, 8, 51, "視線と経路長", "geometry")
    card(113, 8, 50, "分光装置の応答", "instrument")

    arrow((81.5, 81), (81.5, 72))
    arrow((138, 81), (138, 72))
    arrow((113, 64.5), (107, 64.5))
    arrow((56, 64.5), (50, 64.5))
    arrow((81.5, 57), (81.5, 48))
    axis.plot((94, 138), (52, 52), color=connector, linewidth=0.85, zorder=1)
    axis.plot((94, 94), (57, 52), color=connector, linewidth=0.85, zorder=1)
    arrow((138, 52), (138, 48))
    axis.plot((25.5, 138), (28, 28), color=connector, linewidth=0.85, zorder=1)
    axis.plot((81.5, 81.5), (33, 28), color=connector, linewidth=0.85, zorder=1)
    for x in (25.5, 81.5, 138):
        arrow((x, 28), (x, 23))

    axis.text(
        1, 3, "矢印は主な呼出し・利用の向き。共通準備が順計算と観測比較を接続する。",
        fontproperties=regular, fontsize=7.8, color=ink, va="center",
    )
    figure.savefig(output.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    figure.savefig(output.with_suffix(".png"), dpi=240)
    plt.close(figure)


if __name__ == "__main__":
    main()
