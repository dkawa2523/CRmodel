"""Render the three printable design workflows used in section 9."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.path import Path as PlotPath


OUTPUT = Path(__file__).resolve().parents[1] / "figures"
FONT_DIRECTORY = Path("C:/Windows/Fonts")
WIDTH = 466
TEXT = "#203343"
MUTED = "#4c6070"
BLUE = "#295b83"
BLUE_PALE = "#edf4fb"
TEAL = "#286a61"
TEAL_PALE = "#eef7f5"
VIOLET = "#60517a"
VIOLET_PALE = "#f3f0f8"
GRAY = "#637789"
GRAY_PALE = "#f2f5f7"
BORDER = "#afbeca"


class Diagram:
    def __init__(self, height: int, fonts: tuple[FontProperties, FontProperties]) -> None:
        self.figure = plt.figure(figsize=(WIDTH / 72, height / 72), facecolor="white")
        self.axis = self.figure.add_axes((0, 0, 1, 1))
        self.axis.set(xlim=(0, WIDTH), ylim=(0, height))
        self.axis.set_axis_off()
        self.normal, self.bold = fonts

    def text(self, x, y, label, *, size=9.3, bold=False, color=TEXT, align="center") -> None:
        self.axis.text(
            x, y, label, ha=align, va="center", color=color, fontsize=size,
            fontproperties=self.bold if bold else self.normal, linespacing=1.17, zorder=4,
        )

    def frame(self, x, y, width, height, *, fill, edge, radius=4) -> None:
        self.axis.add_patch(FancyBboxPatch(
            (x, y), width, height, boxstyle=f"round,pad=0,rounding_size={radius}",
            linewidth=0.85, facecolor=fill, edgecolor=edge, zorder=0,
        ))

    def panel(self, x, y, width, height, title, *, fill=GRAY_PALE, color=BLUE) -> None:
        self.frame(x, y, width, height, fill=fill, edge=BORDER)
        self.text(x + width / 2, y + height - 15, title, size=10.2, bold=True, color=color)

    def card(self, x, y, width, height, title, body, *, color=BLUE) -> None:
        self.frame(x, y, width, height, fill="white", edge=color, radius=3)
        self.text(x + width / 2, y + height - 11, title, size=9.6, bold=True, color=color)
        self.text(x + width / 2, y + (height - 19) / 2, body, size=8.8)

    def line(self, *points, color=BLUE, tip=True, dashed=False) -> None:
        codes = [PlotPath.MOVETO] + [PlotPath.LINETO] * (len(points) - 1)
        self.axis.add_patch(FancyArrowPatch(
            path=PlotPath(points, codes), arrowstyle="-|>" if tip else "-",
            mutation_scale=9, linewidth=1.15, color=color,
            linestyle="--" if dashed else "-", zorder=2,
        ))

    def save(self, stem: str) -> None:
        self.figure.savefig(OUTPUT / f"{stem}.pdf", metadata={"CreationDate": None, "ModDate": None})
        self.figure.savefig(OUTPUT / f"{stem}.png", dpi=300)
        plt.close(self.figure)


def overview(fonts: tuple[FontProperties, FontProperties]) -> None:
    diagram = Diagram(220, fonts)
    diagram.panel(5, 27, 105, 185, "1  入力")
    diagram.panel(122, 27, 105, 185, "2  問題準備", fill=BLUE_PALE)
    diagram.panel(239, 27, 105, 185, "3  反復評価", fill=TEAL_PALE, color=TEAL)
    diagram.panel(356, 27, 105, 185, "4  結果")

    for y, title, body in (
        (140, "解析要求", "対象量・報告範囲"),
        (94, "物理ケース", "条件・式・データ"),
        (48, "整形済み観測", "OES・補助観測"),
    ):
        diagram.card(12, y, 91, 37, title, body)
    for y, title, body in (
        (140, "状態量の割当て", "固定・推定・導出"),
        (94, "順モデルの構成", "式・格子・光路"),
        (48, "比較の準備", "観測行・誤差モデル"),
    ):
        diagram.card(129, y, 91, 37, title, body)
    for y, title, body in (
        (140, "状態と順予測", "CR・発光・補助量"),
        (94, "観測比較", "実測と予測の残差"),
        (48, "候補係数の更新", "最適化"),
    ):
        diagram.card(246, y, 80, 37, title, body, color=TEAL)
    for y, title, body in (
        (140, "物理量", "値・単位・範囲"),
        (94, "実測と予測", "同じ観測軸で表示"),
        (48, "測定による拘束", "仮定・来歴を併記"),
    ):
        diagram.card(363, y, 91, 37, title, body)

    for left, right in ((110, 122), (227, 239), (344, 356)):
        diagram.line((left, 113), (right, 113))
    diagram.line((286, 140), (286, 131), color=TEAL)
    diagram.line((286, 94), (286, 85), color=TEAL)
    diagram.line((326, 66.5), (336, 66.5), (336, 158.5), (326, 158.5), color=TEAL, dashed=True)
    diagram.text(291.5, 38, "破線は試行の繰返し", size=8.4, color=TEAL)
    diagram.text(WIDTH / 2, 12, "入力の検証と解析の実行で、同じ問題準備を使う。", size=9.1, color=MUTED)
    diagram.save("design_overview_lr")


def forward(fonts: tuple[FontProperties, FontProperties]) -> None:
    diagram = Diagram(247, fonts)
    diagram.panel(5, 50, 87, 189, "状態の構成")
    diagram.panel(104, 50, 83, 189, "反応頻度", fill=BLUE_PALE)
    diagram.panel(199, 50, 71, 189, "準位収支", fill=TEAL_PALE, color=TEAL)
    diagram.panel(282, 50, 71, 189, "固有発光", fill=TEAL_PALE, color=TEAL)
    diagram.panel(365, 50, 96, 189, "観測予測")

    diagram.card(11, 164, 75, 44, "状態と条件", "推定係数・固定値\n領域への割当て")
    diagram.card(11, 109, 75, 43, "電子状態", r"電子密度 $n_e$" "\n" r"EEDF $f_E$")
    diagram.card(11, 55, 75, 42, "気体・供給粒子", "圧力・温度・組成\n種密度と供給値")
    diagram.line((48.5, 164), (48.5, 152))
    diagram.line((86, 186), (89, 186), (89, 76), (86, 76))

    for y, title, body in (
        (175, "電子衝突", "断面積と EEDF"),
        (135, "重粒子衝突", "相手密度と係数"),
        (95, "放射・再吸収", "遷移率と捕獲"),
        (55, "壁損失", "境界と損失率"),
    ):
        diagram.card(110, y, 71, 35, title, body)

    diagram.card(204, 144, 61, 48, "行列組立て", r"行列 $M$" "\n" r"外部供給 $\mathbf{b}$", color=TEAL)
    diagram.card(204, 75, 61, 48, "定常 CR", "領域ごとの\n準位密度", color=TEAL)
    diagram.line((234.5, 144), (234.5, 123), color=TEAL)

    diagram.card(287, 144, 61, 48, "線と帯", "固有形状に\n強度を配分", color=TEAL)
    diagram.card(287, 75, 61, 48, "発光率", "領域別の\n分光発光率", color=TEAL)
    diagram.line((317.5, 144), (317.5, 123), color=TEAL)

    diagram.card(371, 160, 84, 43, "視線投影", "経路・受光条件\nで放射を計算")
    diagram.card(371, 110, 84, 42, "装置応答", "透過率と\n線広がり関数")
    diagram.card(371, 59, 84, 42, "予測スペクトル", "測定ごとの\n波長ビンに整合")
    diagram.line((413, 160), (413, 152))
    diagram.line((413, 110), (413, 101))

    for left, right in ((92, 104), (187, 199), (270, 282), (353, 365)):
        diagram.line((left, 132), (right, 132))
    diagram.frame(86, 8, 119, 23, fill="white", edge=BORDER, radius=3)
    diagram.text(145.5, 19.5, "反応・遷移・境界データ", size=8.9, color=MUTED)
    diagram.line((145.5, 31), (145.5, 50), color=GRAY)
    diagram.frame(347, 8, 114, 23, fill="white", edge=BORDER, radius=3)
    diagram.text(404, 19.5, "幾何・装置・波長範囲", size=8.9, color=MUTED)
    diagram.line((404, 31), (404, 50), color=GRAY)
    diagram.save("design_forward_lr")


def swarm(fonts: tuple[FontProperties, FontProperties]) -> None:
    diagram = Diagram(188, fonts)
    diagram.panel(5, 36, 279, 144, "外部で計算・整形", fill=VIOLET_PALE, color=VIOLET)
    diagram.panel(293, 36, 168, 144, "OESCR で評価", fill=BLUE_PALE)

    diagram.card(10, 73, 80, 61, "入力の準備", r"換算電場 $E/N$ [Td]" "\n" "組成・衝突断面積", color=VIOLET)
    diagram.card(103, 73, 70, 61, "電子輸送計算", "BOLSIG+\nMagboltz 等", color=VIOLET)
    diagram.line((90, 103.5), (103, 103.5), color=VIOLET)
    diagram.line((173, 103.5), (180, 103.5), color=VIOLET, tip=False)
    diagram.line((180, 103.5), (180, 128.5), (188, 128.5), color=VIOLET)
    diagram.line((180, 103.5), (180, 69.5), (188, 69.5), color=VIOLET)

    diagram.card(188, 105, 89, 47, "EEDF 表", r"$E$ [eV]、$f_E$ [eV$^{-1}$]" "\n" "面積を 1 に規格化", color=VIOLET)
    diagram.card(188, 46, 89, 47, "過程別の係数表", r"二体係数 [m$^3$ s$^{-1}$]" "\n" "過程 ID と条件軸", color=VIOLET)
    diagram.line((277, 128.5), (300, 128.5))
    diagram.line((277, 69.5), (300, 69.5))

    diagram.card(300, 105, 90, 47, "既存の EEDF 入力", "領域の分布を指定\n断面積から率を積分")
    diagram.card(300, 46, 90, 47, "過程別の係数入力", "固定値は既存経路\n条件間の補間は拡張")
    diagram.card(407, 73, 47, 61, "CR", "反応頻度\nから\n準位密度", color=TEAL)
    diagram.line((390, 128.5), (398, 128.5), (398, 103.5), color=TEAL, tip=False)
    diagram.line((390, 69.5), (398, 69.5), (398, 103.5), color=TEAL, tip=False)
    diagram.line((398, 103.5), (407, 103.5), color=TEAL)

    diagram.text(WIDTH / 2, 16, r"1 Td = $10^{-21}$ V m$^2$。同一過程の速度係数は一つの経路から与える。", size=8.9, color=MUTED)
    diagram.save("design_swarm")


def main() -> None:
    paths = (FONT_DIRECTORY / "YuGothM.ttc", FONT_DIRECTORY / "YuGothB.ttc")
    if any(not path.is_file() for path in paths):
        raise FileNotFoundError("The workflow diagrams require the Windows Yu Gothic Medium and Bold fonts.")
    fonts = (FontProperties(fname=str(paths[0])), FontProperties(fname=str(paths[1])))
    plt.rcParams.update({"pdf.fonttype": 42, "mathtext.fontset": "dejavusans"})
    OUTPUT.mkdir(parents=True, exist_ok=True)
    overview(fonts)
    forward(fonts)
    swarm(fonts)


if __name__ == "__main__":
    main()
