"""Regenerate the reader-facing figures from committed MuStar evidence."""
from __future__ import annotations

import json
from decimal import ROUND_CEILING, Decimal
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "figures"


def make_schematic() -> None:
    blue = "#0072B2"
    orange = "#D55E00"
    ink = "#222222"
    pale_blue = "#EAF3F8"
    pale_orange = "#FBF0E9"

    fig, ax = plt.subplots(figsize=(7.0, 2.75))
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.06, top=0.96)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    ax.text(1, 98, "PROVED: mirror-constrained class", color=blue,
            fontsize=11, weight="bold", va="top")
    ax.text(1, 56, "CERTIFIED: unrestricted counterexample", color=orange,
            fontsize=11, weight="bold", va="top")
    ax.text(99, 56, r"$\lambda=8,\;N_c=5,\;\mu^*=20$", color=ink,
            fontsize=10, ha="right", va="top")

    def box(x: float, y: float, width: float, height: float, text: str,
            edge: str, face: str, fontsize: float = 9.0) -> None:
        patch = FancyBboxPatch(
            (x, y), width, height,
            boxstyle="round,pad=0.6,rounding_size=2.0",
            linewidth=1.1, edgecolor=edge, facecolor=face,
        )
        ax.add_patch(patch)
        ax.text(x + width / 2, y + height / 2, text, ha="center", va="center",
                color=ink, fontsize=fontsize, linespacing=1.25)

    box(1, 64, 98, 22,
        r"With $\eta=\xi$, $Q_u$ is positive semidefinite exactly when" + "\n" +
        "the normal state is the unique global minimizer.", blue, pale_blue)

    box(1, 15, 47, 26, "Local test\nNormal Hessian is positive" + "\n" +
        r"throughout $T\geq1/40$.", blue, pale_blue)
    box(52, 15, 47, 26, "Global test\nA finite-support competitor has" + "\n" +
        r"lower energy at $T=1/40$.", orange, pale_orange)
    ax.text(1, 2, r"Separated coexistence at $T_*\in(1/37,4/13]$ in the spin model.",
            color=ink, fontsize=9)

    fig.savefig(FIGURES / "readable-schematic.pdf",
                metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(FIGURES / "readable-schematic.png", dpi=180)
    plt.close(fig)


def make_energy_plot() -> None:
    certificate = json.loads((ROOT / "certificates" / "certify_deeper.json").read_text(),
                             parse_float=Decimal)
    rows = []
    for name in ("deeper_cfg_t40.json", "deeper_cfg_t38.json", "deeper_cfg_t37.json"):
        entry = certificate[name]
        assert entry["negative"] and entry["N"] == 64
        t = int(entry["t"])
        upper = entry["E"][1]
        conservative_upper = upper.quantize(Decimal("0.0001"), rounding=ROUND_CEILING)
        assert upper < conservative_upper < 0
        rows.append((t, conservative_upper))
    assert [row[0] for row in rows] == [40, 38, 37]

    blue = "#0072B2"
    gray = "#6B6B6B"
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    ax.axhline(0, color=gray, linewidth=0.8, linestyle=(0, (3, 2)), zorder=0)
    for t, upper in rows:
        ax.scatter(t, upper, s=30, color=blue, edgecolor="white", linewidth=0.6, zorder=3)
        offset = (5, -13) if t == 37 else ((-5, 8) if t == 40 else (5, 7))
        align = "right" if t == 40 else "left"
        vertical = "top" if t == 37 else "bottom"
        ax.annotate(
            rf"$E_T<{upper:.4f}$",
            xy=(t, upper), xytext=offset, textcoords="offset points",
            ha=align, va=vertical, fontsize=8,
        )

    ax.set_xlim(36.5, 40.5)
    ax.set_ylim(-18, 0.8)
    ax.set_xticks([37, 38, 40], [r"$37\;(T=1/37)$", r"$38\;(T=1/38)$", r"$40\;(T=1/40)$"])
    ax.set_xlabel(r"Inverse dimensionless temperature $t=1/T$")
    ax.set_ylabel(r"Upper bound on $E_T$ (normal state: 0)")
    ax.tick_params(length=0, pad=5, which="both", top=False, right=False)
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.5, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout(pad=0.6)
    fig.savefig(FIGURES / "readable-evidence.pdf",
                metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(FIGURES / "readable-evidence.png", dpi=180)
    plt.close(fig)


def main() -> None:
    plt.style.use(FIGURES / "pub.mplstyle")
    make_schematic()
    make_energy_plot()
    print("Generated the reader-facing schematic and deeper-witness plot from committed certificates.")


if __name__ == "__main__":
    main()
