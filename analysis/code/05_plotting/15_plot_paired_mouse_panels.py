"""Draw manuscript sample-composition and paired pseudobulk panels from frozen CSVs."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "figures"
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "Arial", "font.size": 7, "axes.linewidth": 0.55,
    "xtick.labelsize": 7, "ytick.labelsize": 6, "legend.fontsize": 6,
    "pdf.fonttype": 42, "savefig.facecolor": "white",
})

# Match the published primary atlas in 04_plot_T2_primary.R.
CELL_COLORS = {
    "Suprabasal IFE": "#A6CEE3", "Basal IFE": "#B2DF8A",
    "Cycling basal": "#FB9A99", "Terminal IFE": "#FDBF6F",
    "IRS/CX": "#FFFF99", "ORS": "#33A02C", "ORS/HFSC_like": "#E31A1C",
    "Mixed": "#CAB2D6", "uHF": "#FF7F00", "CP": "#9C6BB5",
    "FIB": "#B15928", "Immune": "#1F78B4",
}


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path.with_suffix(".pdf"))
    fig.savefig(path.with_suffix(".png"), dpi=600)
    plt.close(fig)
    print("Exported", path.name, "[PDF + PNG]")


def composition():
    frame = pd.read_csv(FIG / "Fig4/source_data/06_cell_composition_by_sample.csv")
    counts = frame.pivot(index="sample_id", columns="celltype", values="n_cells").fillna(0)
    samples = [f"{raw}-{pair}" for pair in (1, 2, 3) for raw in ("X", "M")]
    if set(counts.index) != set(samples) or set(counts.columns) != set(CELL_COLORS):
        raise ValueError("Unexpected primary sample IDs or annotation labels")
    counts = counts.loc[samples, list(CELL_COLORS)]
    totals = counts.sum(axis=1)
    if not frame["sample_id"].map(totals).eq(frame["total_cells"]).all():
        raise ValueError("Composition counts do not match the saved sample totals")
    shares = counts.div(totals, axis=0)

    fig, ax = plt.subplots(figsize=(154 * MM, 81 * MM))
    fig.subplots_adjust(left=.09, right=.985, top=.955, bottom=.31)
    positions = [0, 1, 2.5, 3.5, 5, 6]
    bottom = shares.iloc[:, 0] * 0
    for cell_type, color in CELL_COLORS.items():
        ax.bar(positions, shares[cell_type], bottom=bottom, width=.72, color=color,
               edgecolor="white", linewidth=.32)
        bottom = bottom + shares[cell_type]
    for pos, total in zip(positions, totals):
        ax.text(pos, 1.025, f"{int(total):,}", ha="center", va="bottom", fontsize=6)
    for pair, center in enumerate((.5, 3, 5.5), start=1):
        ax.text(center, -.17, f"Pair {pair}", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=6)
    ax.set(xticks=positions, xticklabels=[f"{density}{pair}" for pair in (1, 2, 3)
           for density in ("L", "H")], ylim=(0, 1.11), ylabel="Captured cells (%)")
    ax.set_yticks([0, .25, .5, .75, 1])
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
    ax.tick_params(axis="x", length=0, pad=4)
    ax.spines[["top", "right"]].set_visible(False)
    handles = [Patch(facecolor=c, label=k.replace("ORS/HFSC_like", "ORS/HFSC-like"))
               for k, c in CELL_COLORS.items()]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.52, .025),
               ncol=4, frameon=False, handlelength=1.15, columnspacing=1.6)
    save(fig, FIG / "Fig4/main/08_paired_sample_cell_composition")


def paired_expression():
    frame = pd.read_csv(FIG / "Fig7/source_data/IF_candidate_paired_normalized_counts.csv")
    panels = [("Il11ra1", "ORS B1"), ("Nr4a1", "ORS B2")]
    pair_colors = {1: "#396C8C", 2: "#B6684F", 3: "#43826B"}
    # Halve each plotting area's physical x-axis length. Keep the original
    # height, font sizes, outer margins and inter-panel gap in millimetres.
    original_panel_mm = 111 * (.975 - .165) / (2 + .52)
    left_mm, right_mm = 111 * .165, 111 * (1 - .975)
    gap_mm = original_panel_mm * .52
    panel_mm = original_panel_mm / 2
    width_mm = left_mm + 2 * panel_mm + gap_mm + right_mm
    fig, axes = plt.subplots(1, 2, figsize=(width_mm * MM, 63 * MM))
    fig.subplots_adjust(left=left_mm / width_mm, right=1 - right_mm / width_mm,
                        top=.80, bottom=.25, wspace=gap_mm / panel_mm)
    for ax, (gene, cell_type) in zip(axes, panels):
        subset = frame[(frame["gene"] == gene) & (frame["celltype"] == cell_type)]
        if sorted(subset["pair"]) != [1, 2, 3]:
            raise ValueError(f"Expected three unique recipient pairs for {gene}, {cell_type}")
        for row in subset.itertuples():
            ax.plot([0, 1], [row.L_X_normalized_count, row.H_M_normalized_count],
                    color=pair_colors[row.pair], marker="o", markersize=3.2, linewidth=.8,
                    label=f"Pair {row.pair}")
        ax.set(xlim=(-.26, 1.26), xticks=[0, 1], xticklabels=["L", "H"])
        ax.set_ylim(bottom=0)
        ax.set_title(cell_type, fontsize=7, pad=5)
        ax.text(.5, 1.17, gene, transform=ax.transAxes, ha="center", va="bottom",
                fontsize=8, fontstyle="italic")
        ax.spines[["top", "right"]].set_visible(False)
    fig.supylabel("Normalized pseudobulk count", fontsize=7, x=.025, y=.53)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.56, .025),
               ncol=3, frameon=False, handlelength=1.6)
    save(fig, FIG / "Fig6/main/07_paired_candidate_gene_expression")


if __name__ == "__main__":
    composition()
    paired_expression()
