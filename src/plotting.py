"""Plotting functions, shared colors and style for all Python notebooks.

Colors must match `R/plotting.R`.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.transforms import offset_copy
from pymsaviz import MsaViz

from src.common import region_percent, window_percent

# Okabe-Ito palette (colorblind-friendly); species get colors in the order of config/species.tsv
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000"]

# residue states along the reference: identical, different, gap in the ortholog
STATE_COLORS = ["#2a78d6", "#d9d8d3", "#eb6834"]
STATE_LABELS = ["identical", "different", "gap in ortholog"]
EPITOPE_COLOR = "#ecebe7"
INSERTION_COLOR = "#000000"

STYLE = {
    "font.size": 8,
    "text.color": "#52514e",
    "axes.labelcolor": "#52514e",
    "xtick.color": "#52514e",
    "ytick.color": "#52514e",
    "axes.axisbelow": True,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "#fcfcfb",
    "axes.facecolor": "#fcfcfb",
}


def set_style():
    """Apply the shared figure style.

    Used in: 02_orthologs.ipynb
    """
    plt.rcParams.update(STYLE)


def species_colors(codes):
    """Color per species code, in the given order.

    Used in: 02_orthologs.ipynb
    """
    return {code: OKABE_ITO[i % len(OKABE_ITO)] for i, code in enumerate(codes)}


def save_figure(fig, out_base):
    """Save a figure as .png and .pdf (out_base without suffix).

    Used in: 02_orthologs.ipynb (through the plot functions)
    """
    fig.savefig(f"{out_base}.png", bbox_inches="tight", dpi=200)
    fig.savefig(f"{out_base}.pdf", bbox_inches="tight", transparent=True)


def plot_identity(title, species_alignments, window, epitope, out_base):
    """Identity to the reference along its length: one line per species, plus one state strip per species.

    species_alignments: list of (label, aligned, color); aligned from common.align_to_reference().
    Identity counts insertions in the ortholog in the denominator (region_percent); black ticks on the strips
    mark where they are. epitope: (start, end) in reference coordinates, or None.
    Used in: 02_orthologs.ipynb
    """
    n_species = len(species_alignments)
    length = len(species_alignments[0][1]["states"])
    fig, axes = plt.subplots(
        1 + n_species,
        1,
        figsize=(11, 2.6 + 0.35 * n_species),
        sharex=True,
        gridspec_kw={"height_ratios": [4] + [0.5] * n_species, "hspace": 0.15},
    )
    line_ax = axes[0]
    strip_axes = axes[1:]

    if epitope is not None:
        for ax in axes:
            ax.axvspan(epitope[0] - 0.5, epitope[1] + 0.5, color=EPITOPE_COLOR, zorder=0)
        line_ax.text((epitope[0] + epitope[1]) / 2, 103, f"epitope {epitope[0]}-{epitope[1]}", ha="center", va="bottom")

    positions = np.arange(1, length + 1)
    for (label, aligned, color), strip_ax in zip(species_alignments, strip_axes):
        states = aligned["states"]
        inserted = aligned["inserted_after"]
        identical = states == 0
        protein_identity = region_percent(identical, inserted, 1, length)
        legend_text = f"{label}: {protein_identity:.0f}% identical, {(states != 2).mean():.0%} covered"
        if inserted.sum():
            legend_text += f", {inserted.sum()} aa inserted"
        if epitope is not None:
            legend_text += f", epitope {region_percent(identical, inserted, epitope[0], epitope[1]):.0f}%"
        line_ax.plot(positions, window_percent(identical, inserted, window), color=color, lw=1.8, label=legend_text)

        strip_ax.imshow(
            states[None],
            aspect="auto",
            cmap=ListedColormap(STATE_COLORS),
            vmin=0,
            vmax=2,
            extent=(0.5, length + 0.5, 0, 1),
            interpolation="nearest",
        )
        # an insertion sits between reference residues k and k+1
        insertion_sites = np.flatnonzero(inserted) + 1.5
        strip_ax.vlines(insertion_sites, 0, 1, color=INSERTION_COLOR, lw=1)
        strip_ax.set_yticks([])
        strip_ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=7)
        strip_ax.spines[:].set_visible(False)

    line_ax.set(ylim=(0, 112), yticks=[0, 50, 100], ylabel=f"% identical\n({window}-aa window)")
    line_ax.grid(axis="y", color="#e6e5e0")
    strip_axes[-1].set(xlim=(0.5, length + 0.5), xlabel="position in reference protein (aa)")

    # species legend above the plot (outside, so it never covers the lines); the title sits above the legend
    n_columns = 2
    n_legend_rows = -(-n_species // n_columns)
    line_ax.legend(loc="lower left", bbox_to_anchor=(0, 1.01), ncol=n_columns, frameon=False, fontsize=7.5)
    line_ax.set_title(title, loc="left", fontsize=10, color="#0b0b0b", pad=8 + 12 * n_legend_rows)

    # state legend below the strips, under the x-axis label
    state_legend = [Patch(color=color, label=label) for color, label in zip(STATE_COLORS, STATE_LABELS)]
    state_legend.append(Line2D([0], [0], color=INSERTION_COLOR, lw=1, label="insertion in ortholog"))
    below_axis = offset_copy(strip_axes[-1].transAxes, fig=fig, y=-34, units="points")
    strip_axes[-1].legend(
        handles=state_legend,
        loc="upper center",
        bbox_to_anchor=(0.5, 0),
        bbox_transform=below_axis,
        ncol=4,
        frameon=False,
        fontsize=7.5,
    )

    save_figure(fig, out_base)
    plt.show()
    plt.close(fig)


def plot_msa(msa_fasta, epitope_columns, wrap_length, out_base):
    """MSA figure with pyMSAviz; the epitope region gets markers at both edges and a labelled line.

    epitope_columns: (start, end) alignment columns (1-based), or None.
    Used in: 02_orthologs.ipynb
    """
    mv = MsaViz(str(msa_fasta), wrap_length=wrap_length, show_count=True, show_consensus=True)
    if epitope_columns is not None:
        start, end = epitope_columns
        # text first: it draws its range line with markers, so the edge markers must be added after it
        mv.add_text_annotation((start, end), "epitope region", text_color="#D55E00", range_color="#D55E00")
        mv.add_markers([start], marker=">", color="#D55E00", size=8)
        mv.add_markers([end], marker="<", color="#D55E00", size=8)
    fig = mv.plotfig()
    save_figure(fig, out_base)
    plt.show()
    plt.close(fig)
