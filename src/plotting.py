"""Plotting functions, shared colors and style for all Python notebooks.

Colors must match `R/plotting.R`.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from pymsaviz import MsaViz

# Okabe-Ito palette (colorblind-friendly); species get colors in the order of config/species.tsv
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000"]

# residue states along the reference: identical, different, gap in the ortholog
STATE_COLORS = ["#2a78d6", "#d9d8d3", "#eb6834"]
STATE_LABELS = ["identical", "different", "gap in ortholog"]
EPITOPE_COLOR = "#ecebe7"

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


def plot_identity(title, species_states, window, epitope, out_base):
    """Identity to the reference along its length: one line per species, plus one state strip per species.

    species_states: list of (label, states, color); states from residue_states() (0 identical, 1 different, 2 gap).
    epitope: (start, end) in reference coordinates, or None.
    Used in: 02_orthologs.ipynb
    """
    n_species = len(species_states)
    length = len(species_states[0][1])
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

    kernel = np.ones(window)
    positions = np.arange(1, length + 1)
    for (label, states, color), strip_ax in zip(species_states, strip_axes):
        identical = (states == 0).astype(int)
        # mean identity in a window around each residue (shorter windows at the ends)
        window_identity = 100 * np.convolve(identical, kernel, "same") / np.convolve(np.ones(length), kernel, "same")
        legend_text = f"{label}: {identical.mean():.0%} identical, {(states != 2).mean():.0%} covered"
        if epitope is not None:
            epitope_identity = identical[epitope[0] - 1 : epitope[1]].mean()
            legend_text += f", epitope {epitope_identity:.0%}"
        line_ax.plot(positions, window_identity, color=color, lw=1.8, label=legend_text)

        strip_ax.imshow(
            states[None],
            aspect="auto",
            cmap=ListedColormap(STATE_COLORS),
            vmin=0,
            vmax=2,
            extent=(0.5, length + 0.5, 0, 1),
            interpolation="nearest",
        )
        strip_ax.set_yticks([])
        strip_ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=7)
        strip_ax.spines[:].set_visible(False)

    line_ax.set(ylim=(0, 112), yticks=[0, 50, 100], ylabel=f"% identical\n({window}-aa window)")
    line_ax.grid(axis="y", color="#e6e5e0")
    line_ax.legend(loc="lower left", frameon=False, fontsize=7)
    line_ax.set_title(title, loc="left", fontsize=10, color="#0b0b0b")
    strip_axes[-1].set(xlim=(0.5, length + 0.5), xlabel="position in reference protein (aa)")

    state_legend = [Patch(color=color, label=label) for color, label in zip(STATE_COLORS, STATE_LABELS)]
    fig.legend(handles=state_legend, loc="upper right", ncol=3, frameon=False, bbox_to_anchor=(0.9, 0.98))

    save_figure(fig, out_base)
    plt.show()
    plt.close(fig)


def plot_msa(msa_fasta, epitope_columns, wrap_length, marker, out_base):
    """MSA figure with pyMSAviz; the epitope region gets markers at both edges and a labelled line.

    epitope_columns: (start, end) alignment columns (1-based), or None.
    Used in: 02_orthologs.ipynb
    """
    mv = MsaViz(str(msa_fasta), wrap_length=wrap_length, show_count=True, show_consensus=True)
    if epitope_columns is not None:
        start, end = epitope_columns
        # text first: it draws its range line with markers, so the edge markers must be added after it
        mv.add_text_annotation((start, end), "epitope region", text_color="#D55E00", range_color="#D55E00")
        mv.add_markers([start, end], marker=marker, color="#D55E00", size=8)
    fig = mv.plotfig()
    save_figure(fig, out_base)
    plt.show()
    plt.close(fig)
