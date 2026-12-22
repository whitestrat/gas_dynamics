"""Единая цветовая схема и оформление графиков."""

import matplotlib.pyplot as plt

DARK = "#1E3B2F"
MUTED = "#7c8a58"
ACCENT = "#DB9558"
SAND = "#808080"
LIGHT = "#F5F0E6"

LINES = (ACCENT, MUTED, DARK, "#2A4380", SAND)


def make_axes(title, xlabel, ylabel, figsize=(8.5, 4.5)):
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["cmr10"],
        "mathtext.fontset": "cm",
        "axes.formatter.use_mathtext": True,
    })

    fig, ax = plt.subplots(figsize=figsize, dpi=120, facecolor=LIGHT, constrained_layout=True)
    ax.set_facecolor(LIGHT)
    ax.set_title(title, fontsize=16, color=DARK)
    ax.set_xlabel(xlabel, fontsize=14, color=DARK)
    ax.set_ylabel(ylabel, fontsize=14, color=DARK)

    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("bottom", "left"):
        ax.spines[side].set_color(SAND)
    ax.tick_params(colors=DARK, labelsize=14)
    ax.grid(color=SAND)
    ax.set_axisbelow(True)
    return fig, ax
