"""Figures for the manuscript."""

import matplotlib.pyplot as plt
import numpy as np


def plots(a, r, p, folder):
    blue, orange, gray = "#126575", "#b34420", "#768396"
    plt.rcParams.update(
        {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}
    )
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
    ax, b = axes
    a = a.sort_values("EMT_beta")
    colors = np.where(a.FDR >= 0.05, gray, np.where(a.EMT_beta > 0, orange, blue))
    ax.scatter(np.arange(1, len(a) + 1), a.EMT_beta, c=colors, s=11)
    ax.axhline(0, color="k", lw=0.7)
    ax.set(
        xlabel="Compound ID rank by slope",
        ylabel="Adjusted slope",
        title="A   GDSC2 associations",
    )
    b.scatter(r.EMT_beta, r.median_score_beta, s=13, c=blue, alpha=0.7)
    b.axhline(0, color=gray, lw=0.6)
    b.axvline(0, color=gray, lw=0.6)
    b.set(
        xlabel="Mean-based slope",
        ylabel="Median-based slope",
        title="B   Score sensitivity",
    )
    fig.savefig(folder / "discovery.png", dpi=300)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained", sharey=True)
    for ax, screen in zip(axes, ["MTS010", "HTS002"]):
        for group, offset, color, label in [
            ("all", 0.13, blue, "All eligible"),
            ("disjoint", -0.13, orange, "Disjoint"),
        ]:
            d = p[(p.screen == screen) & (p.subset == group)].sort_values(
                "drug", ascending=False
            )
            ax.errorbar(
                d.beta,
                np.arange(len(d)) + offset,
                xerr=[d.beta - d.low, d.high - d.beta],
                color=color,
                fmt="o",
                ms=4,
                capsize=2,
                label=label,
            )
        ax.set_yticks(np.arange(len(d)), d.drug)
        ax.axvline(0, color=gray, lw=1, ls="--")
        ax.set(
            title=screen,
            xlabel="Standardized AUC slope",
            xlim=(-0.25, 0.65),
            ylim=(-0.65, 6.25),
        )
        ax.legend(ncol=2, frameon=False, fontsize=9, loc="upper center")
    fig.savefig(folder / "cross_screen.png", dpi=300)
    plt.close(fig)
