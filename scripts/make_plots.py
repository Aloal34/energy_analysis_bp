#!/usr/bin/env python3
"""Figures for the PKLR interface energy analysis.

Reads the CSV tables written by energy.py and alascan.py and writes the
figures used in the report.

Example:
    python3 make_plots.py --results results --figures figures
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

# colours used for the three energy components everywhere
COMP_COLORS = {
    "elec": "#2c6fbb",
    "vdw": "#e08214",
    "solv": "#4daf4a",
}
CLASH_VDW = 2.0   # kcal/mol: above this the vdw term means atoms are overlapping

PAIR_LABEL = {
    "AC": "A-C (large interface)",
    "AB": "A-B (small interface)",
}


def load(results, pair):
    # read the per-residue energies and the Ala scan for one chain pair
    res = pd.read_csv(os.path.join(results, f"{pair}_residues.csv"))
    ala = pd.read_csv(os.path.join(results, f"{pair}_ala.csv"))
    res["label"] = res["resname"] + res["resnum"].astype(str) + "." + res["chain"]
    ala["label"] = ala["resname"] + ala["resnum"].astype(str) + "." + ala["chain"]
    # flag residues that clash sterically across the interface
    res["clash"] = res["vdw"] > CLASH_VDW
    clashed = set(zip(res.loc[res["clash"], "chain"], res.loc[res["clash"], "resnum"]))
    ala["clash"] = [(c, n) in clashed for c, n in zip(ala["chain"], ala["resnum"])]
    return res, ala


def plot_interface_energy(res, pair, figures, top=25):
    # keep only interface residues and take the most stabilising ones
    iface = res[res["interface"] == 1].nsmallest(top, "E_full").iloc[::-1]
    y = np.arange(len(iface))

    fig, ax = plt.subplots(figsize=(7.2, 0.30 * len(iface) + 1.4))
    # stack the three components, positive and negative sides kept separate
    left_pos = np.zeros(len(iface))
    left_neg = np.zeros(len(iface))
    for comp in ("elec", "vdw", "solv"):
        v = iface[comp].to_numpy()
        left = np.where(v >= 0, left_pos, left_neg)
        ax.barh(
            y,
            v,
            left=left,
            color=COMP_COLORS[comp],
            edgecolor="white",
            linewidth=0.4,
            label=comp,
        )
        left_pos += np.where(v >= 0, v, 0)
        left_neg += np.where(v < 0, v, 0)

    # mark the total energy of each residue
    ax.plot(
        iface["E_full"],
        y,
        "k.",
        markersize=5,
        label="total",
    )
    ax.set_yticks(y)
    ax.set_yticklabels(iface["label"], fontsize=7.5)
    ax.axvline(0, color="0.3", linewidth=0.8)
    ax.set_xlabel("energy (kcal/mol)")
    ax.set_title(f"Top {top} interface residues by interaction energy - {PAIR_LABEL[pair]}")
    ax.legend(frameon=False, fontsize=8, ncol=4, loc="lower right")
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    out = os.path.join(figures, f"fig1_interface_energy_{pair}.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_alascan(ala, pair, figures, top=25):
    # largest destabilisation on mutation to Ala = hot spots
    iface = ala[ala["interface"] == 1].nlargest(top, "ddG_ala").iloc[::-1]
    y = np.arange(len(iface))

    fig, ax = plt.subplots(figsize=(7.2, 0.30 * len(iface) + 1.4))
    # stacked contributions of the removed side-chain atoms
    left_pos = np.zeros(len(iface))
    left_neg = np.zeros(len(iface))
    for comp, col in (("elec", "d_elec"), ("vdw", "d_vdw"), ("solv", "d_solv")):
        v = iface[col].to_numpy()
        left = np.where(v >= 0, left_pos, left_neg)
        ax.barh(
            y,
            v,
            left=left,
            color=COMP_COLORS[comp],
            edgecolor="white",
            linewidth=0.4,
            label=comp,
        )
        left_pos += np.where(v >= 0, v, 0)
        left_neg += np.where(v < 0, v, 0)

    ax.plot(
        iface["ddG_ala"],
        y,
        "k.",
        markersize=5,
        label="ddG(Ala)",
    )
    ax.set_yticks(y)
    ax.set_yticklabels(iface["label"], fontsize=7.5)
    ax.axvline(0, color="0.3", linewidth=0.8)
    ax.set_xlabel("ddG on mutation to Ala (kcal/mol)")
    ax.set_title(f"Computational Ala scanning - {PAIR_LABEL[pair]}")
    ax.legend(frameon=False, fontsize=8, ncol=4, loc="lower right")
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    out = os.path.join(figures, f"fig2_alascan_{pair}.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_ala_vs_direct(data, figures):
    # does the Ala scan reproduce the direct interaction energies?
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.4))
    for ax, pair in zip(axes, ("AC", "AB")):
        ala = data[pair][1]
        iface = ala[ala["interface"] == 1]
        ok = iface[~iface["clash"]]
        bad = iface[iface["clash"]]
        r = pearsonr(ok["E_full"], ok["ddG_ala"])[0]
        rho = spearmanr(ok["E_full"], ok["ddG_ala"])[0]
        r_all = pearsonr(iface["E_full"], iface["ddG_ala"])[0]

        ax.scatter(
            ok["E_full"],
            ok["ddG_ala"],
            s=18,
            color="#2c6fbb",
            alpha=0.75,
            edgecolor="none",
            label="interface residues",
        )
        ax.scatter(
            bad["E_full"],
            bad["ddG_ala"],
            s=34,
            color="#d62728",
            marker="x",
            linewidth=1.3,
            label="steric clash (excluded)",
        )
        # name the strongest hot spots, nudged apart so the labels stay readable
        for k, (_, row) in enumerate(ok.nlargest(5, "ddG_ala").iterrows()):
            ax.annotate(
                row["label"],
                (row["E_full"], row["ddG_ala"]),
                fontsize=7,
                xytext=(6, -2 - 9 * k),
                textcoords="offset points",
                arrowprops=dict(arrowstyle="-", linewidth=0.5, color="0.6"),
            )
        ax.axhline(0, color="0.5", linewidth=0.7)
        ax.axvline(0, color="0.5", linewidth=0.7)
        ax.set_xlabel("direct interaction energy E_full (kcal/mol)")
        ax.set_ylabel("ddG(Ala) (kcal/mol)")
        ax.set_title(
            f"{PAIR_LABEL[pair]}\nwithout clashes: r = {r:.2f}, Spearman = {rho:.2f}"
            f"   (all residues: r = {r_all:.2f})",
            fontsize=9.5,
        )
        ax.legend(frameon=False, fontsize=7.5, loc="lower left")
        ax.grid(alpha=0.25)
    fig.tight_layout()
    out = os.path.join(figures, "fig3_ala_vs_direct.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_clashes(data, figures):
    # the few residues whose van der Waals term is repulsive, and what they cost
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
    for ax, pair in zip(axes, ("AC", "AB")):
        res = data[pair][0]
        bad = res[res["clash"]].sort_values("vdw", ascending=False)
        ax.bar(
            np.arange(len(bad)),
            bad["vdw"],
            color="#d62728",
            alpha=0.85,
        )
        ax.set_xticks(np.arange(len(bad)))
        ax.set_xticklabels(bad["label"], rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("vdw energy (kcal/mol)")
        # compare the totals with and without these residues
        dg = res["dG_share"].sum()
        dg_clean = res.loc[~res["clash"], "dG_share"].sum()
        ax.set_title(
            f"{PAIR_LABEL[pair]}\ndG = {dg:.0f} with clashes, {dg_clean:.0f} without",
            fontsize=9.5,
        )
        ax.grid(axis="y", alpha=0.25)
    fig.suptitle("Residues with unrelieved steric clashes across the interface", fontsize=11)
    fig.tight_layout()
    out = os.path.join(figures, "fig5_clashes.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_coverage(data, figures):
    # how much of each energy component sits on the interface residues
    comps = ("elec", "vdw", "solv")
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.0))
    for ax, pair in zip(axes, ("AC", "AB")):
        res = data[pair][0]
        iface = res[res["interface"] == 1]
        x = np.arange(len(comps))
        total = [res[c].sum() for c in comps]
        on_iface = [iface[c].sum() for c in comps]
        ax.bar(
            x - 0.19,
            total,
            width=0.38,
            color="0.72",
            label="all residues",
        )
        ax.bar(
            x + 0.19,
            on_iface,
            width=0.38,
            color=[COMP_COLORS[c] for c in comps],
            label="interface residues",
        )
        # write the recovered percentage above each pair of bars
        for i, (t, o) in enumerate(zip(total, on_iface)):
            ax.annotate(
                f"{100 * o / t:.0f}%",
                (i, o),
                ha="center",
                va="bottom" if o >= 0 else "top",
                fontsize=8,
            )
        ax.set_xticks(x)
        ax.set_xticklabels(comps)
        ax.axhline(0, color="0.3", linewidth=0.8)
        ax.set_ylabel("energy (kcal/mol)")
        ax.set_title(PAIR_LABEL[pair], fontsize=10)
        ax.legend(frameon=False, fontsize=8)
        ax.grid(axis="y", alpha=0.25)
    fig.suptitle("Energy recovered by the 6.0 A distance-based interface", fontsize=11)
    fig.tight_layout()
    out = os.path.join(figures, "fig4_interface_coverage.png")
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_variants(figures, results):
    # known disease variants that sit on each interface
    import os.path
    made = []
    for pair in ("AC", "AB"):
        path = os.path.join(results, f"{pair}_variants.csv")
        if not os.path.exists(path):
            continue
        df = pd.read_csv(path)
        ok = df[df["reliable"] == 1].sort_values("ddG_vs_wt")
        if ok.empty:
            continue
        fig, ax = plt.subplots(figsize=(7, 0.32 * len(ok) + 2.2))
        colors = ["#c0392b" if v > 0 else "#7f8c8d" for v in ok["ddG_vs_wt"]]
        ax.barh(
            np.arange(len(ok)),
            ok["ddG_vs_wt"],
            color=colors,
        )
        ax.set_yticks(np.arange(len(ok)))
        ax.set_yticklabels(ok["variant"], fontsize=8.5)
        ax.axvline(0, color="0.3", linewidth=0.8)
        ax.set_xlabel("ddG against the wild type (kcal/mol)")
        ax.set_title(f"Known PKLR variants on the {PAIR_LABEL[pair]}\n"
                     f"{len(ok)} of {len(df)} could be modelled without steric overlap",
                     fontsize=10)
        ax.grid(axis="x", alpha=0.25)
        fig.tight_layout()
        out = os.path.join(figures, f"fig6_variants_{pair}.png")
        fig.savefig(out, dpi=200)
        plt.close(fig)
        made.append(out)
    return made


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", default="results")
    p.add_argument("--figures", default="figures")
    p.add_argument("--pairs", nargs="+", default=["AC", "AB"])
    args = p.parse_args()

    os.makedirs(args.figures, exist_ok=True)
    data = {pair: load(args.results, pair) for pair in args.pairs}

    written = []
    for pair in args.pairs:
        res, ala = data[pair]
        written.append(plot_interface_energy(res, pair, args.figures))
        written.append(plot_alascan(ala, pair, args.figures))
    written.append(plot_ala_vs_direct(data, args.figures))
    written.append(plot_coverage(data, args.figures))
    written.append(plot_clashes(data, args.figures))
    written.extend(plot_variants(args.figures, args.results))

    for w in written:
        print("wrote", w)


if __name__ == "__main__":
    main()
