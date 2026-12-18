#!/usr/bin/env python3
"""ladder_figures.py: figures of the ladder extraction (ladder_xs.py), in the style of the paper figure
(NCQE_XS_analysis_v3/09_xs_money_plot.py: serif / Computer Modern maths, PRD single column 3.375 in, inward ticks).
No uncertainties are drawn (user, 2026-12-07); they are quoted in ladder.json and the write-up.

  ladder_xs{_paper}.{pdf,png}       extracted sigma per model (R0 base GENIE, R1 empirical GENIE = CV, R2 base NEUT =
                                    NEUT 6.1.4's default o16_deexcitation, R3 NEUT + NucDeEx), shift relative to R1
  ladder_cutflow{_paper}.{pdf,png}  surviving fraction of true FV nuNCQE after each selection stage, relative to R1
                                    (R1: genie_full_v1; R2/R3: compare_pooled_v1, same 135 runs as ladder.json;
                                    R0: base_cutflow.json)
Each figure gets a provenance sidecar and a <name>_values.json with the plotted numbers.

--labels paper (default, 2026-12-08): model names only, no R0-R3 (the user: rung labels are internal), files *_paper.
--labels rungs: the 2026-12-07 figures (ladder_v1/ladder_xs.*, ladder_cutflow.*), same labels and file names.
--palette magenta (default, 2026-12-08; user: purple is hard to see): R3 in magenta, files *_magenta.
--palette v1: R3 in purple, the file names above.
--figures xs|cutflow|both (default both): which figure to write.

Usage: ladder_figures.py --tag ladder_v1 [--labels paper|rungs] [--palette magenta|v1] [--figures xs|cutflow|both]
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/workspace/hep/common")
from hep_provenance import write_sidecar  # noqa: E402

PROJECT = Path(__file__).resolve().parents[1]
GENIE_FULL = PROJECT / "results/stage6_proto/genie_full_v1/genie_cutflow.json"
COMPARE = PROJECT / "results/stage6_proto/compare_pooled_v1/compare_cutflow.json"
# one look per rung, shared with ladder_money_plot.py (Base: the paper figure's open cyan diamond; CV: data black)
STYLE = {
    "R0": dict(marker="D", color="#00b5d8", filled=False),
    "R1": dict(marker="o", color="black", filled=True),
    "R2": dict(marker="s", color="#e69f00", filled=False),
    "R3": dict(marker="^", color="#8e44ad", filled=False),
}
# names: "paper" = the manuscript's terms ("base" = the generator's default model; base NEUT = NEUT 6.1.4's
# o16_deexcitation, the model of the T2K NCQE analysis); "rungs" = the 2026-12-07 labels (y ticks also get "Rn")
LABELS = {
    "paper": {"R0": "Base GENIE", "R1": "Empirical GENIE (CV)", "R2": "Base NEUT", "R3": "NEUT + NucDeEx"},
    "rungs": {"R0": "GENIE, base deexc.", "R1": "GENIE, empirical deexc. (CV)", "R2": "NEUT, built-in deexc.",
              "R3": "NEUT + NucDeEx"},
}
STEM = {"paper": "_paper", "rungs": ""}   # file-name suffix
PALETTE = {"v1": "#8e44ad", "magenta": "#ff00ff"}           # R3's colour; the money plot uses the same
PALETTE_STEM = {"v1": "", "magenta": "_magenta"}
STAGE_SHORT = ["prompt cluster", "no MRD/FMV/veto", "in spill", "single prompt", r"$q_b$, vertex, FV, $E$",
               r"$C_V$", "bunch window"]


def paper_style():
    mpl.rc("font", family="serif", size=8)
    mpl.rcParams["mathtext.fontset"] = "cm"


def ticks_in(ax):
    ax.tick_params(axis="both", which="both", direction="in", top=True, right=True)


def marker_kw(r, size=5.5):
    s = STYLE[r]
    return dict(marker=s["marker"], markersize=size, markeredgecolor=s["color"], markeredgewidth=1.2,
                markerfacecolor=s["color"] if s["filled"] else "white", linestyle="none")


def fig_ladder(L, out, names, stem):
    rungs = ["R0", "R1", "R2", "R3"]
    lab = LABELS[names]
    sig = {r: L["rungs"][r]["sigma"] for r in rungs}
    fig, ax = plt.subplots(figsize=(3.375, 1.9))
    ys = np.arange(len(rungs))[::-1]                   # R0 on top
    ax.axvline(sig["R1"], color="#b0b0b0", lw=0.8, ls="--", zorder=1)
    for y, r in zip(ys, rungs):
        ax.plot(sig[r], y, zorder=3, **marker_kw(r))
        shift = "" if r == "R1" else "  (" + f"{100 * (sig[r] / sig['R1'] - 1):+.0f}%".replace("-", "−") + ")"
        ax.annotate(f"{sig[r]:.2f}{shift}", (sig[r], y), xytext=(7, 0), textcoords="offset points",
                    va="center", ha="left", fontsize=7, zorder=4,      # white box: the R1 line must not cross the sign
                    bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none"))
    ax.set_yticks(ys)
    ax.set_yticklabels([f"R{r[1]}  {lab[r]}" if names == "rungs" else lab[r] for r in rungs])
    ax.set_ylim(-0.6, len(rungs) - 0.4)
    ax.set_xlim(2.0, 3.6)
    ax.set_xlabel(r"extracted $\langle\sigma_{\nu\text{NCQE}}\rangle$ [$10^{-38}\,\text{cm}^2$/oxygen]", fontsize=8)
    ax.tick_params(axis="y", which="both", length=0)
    ax.tick_params(axis="x", which="both", direction="in", top=True)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(0.5))
    ax.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%.1f"))
    ax.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.1))
    fig.tight_layout()
    outs = [out / f"ladder_xs{stem}.pdf", out / f"ladder_xs{stem}.png"]
    for o in outs:
        fig.savefig(o, dpi=300, bbox_inches="tight", pad_inches=0.03, facecolor="w")
    plt.close(fig)
    vals = {r: dict(sigma=sig[r], ratio_to_R1=sig[r] / sig["R1"], label=lab[r]) for r in rungs}
    return outs, vals


def fig_cutflow(L, base_cf, out, names, stem):
    G = json.loads(GENIE_FULL.read_text())
    CMP = json.loads(COMPARE.read_text())
    if CMP["runs"] != L["runs"]:
        raise SystemExit("compare_pooled_v1 runs differ from the ladder runs")
    g = np.array(G["sig"]["fraction"])
    ratio = {"R0": np.array(base_cf["sig"]["fraction"]) / g,
             "R2": np.array(CMP["neut"]["R2"]["sig"]["fraction"]) / g,
             "R3": np.array(CMP["neut"]["R3"]["sig"]["fraction"]) / g}
    # the last stage must be the extraction's efficiency ratio
    for r in ratio:
        e = L["rungs"][r]["eff_sig"] / L["rungs"]["R1"]["eff_sig"]
        if not np.isclose(ratio[r][-1], e, rtol=1e-9):
            raise SystemExit(f"{r}: final-stage ratio {ratio[r][-1]} differs from the extraction's {e}")
    fig, ax = plt.subplots(figsize=(3.375, 2.5))
    xs = np.arange(len(g))
    ax.axhline(1.0, color="black", lw=0.8, zorder=1)
    for r in ("R0", "R2", "R3"):
        s = STYLE[r]
        ax.plot(xs, ratio[r], color=s["color"], lw=1.0, zorder=2, label=LABELS[names][r],
                **{**marker_kw(r, 4.5), "linestyle": "-"})
    ax.set_xticks(xs)
    ax.set_xticklabels(STAGE_SHORT, rotation=35, ha="right", fontsize=7)
    ax.set_ylabel("surviving fraction / empirical GENIE", fontsize=8)
    ax.set_ylim(0.8, 1.5)
    ax.yaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.05))
    ticks_in(ax)
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.legend(frameon=False, fontsize=7, loc="upper left", handlelength=2.2)
    ax.text(0.98, 0.95, r"true FV $\nu$NCQE", transform=ax.transAxes, ha="right", va="top", fontsize=7)
    fig.tight_layout()
    outs = [out / f"ladder_cutflow{stem}.pdf", out / f"ladder_cutflow{stem}.png"]
    for o in outs:
        fig.savefig(o, dpi=300, bbox_inches="tight", pad_inches=0.03, facecolor="w")
    plt.close(fig)
    vals = dict(stages=G["stages"][:-1], R1_fraction=g.tolist(), ratio_to_R1={r: x.tolist() for r, x in ratio.items()},
                fractions=dict(R0=base_cf["sig"]["fraction"], R2=CMP["neut"]["R2"]["sig"]["fraction"],
                               R3=CMP["neut"]["R3"]["sig"]["fraction"]))
    return outs, vals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--root", type=Path, default=PROJECT / "results/stage6_ladder")
    ap.add_argument("--labels", choices=tuple(LABELS), default="paper")
    ap.add_argument("--palette", choices=tuple(PALETTE), default="magenta")
    ap.add_argument("--figures", choices=("xs", "cutflow", "both"), default="both")
    args = ap.parse_args()
    out = args.root / args.tag
    L = json.loads((out / "ladder.json").read_text())
    base_cf = json.loads((out / "base_cutflow.json").read_text())
    if not L["checks"]["all_exact_checks_pass"]:
        raise SystemExit("ladder.json: exact checks did not all pass")
    stem = STEM[args.labels] + PALETTE_STEM[args.palette]
    want = ("xs", "cutflow") if args.figures == "both" else (args.figures,)
    names = {"xs": f"ladder_xs{stem}", "cutflow": f"ladder_cutflow{stem}"}
    for w in want:
        if (out / f"{names[w]}.pdf").exists():
            raise SystemExit(f"{names[w]} already in {out}: never overwritten")
    STYLE["R3"]["color"] = PALETTE[args.palette]
    paper_style()
    jobs = []
    if "xs" in want:
        jobs.append((*fig_ladder(L, out, args.labels, stem), names["xs"], [out / "ladder.json"]))
    if "cutflow" in want:
        jobs.append((*fig_cutflow(L, base_cf, out, args.labels, stem), names["cutflow"],
                     [out / "ladder.json", out / "base_cutflow.json", GENIE_FULL, COMPARE]))
    for outs, vals, name, inputs in jobs:
        (out / f"{name}_values.json").write_text(json.dumps(vals, indent=1) + "\n")
        write_sidecar(outs + [out / f"{name}_values.json"], inputs=inputs,
                      params=dict(tag=args.tag, labels=args.labels, palette=args.palette,
                                  error_bars="none (user, 2026-12-07)"))
        print(f"wrote {[str(o) for o in outs]}")


if __name__ == "__main__":
    main()
