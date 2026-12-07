#!/usr/bin/env python3
"""Figures for the results deck (pipeline step 6), from results/scores.tsv.

  fig1_iptm.png       ipTM per candidate, grouped by setting, all 5 models shown as dashes,
                      with the native 4ZQK complex drawn as a reference line
  fig2_metrics.png    interface PAE vs binder pLDDT, point size = ipTM, native starred
  fig3_hotspots.png   min heavy-atom distance to each of Tyr56 / Met115 / Tyr123,
                      against the 4.5 A cutoff

Deliberately plain: 10 candidates is a descriptive comparison, not a powered one, so the
figures show every individual point and never a bare group mean without the points behind it.
Failed candidates stay on the axis with their IDs -- slide 7 commits to reporting them.

The native 4ZQK row (status "reference") is NOT a design. It is drawn as a reference line or a
starred point, never as a bar among the candidates, and never inside a group statistic.

Run under SLURM with the rfd4 venv (matplotlib lives there).
"""
import argparse
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SCORES = "results/scores.tsv"     # overridable with --scores / --outdir
OUTDIR = "figures"
HOTSPOTS = ["Tyr56", "Met115", "Tyr123"]
CUTOFF = 4.5
C_DN, C_MS = "#4878a8", "#c07a3e"      # de novo, motif
C_OFF = "#b0b0b0"
C_REF = "#555555"
FS = 11                                 # base font size; nothing smaller than this


def load():
    if not os.path.exists(SCORES):
        sys.exit(f"{SCORES} not found -- run scripts/score.py first (step 5)")
    rows, ref = [], None
    with open(SCORES) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            def num(k):
                try:
                    return float(r[k])
                except (TypeError, ValueError):
                    return None
            models = [float(v) for v in (r.get("iptm_models") or "").split(",") if v]
            dist = {}
            for h in HOTSPOTS:
                m = re.search(rf"{h}:(\d+)@([\d.]+|None)", r.get("hotspot_detail") or "")
                if m and m.group(2) != "None":
                    dist[h] = (int(m.group(1)), float(m.group(2)))
            d = {
                "id": r["candidate"],
                "setting": "de novo" if r["candidate"].startswith("dn") else "motif",
                "status": r.get("status", ""),
                "iptm": num("iptm"),
                "models": models,
                "pae": num("interface_pae"),
                "plddt": num("binder_plddt"),
                "on": str(r.get("on_target", "")).lower() == "true",
                "dist": dist,
            }
            if d["status"] == "reference":
                d["setting"] = "native"
                ref = d
            else:
                rows.append(d)
    return sorted(rows, key=lambda d: d["id"]), ref


def color(r):
    return C_DN if r["setting"] == "de novo" else C_MS


def fig1(rows, ref):
    fig, ax = plt.subplots(figsize=(10, 5))
    xs = list(range(len(rows)))
    vals = [r["iptm"] if r["iptm"] is not None else 0 for r in rows]
    ax.bar(xs, vals, color=[color(r) if r["on"] else C_OFF for r in rows],
           edgecolor=[color(r) for r in rows], linewidth=1.6, width=0.62, zorder=2)
    for i, r in enumerate(rows):
        for v in r["models"]:
            ax.plot(i, v, marker="_", ms=14, mew=1.6, color="#2b2b2b", zorder=4)
    for i, r in enumerate(rows):
        if r["iptm"] is not None:
            ax.text(i, r["iptm"] + 0.025, f"{r['iptm']:.2f}", ha="center", fontsize=FS)
    if ref and ref["iptm"] is not None:
        ax.axhline(ref["iptm"], color=C_REF, ls="--", lw=1.4, zorder=1)
        # left side: the tall bars sit on the right, so a right-aligned label collides
        ax.text(-0.35, ref["iptm"] + 0.022,
                f"native 4ZQK complex  {ref['iptm']:.2f}", ha="left",
                fontsize=FS, color=C_REF)
    ax.set_xticks(xs)
    ax.set_xticklabels([r["id"] for r in rows], fontsize=FS)
    ax.set_ylabel("ipTM", fontsize=FS + 1)
    ax.set_ylim(0, 1.05)
    ax.tick_params(labelsize=FS)
    ax.set_title("ipTM per candidate - bar = top-ranked model, dashes = all 5 models",
                 fontsize=FS + 2, loc="left")
    handles = [plt.Rectangle((0, 0), 1, 1, color=C_DN),
               plt.Rectangle((0, 0), 1, 1, color=C_MS)]
    ax.legend(handles, ["de novo", "motif scaffolding"], fontsize=FS, frameon=False,
              ncol=2, loc="upper left", bbox_to_anchor=(0, -0.10))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    p = f"{OUTDIR}/fig1_iptm.png"
    fig.savefig(p, dpi=200, bbox_inches="tight")
    print("wrote", p)


def fig2(rows, ref):
    """Two ranked dot panels, not a scatter.

    On a PAE-vs-pLDDT scatter the eight good candidates pile into one corner with their
    labels on top of each other, while the two weak ones sit far away and stretch the axes.
    Ranking the candidates down the y axis and giving each metric its own panel keeps every
    label legible at slide size, which matters more here than showing the correlation.
    """
    order = sorted(rows, key=lambda r: (r["iptm"] is None, -(r["iptm"] or 0)))
    ys = list(range(len(order)))[::-1]
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), sharey=True)

    for ax, key, label, refval, better in (
            (axes[0], "pae", "interface PAE", ref["pae"] if ref else None, "lower is better"),
            (axes[1], "plddt", "binder pLDDT", ref["plddt"] if ref else None,
             "higher is better")):
        for y, r in zip(ys, order):
            v = r[key]
            if v is None:
                continue
            ax.plot([0 if key == "pae" else 40, v], [y, y], color="#dddddd", lw=2, zorder=1)
            ax.scatter(v, y, s=150, color=color(r), edgecolor="white", linewidth=1.3,
                       zorder=3)
            ax.annotate(f"{v:.1f}", (v, y), textcoords="offset points", xytext=(11, -4),
                        fontsize=FS, color="#333333")
        if refval is not None:
            ax.axvline(refval, color=C_REF, ls="--", lw=1.4, zorder=2)
            ax.text(refval, len(order) - 0.35, " native", color=C_REF, fontsize=FS,
                    ha="left", va="top")
        ax.set_xlabel(f"{label}  ({better})", fontsize=FS + 1)
        ax.tick_params(labelsize=FS)
        ax.spines[["top", "right"]].set_visible(False)
        ax.margins(x=0.16)

    axes[0].set_yticks(ys)
    axes[0].set_yticklabels([r["id"] for r in order], fontsize=FS + 1)
    axes[0].set_ylim(-0.8, len(order) - 0.2)
    fig.suptitle("Secondary metrics, candidates ordered by ipTM (best at top)",
                 fontsize=FS + 2, x=0.01, ha="left")
    handles = [plt.Line2D([], [], marker="o", ls="", color=C_DN, ms=10),
               plt.Line2D([], [], marker="o", ls="", color=C_MS, ms=10)]
    fig.legend(handles, ["de novo", "motif scaffolding"], fontsize=FS, frameon=False,
               ncol=2, loc="lower left", bbox_to_anchor=(0.01, -0.02))
    fig.tight_layout(rect=[0, 0.04, 1, 0.95])
    p = f"{OUTDIR}/fig2_metrics.png"
    fig.savefig(p, dpi=200, bbox_inches="tight")
    print("wrote", p)


def fig3(rows, ref):
    """Min heavy-atom distance to each hotspot. A filled yes/no grid would be all-yes and
    say nothing; the distances show how each candidate sits against the 4.5 A cutoff."""
    fig, ax = plt.subplots(figsize=(9.5, 5.2))
    marks = ["o", "s", "^"]
    for k, h in enumerate(HOTSPOTS):
        for i, r in enumerate(rows):
            d = r["dist"].get(h)
            if d:
                ax.scatter(i, d[1], marker=marks[k], s=95, color=color(r),
                           alpha=0.85, edgecolor="white", linewidth=1.1, zorder=3)
    ax.axhline(CUTOFF, color="#c0392b", ls="--", lw=1.5, zorder=1)
    ax.text(len(rows) - 0.4, CUTOFF + 0.08, f"{CUTOFF} A contact cutoff", ha="right",
            fontsize=FS, color="#c0392b")
    if ref:
        for k, h in enumerate(HOTSPOTS):
            d = ref["dist"].get(h)
            if d:
                ax.scatter(len(rows) + 0.4, d[1], marker=marks[k], s=95, color=C_REF,
                           edgecolor="white", linewidth=1.1, zorder=3)
    ax.set_xticks(list(range(len(rows))) + [len(rows) + 0.4])
    ax.set_xticklabels([r["id"] for r in rows] + ["native"], fontsize=FS)
    ax.set_ylabel("min heavy-atom distance (A)", fontsize=FS + 1)
    ax.tick_params(labelsize=FS)
    ax.set_title("Distance from each predicted binder to the three hotspot residues",
                 fontsize=FS + 2, loc="left")
    handles = [plt.Line2D([], [], marker=marks[k], ls="", color="#555", ms=9)
               for k in range(3)]
    ax.legend(handles, HOTSPOTS, fontsize=FS, frameon=False, ncol=3,
              loc="upper left", bbox_to_anchor=(0, -0.10))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    p = f"{OUTDIR}/fig3_hotspots.png"
    fig.savefig(p, dpi=200, bbox_inches="tight")
    print("wrote", p)


def main():
    global SCORES, OUTDIR
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", default=SCORES)
    ap.add_argument("--outdir", default=OUTDIR,
                    help="where the PNGs go. Point --scores and --outdir elsewhere when "
                         "testing against a synthetic fixture, so a dry run cannot be "
                         "mistaken for real figures.")
    a = ap.parse_args()
    SCORES, OUTDIR = a.scores, a.outdir
    os.makedirs(OUTDIR, exist_ok=True)
    rows, ref = load()
    print(f"{len(rows)} candidate(s) from {SCORES}"
          + (f", plus the native reference ipTM {ref['iptm']}" if ref else ""))
    fig1(rows, ref)
    fig2(rows, ref)
    fig3(rows, ref)
    print("\nScope reminder for the deck: these are predicted structures and model "
          "confidence, never affinity.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
