#!/usr/bin/env python3
"""Figures for the results deck (pipeline step 6), from results/scores.tsv.

  fig1_iptm.png          ipTM per candidate, grouped by setting, on-target vs off-target marked
  fig2_metrics.png       interface PAE vs binder pLDDT, point size = ipTM, labelled by ID
  fig3_hotspots.png      which of Tyr56 / Met115 / Tyr123 each candidate reaches

Deliberately plain: 10 candidates is a descriptive comparison, not a powered one, so the
figures show every individual point and never a bare group mean without the points behind it.
Failed candidates stay on the axis with their IDs -- slide 7 commits to reporting them.

Run under SLURM with the rfd4 venv (matplotlib lives there).
"""
import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SCORES = "results/scores.tsv"     # overridable with --scores / --outdir
OUTDIR = "figures"
HOTSPOTS = ["Tyr56", "Met115", "Tyr123"]
C_DN, C_MS = "#4878a8", "#c07a3e"      # de novo, motif
C_OFF = "#b0b0b0"


def load():
    if not os.path.exists(SCORES):
        sys.exit(f"{SCORES} not found -- run scripts/score.py first (step 5)")
    rows = []
    with open(SCORES) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            def num(k):
                try:
                    return float(r[k])
                except (TypeError, ValueError):
                    return None
            rows.append({
                "id": r["candidate"],
                "setting": "de novo" if r["candidate"].startswith("dn") else "motif",
                "status": r.get("status", ""),
                "iptm": num("iptm"),
                "pae": num("interface_pae"),
                "plddt": num("binder_plddt"),
                "on": str(r.get("on_target", "")).lower() == "true",
                "reached": [h for h in HOTSPOTS if h in (r.get("hotspot_detail") or "")
                            and not f"{h}:0@" in (r.get("hotspot_detail") or "")],
            })
    return sorted(rows, key=lambda d: d["id"])


def fig1(rows):
    fig, ax = plt.subplots(figsize=(8, 4.2))
    xs, labels, colors, edges = [], [], [], []
    for i, r in enumerate(rows):
        xs.append(i)
        labels.append(r["id"])
        base = C_DN if r["setting"] == "de novo" else C_MS
        colors.append(base if r["on"] else C_OFF)
        edges.append(base)
    vals = [r["iptm"] if r["iptm"] is not None else 0 for r in rows]
    ax.bar(xs, vals, color=colors, edgecolor=edges, linewidth=1.6)
    for i, r in enumerate(rows):
        if r["iptm"] is None:
            ax.text(i, 0.02, "no\nmodel", ha="center", va="bottom", fontsize=7, color="#777")
        else:
            ax.text(i, r["iptm"] + 0.015, f"{r['iptm']:.2f}", ha="center", fontsize=7.5)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("ipTM  (primary ranking score)")
    ax.set_ylim(0, max([v for v in vals] + [0.5]) * 1.2)
    ax.set_title("ipTM per candidate — filled = reaches the Tyr56/Met115/Tyr123 surface,\n"
                 "grey = off-target", fontsize=9.5, loc="left")
    handles = [plt.Rectangle((0, 0), 1, 1, color=C_DN),
               plt.Rectangle((0, 0), 1, 1, color=C_MS),
               plt.Rectangle((0, 0), 1, 1, color=C_OFF)]
    ax.legend(handles, ["de novo", "motif scaffolding", "off-target"],
              fontsize=8, frameon=False, ncol=3, loc="upper left",
              bbox_to_anchor=(0, -0.12))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    p = f"{OUTDIR}/fig1_iptm.png"
    fig.savefig(p, dpi=200, bbox_inches="tight")
    print("wrote", p)


def fig2(rows):
    fig, ax = plt.subplots(figsize=(6, 4.6))
    for r in rows:
        if r["pae"] is None or r["plddt"] is None:
            continue
        c = C_DN if r["setting"] == "de novo" else C_MS
        s = 40 + 320 * (r["iptm"] or 0)
        ax.scatter(r["pae"], r["plddt"], s=s, color=c, alpha=0.55 if r["on"] else 0.2,
                   edgecolor=c, linewidth=1.4, zorder=3)
        ax.annotate(r["id"], (r["pae"], r["plddt"]), fontsize=7.5,
                    xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("interface PAE  (lower better)")
    ax.set_ylabel("binder pLDDT  (higher better)")
    ax.set_title("Secondary metrics; point size = ipTM, faded = off-target",
                 fontsize=9.5, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=0.25, zorder=0)
    fig.tight_layout()
    p = f"{OUTDIR}/fig2_metrics.png"
    fig.savefig(p, dpi=200)
    print("wrote", p)


def fig3(rows):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for yi, r in enumerate(rows):
        c = C_DN if r["setting"] == "de novo" else C_MS
        for xi, h in enumerate(HOTSPOTS):
            hit = h in r["reached"]
            ax.scatter(xi, yi, s=150, marker="s",
                       color=c if hit else "white", edgecolor=c if hit else "#ccc",
                       linewidth=1.4)
    ax.set_xticks(range(len(HOTSPOTS)))
    ax.set_xticklabels(HOTSPOTS)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["id"] for r in rows], fontsize=8)
    ax.invert_yaxis()
    ax.set_title("Which hotspot residues each predicted binder contacts (4.5 Å)",
                 fontsize=9.5, loc="left")
    ax.set_xlim(-0.5, len(HOTSPOTS) - 0.5)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    p = f"{OUTDIR}/fig3_hotspots.png"
    fig.savefig(p, dpi=200)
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
    rows = load()
    print(f"{len(rows)} candidate(s) from {SCORES}")
    fig1(rows)
    fig2(rows)
    fig3(rows)
    print("\nScope reminder for the deck: these are predicted structures and model "
          "confidence, never affinity.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
