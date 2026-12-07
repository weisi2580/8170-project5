#!/usr/bin/env python3
"""Score AlphaFold Server predictions for all candidates (pipeline step 5).

Metrics, per slide 8:
  ipTM            primary ranking score            (higher better)
  interface PAE   cross-chain PAE, binder<->target (lower  better)
  binder pLDDT    mean pLDDT over binder atoms     (higher better)
plus the slide 9 gate: does the predicted binder actually reach the
Tyr56 / Met115 / Tyr123 surface?

NUMBERING TRAP: the AF3 job gives PD-L1 as a bare 115 aa sequence, so AlphaFold numbers it
1..115 while this project's auth numbering is 18..132. Offset is the same -17 as the mmCIF
label numbering, so the three hotspots are residues 39 / 98 / 106 in AF3 output. Using 56 /
115 / 123 here would silently score the wrong residues.

Contact cutoff is 4.5 A heavy-atom, the same value fixed before the design runs.

Reports the top-ranked model, with the best of the 5 returned models in parentheses where it
differs (project 4 convention).

  in : predictions/<anything>/  containing, per candidate, AlphaFold Server output:
         *model_0.cif (or *model.cif), *summary_confidences_0.json, *full_data_0.json
  out: results/scores.tsv, results/scores_summary.txt

stdlib only. Run under SLURM, not on the login node.
"""
import argparse
import glob
import json
import math
import os
import re
import sys
from collections import defaultdict

CUTOFF = 4.5
HOTSPOTS_AF3 = (39, 98, 106)       # auth Tyr56 / Met115 / Tyr123 minus 17
HOTSPOT_LABELS = {39: "Tyr56", 98: "Met115", 106: "Tyr123"}
TARGET_LEN = 115
OUT_TSV = "scores.tsv"            # written inside --out-dir
OUT_TXT = "scores_summary.txt"


# ---------- mmCIF ----------

def parse_atoms(path):
    """[(chain, resnum, resname, atom, x, y, z)] heavy atoms only, stdlib only."""
    cols, out, in_loop = [], [], False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0])
                in_loop = True
                continue
            if in_loop and s.startswith(("ATOM", "HETATM")):
                out.append(s.split())
            elif in_loop and out and (s.startswith("#") or s.startswith("loop_")):
                break
    if not cols or not out:
        return []

    def idx(*names):
        for n in names:
            if n in cols:
                return cols.index(n)
        return None

    i_ch = idx("label_asym_id", "auth_asym_id")
    i_rn = idx("label_seq_id", "auth_seq_id")
    i_cm = idx("label_comp_id", "auth_comp_id")
    i_at = idx("label_atom_id", "auth_atom_id")
    i_el = idx("type_symbol")
    i_x, i_y, i_z = idx("Cartn_x"), idx("Cartn_y"), idx("Cartn_z")
    if None in (i_ch, i_rn, i_at, i_x, i_y, i_z):
        return []

    atoms = []
    for r in out:
        if max(i_ch, i_rn, i_at, i_x, i_y, i_z) >= len(r):
            continue
        if i_el is not None and i_el < len(r) and r[i_el].upper() == "H":
            continue
        try:
            rn = int(r[i_rn])
            xyz = (float(r[i_x]), float(r[i_y]), float(r[i_z]))
        except ValueError:
            continue
        comp = r[i_cm] if i_cm is not None and i_cm < len(r) else "UNK"
        atoms.append((r[i_ch], rn, comp, r[i_at].strip('"'), *xyz))
    return atoms


def split_chains(atoms):
    """Identify which chain is the 115 aa target and which is the binder."""
    per = defaultdict(set)
    for ch, rn, *_ in atoms:
        per[ch].add(rn)
    sizes = {c: len(v) for c, v in per.items()}
    if len(sizes) < 2:
        return None, None, sizes
    # the target is the chain closest to 115 residues; the binder is the other
    target = min(sizes, key=lambda c: (abs(sizes[c] - TARGET_LEN), c))
    others = [c for c in sizes if c != target]
    binder = max(others, key=lambda c: sizes[c])
    return binder, target, sizes


def hotspot_contacts(atoms, binder, target):
    """{hotspot_resnum: (n_pairs, min_dist)} for binder atoms within CUTOFF."""
    b = [a for a in atoms if a[0] == binder]
    t = [a for a in atoms if a[0] == target and a[1] in HOTSPOTS_AF3]
    res = {h: [0, math.inf] for h in HOTSPOTS_AF3}
    c2 = CUTOFF * CUTOFF
    for _, rn, _, _, tx, ty, tz in t:
        for _, _, _, _, bx, by, bz in b:
            d2 = (tx - bx) ** 2 + (ty - by) ** 2 + (tz - bz) ** 2
            if d2 <= c2:
                res[rn][0] += 1
                d = math.sqrt(d2)
                if d < res[rn][1]:
                    res[rn][1] = d
    return {h: (n, (None if d == math.inf else round(d, 2))) for h, (n, d) in res.items()}


# ---------- AF3 json ----------

def chain_order(summary):
    """Best-effort chain index order; AF3 lists chains alphabetically."""
    n = len(summary.get("chain_iptm", []) or [])
    return list(range(n))


def interface_pae(full, binder_tokens, target_tokens):
    """Mean cross-chain PAE over binder<->target token pairs, both directions."""
    pae = full.get("pae")
    if not pae or not binder_tokens or not target_tokens:
        return None
    vals = []
    n = len(pae)
    for i in binder_tokens:
        if i >= n:
            continue
        row = pae[i]
        for j in target_tokens:
            if j < len(row):
                vals.append(row[j])
    for i in target_tokens:
        if i >= n:
            continue
        row = pae[i]
        for j in binder_tokens:
            if j < len(row):
                vals.append(row[j])
    return round(sum(vals) / len(vals), 2) if vals else None


def token_indices(full, binder_chain, target_chain):
    ids = full.get("token_chain_ids") or full.get("atom_chain_ids") or []
    b = [i for i, c in enumerate(ids) if c == binder_chain]
    t = [i for i, c in enumerate(ids) if c == target_chain]
    return b, t


def binder_plddt(full, binder_chain):
    pl = full.get("atom_plddts")
    ids = full.get("atom_chain_ids")
    if pl and ids and len(pl) == len(ids):
        vals = [p for p, c in zip(pl, ids) if c == binder_chain]
        return round(sum(vals) / len(vals), 2) if vals else None
    # fall back to per-token plddt if that is what the file carries
    pl = full.get("plddt") or pl
    ids = full.get("token_chain_ids")
    if pl and ids and len(pl) == len(ids):
        vals = [p for p, c in zip(pl, ids) if c == binder_chain]
        return round(sum(vals) / len(vals), 2) if vals else None
    return None


# ---------- per-model scoring ----------

def find_models(cand_dir):
    """[(rank, cif, summary_json, full_json)] sorted by rank, rank 0 = top-ranked."""
    cifs = sorted(glob.glob(os.path.join(cand_dir, "**", "*model*.cif"), recursive=True))
    out = []
    for cif in cifs:
        m = re.search(r"model[_-]?(\d+)", os.path.basename(cif))
        rank = int(m.group(1)) if m else 0
        base = os.path.dirname(cif)
        suf = f"_{rank}" if m else ""
        def pick(kind):
            for pat in (f"*{kind}{suf}.json", f"*{kind}*.json"):
                hits = sorted(glob.glob(os.path.join(base, pat)))
                if hits:
                    if suf:
                        exact = [h for h in hits if h.endswith(f"{kind}{suf}.json")]
                        if exact:
                            return exact[0]
                    return hits[0]
            return None
        out.append((rank, cif, pick("summary_confidences"), pick("full_data")))
    return sorted(out, key=lambda r: r[0])


def score_model(cif, summary_path, full_path):
    atoms = parse_atoms(cif)
    binder, target, sizes = split_chains(atoms)
    rec = {"binder_chain": binder, "target_chain": target, "chain_sizes": sizes,
           "binder_len": sizes.get(binder) if binder else None}
    if binder is None:
        rec["note"] = "single chain in model -- no interface"
        return rec

    summary = json.load(open(summary_path)) if summary_path and os.path.exists(summary_path) else {}
    full = json.load(open(full_path)) if full_path and os.path.exists(full_path) else {}

    rec["iptm"] = summary.get("iptm")
    rec["ptm"] = summary.get("ptm")
    rec["ranking_score"] = summary.get("ranking_score")
    rec["has_clash"] = summary.get("has_clash")

    # chain_pair_pae_min is the cheapest interface-PAE proxy when full_data is absent
    cpp = summary.get("chain_pair_pae_min")
    if cpp and len(cpp) >= 2:
        try:
            rec["chain_pair_pae_min"] = round(min(cpp[0][1], cpp[1][0]), 2)
        except (IndexError, TypeError):
            pass

    bt, tt = token_indices(full, binder, target)
    rec["interface_pae"] = interface_pae(full, bt, tt)
    if rec["interface_pae"] is None:
        rec["interface_pae"] = rec.get("chain_pair_pae_min")
    rec["binder_plddt"] = binder_plddt(full, binder)

    hc = hotspot_contacts(atoms, binder, target)
    reached = [HOTSPOT_LABELS[h] for h in HOTSPOTS_AF3 if hc[h][0] > 0]
    rec["hotspots_reached"] = reached
    rec["n_hotspots"] = len(reached)
    rec["hotspot_detail"] = "; ".join(
        f"{HOTSPOT_LABELS[h]}:{hc[h][0]}@{hc[h][1]}" for h in HOTSPOTS_AF3)
    rec["on_target"] = len(reached) > 0
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pred-dir", default="predictions")
    ap.add_argument("--reference", default=None,
                    help="directory holding the AF3 run of the NATIVE 4ZQK PD-1/PD-L1 "
                         "complex. Scored as an anchor, never as a design: it is reported "
                         "separately and left out of every de novo / motif statistic. It is "
                         "also a self-test -- if native PD-1 does not contact "
                         "Tyr56/Met115/Tyr123, the hotspot numbering is wrong.")
    ap.add_argument("--out-dir", default="results",
                    help="where scores.tsv / scores_summary.txt go. Point this somewhere "
                         "else when testing against a synthetic fixture, so a dry run can "
                         "never be mistaken for real results.")
    args = ap.parse_args()
    out_tsv = os.path.join(args.out_dir, OUT_TSV)
    out_txt = os.path.join(args.out_dir, OUT_TXT)

    # The AlphaFold Server unpacks each job as e.g. "fold_p5_dn01_pdl1". \b does NOT match
    # between "_" and "d" -- underscore is a word character -- so a \b-anchored pattern finds
    # nothing in the real download. Treat "_" as a separator explicitly.
    ID_RE = re.compile(r"(?:^|[^A-Za-z0-9])(dn|ms)(\d{2})(?![0-9])", re.I)
    cands = {}
    for p in sorted(glob.glob(os.path.join(args.pred_dir, "*"))):
        if not os.path.isdir(p):
            continue
        m = ID_RE.search(os.path.basename(p))
        if not m:
            continue
        cid = f"{m.group(1).lower()}{m.group(2)}"
        if cid in cands:
            print(f"ERROR: both {os.path.basename(cands[cid])} and {os.path.basename(p)} "
                  f"claim candidate {cid}. Candidate IDs must stay unique -- fix the "
                  f"unpacked folder names and rerun.")
            return 1
        cands[cid] = p
    if not cands:
        print(f"No candidate directories under {args.pred_dir}/ matching dnNN / msNN.")
        print("Unpack the AlphaFold Server download there, one folder per candidate.")
        return 1

    os.makedirs(args.out_dir, exist_ok=True)
    rows, lines = [], []
    for cid in sorted(cands):
        models = find_models(cands[cid])
        if not models:
            print(f"{cid}: no *model*.cif found -- FAILED/missing")
            rows.append({"candidate": cid, "status": "missing", "note": "no model cif"})
            continue
        scored = []
        for rank, cif, sj, fj in models:
            r = score_model(cif, sj, fj)
            r.update({"candidate": cid, "rank": rank, "cif": os.path.basename(cif)})
            scored.append(r)
        top = next((s for s in scored if s["rank"] == 0), scored[0])
        best = max(scored, key=lambda s: (s.get("iptm") or -1))
        top["status"] = "ok"
        top["n_models"] = len(scored)
        top["best_iptm_of_models"] = best.get("iptm")
        top["best_rank"] = best["rank"]
        # the spread across the 5 returned models is this job's own noise estimate -- the
        # only principled way to say whether a gap between two candidates is meaningful
        ipts = [s.get("iptm") for s in sorted(scored, key=lambda s: s["rank"])]
        top["iptm_models"] = ",".join("" if v is None else str(v) for v in ipts)
        known = [v for v in ipts if v is not None]
        top["iptm_spread"] = round(max(known) - min(known), 3) if known else None
        rows.append(top)

        ip = top.get("iptm")
        extra = ""
        if best.get("iptm") is not None and ip is not None and abs(best["iptm"] - ip) > 1e-9:
            extra = f" (best of {len(scored)}: {best['iptm']})"
        lines.append(
            f"{cid}  ipTM {ip}{extra}  ifacePAE {top.get('interface_pae')}  "
            f"binder pLDDT {top.get('binder_plddt')}  "
            f"{'ON-TARGET' if top.get('on_target') else 'OFF-TARGET'} "
            f"[{top.get('n_hotspots', 0)}/3: {', '.join(top.get('hotspots_reached') or []) or 'none'}]"
        )
        print(lines[-1])
        print(f"      binder chain {top.get('binder_chain')} ({top.get('binder_len')} aa), "
              f"contacts {top.get('hotspot_detail')}")

    ref = None
    if args.reference:
        models = find_models(args.reference)
        if not models:
            print(f"reference: no *model*.cif under {args.reference} -- skipped")
        else:
            scored = [dict(score_model(c, sj, fj), rank=rk)
                      for rk, c, sj, fj in models]
            ref = next((s for s in scored if s["rank"] == 0), scored[0])
            ref["candidate"] = "native_4zqk"
            ref["status"] = "reference"
            ref["n_models"] = len(scored)
            best = max(scored, key=lambda s: (s.get("iptm") or -1))
            ref["best_iptm_of_models"] = best.get("iptm")
            ref["best_rank"] = best["rank"]
            ref["cif"] = os.path.basename(models[0][1])
            rows.append(ref)
            print()
            print(f"REFERENCE native 4ZQK PD-1/PD-L1  ipTM {ref.get('iptm')}  "
                  f"ifacePAE {ref.get('interface_pae')}  "
                  f"PD-1 pLDDT {ref.get('binder_plddt')}  "
                  f"[{ref.get('n_hotspots', 0)}/3: "
                  f"{', '.join(ref.get('hotspots_reached') or []) or 'none'}]")
            print(f"      contacts {ref.get('hotspot_detail')}")
            if ref.get("n_hotspots", 0) < 3:
                print("      WARNING: native PD-1 should contact all three hotspots. "
                      "Fewer means the hotspot numbering or chain assignment is wrong.")

    cols = ["candidate", "status", "rank", "n_models", "iptm", "best_iptm_of_models",
            "best_rank", "iptm_models", "iptm_spread",
            "interface_pae", "binder_plddt", "ptm", "ranking_score",
            "has_clash", "on_target", "n_hotspots", "binder_chain", "binder_len",
            "hotspot_detail", "cif", "note"]
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(
                "" if r.get(c) is None else
                (",".join(r[c]) if isinstance(r.get(c), list) else str(r.get(c)))
                for c in cols) + "\n")

    ok = [r for r in rows if r.get("status") == "ok"]
    on = [r for r in ok if r.get("on_target")]
    with open(out_txt, "w") as fh:
        fh.write("Slide 9 order: on-target gate first, then rank survivors by ipTM,\n")
        fh.write("break close scores with interface PAE and binder pLDDT.\n")
        fh.write(f"Hotspot cutoff {CUTOFF} A heavy-atom; AF3 numbering "
                 f"{HOTSPOTS_AF3} = auth Tyr56/Met115/Tyr123.\n\n")
        for ln in lines:
            fh.write(ln + "\n")
        fh.write(f"\n{len(ok)} scored, {len(on)} on-target.\n")
        if ref:
            fh.write(f"\nANCHOR, not a design -- AlphaFold 3 on the native 4ZQK "
                     f"PD-1/PD-L1 complex:\n")
            fh.write(f"  ipTM {ref.get('iptm')}  interface PAE "
                     f"{ref.get('interface_pae')}  PD-1 pLDDT "
                     f"{ref.get('binder_plddt')}  "
                     f"{ref.get('n_hotspots', 0)}/3 hotspots\n")
            fh.write("  This is what AF3 says about a complex that is known to exist, so "
                     "it is the ceiling to read candidate scores against.\n")
        for s in ("dn", "ms"):
            g = [r for r in on if r["candidate"].startswith(s)]
            if g:
                vals = [r["iptm"] for r in g if r.get("iptm") is not None]
                if vals:
                    fh.write(f"{s}: {len(g)} on-target, ipTM "
                             f"mean {sum(vals)/len(vals):.3f}, max {max(vals):.3f}\n")
        fh.write("\nFive per setting makes this descriptive, not powered. "
                 "These are predicted structures and model confidence, never affinity.\n")

    print(f"\nwrote {out_tsv} and {out_txt}")
    print(f"{len(ok)} scored, {len(on)} on-target")
    return 0


if __name__ == "__main__":
    sys.exit(main())
