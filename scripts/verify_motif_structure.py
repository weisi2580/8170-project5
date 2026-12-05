#!/usr/bin/env python3
"""Structural verification of the retained motif -- in particular Glu84 (M3).

Why this exists
---------------
scripts/verify_motif.py verifies the motif by SEQUENCE: it searches each ms candidate for a
regex built from the native PD-1 segment. That is strong evidence for M2 (SNQTDK, 6 exact
residues) and M4 (11 exact inside a 15-mer), moderate for M1 (V.N.Y), and WORTHLESS for M3:
the pattern is a single 'E', which matches any glutamate anywhere in the sequence. So 20 of
the 21 retained contacts were verified and Glu84 was not. This script closes that gap.

It does not need to guess. RFD4-Proteina writes provenance into the generated mmCIF: every
atom carries

  _atom_site.annotation_src-coordinate-conditioned-region_1_atom   e.g. "B15"
  _atom_site.condition_CoordinateGroup_1_atom                      1 if coordinate-conditioned
  _atom_site.condition_sequence_1_residue                          native 3-letter code, or <M>

so the mapping binder residue <-> motif position is recorded by the tool, not inferred. The
labels are renumbered with a one-index gap between segments, so the distinct labels fall into
runs whose lengths must equal the segment lengths from design_inputs.json ([5, 6, 1, 15]);
that is asserted, and it is what pins label -> native auth residue unambiguously.

Four independent checks per candidate:

  1. provenance   -- 27 coordinate-conditioned binder residues, grouped as [5, 6, 1, 15],
                     each with the native residue identity. Reports the true binder position
                     of M3, which the sequence regex can get wrong.
  2. fit RMSD     -- superimpose the motif backbone of M1+M2+M4 ONLY (M3 held out) onto native
                     PD-1, then measure how far the M3 glutamate lands from native Glu84.
                     M3 is a prediction of this fit, never an input to it, so a small
                     deviation is real evidence and not circular.
  3. internal     -- superposition-free cross-check: distances from the M3 CA to every other
                     motif CA, native vs generated. Independent of any fitting choice.
  4. contact      -- does the M3 glutamate still touch PD-L1 (chain A) in the generated
                     complex, at the project's 4.5 A heavy-atom cutoff? Retaining the residue
                     is only meaningful if it retains the contact.

Numbering: native PD-1 is auth (M3 = Glu84). The CIF is label numbering (chain B = auth - 32)
but provenance labels are read, not computed, so the offset is never applied here.

stdlib only, no numpy: the rotation comes from Horn's quaternion method with power iteration.
Run under SLURM.

  in : config/design_inputs.json, designs/candidate_map.tsv,
       data/target/pd1_chainB.pdb, data/target/pdl1_chainA.pdb,
       designs/motif/inference_samples/*/*_generated.cif
  out: results/motif_m3_structural.txt
"""
import csv
import json
import math
import os
import sys

DESIGN_INPUTS = "config/design_inputs.json"
MAP = "designs/candidate_map.tsv"
NATIVE_PD1 = "data/target/pd1_chainB.pdb"
NATIVE_PDL1 = "data/target/pdl1_chainA.pdb"
CIF_DIR = "designs/motif/inference_samples"
OUT = "results/motif_m3_structural.txt"

CONTACT_CUTOFF = 4.5          # A, heavy atom -- fixed project-wide, see CLAUDE.md
BACKBONE = ("N", "CA", "C", "O")
BINDER_CHAIN = "B"
TARGET_CHAIN = "A"
# CLAUDE.md, "Numbering": for 4ZQK chain A, mmCIF label_seq_id = auth - 17. The generated CIF
# is in label numbering; the deck and config/interface.csv are in auth. Reported as auth.
CHAIN_A_LABEL_TO_AUTH = 17

# mmCIF _atom_site column indices, 0-based, for RFD4-Proteina's 60-column output.
# Asserted against the file's own header before use.
COLS = {
    "label_atom_id": 2, "label_comp_id": 4, "label_asym_id": 5, "label_seq_id": 7,
    "condition_sequence_1_residue": 19,
    "annotation_src-coordinate-conditioned-region_1_atom": 20,
    "condition_CoordinateGroup_1_atom": 25,
    "Cartn_x": 55, "Cartn_y": 56, "Cartn_z": 57,
}

AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
       "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
       "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


# ---------------------------------------------------------------- geometry

def centroid(pts):
    n = len(pts)
    return [sum(p[i] for p in pts) / n for i in range(3)]


def sub(a, b):
    return [a[i] - b[i] for i in range(3)]


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def matvec(m, v):
    return [sum(m[i][j] * v[j] for j in range(3)) for i in range(3)]


def kabsch(mob, ref):
    """Rotation+translation putting mob onto ref, by Horn's quaternion method.

    Returns (rot 3x3, t_mob centroid, t_ref centroid, rmsd over the fitted atoms).
    Apply to a point p as: matvec(rot, sub(p, t_mob)) + t_ref.
    """
    if len(mob) != len(ref) or len(mob) < 3:
        sys.exit(f"kabsch: bad input ({len(mob)} vs {len(ref)})")
    cm, cr = centroid(mob), centroid(ref)
    P = [sub(p, cm) for p in mob]
    Q = [sub(q, cr) for q in ref]

    # correlation matrix R[i][j] = sum_k P[k][i] * Q[k][j]
    R = [[sum(P[k][i] * Q[k][j] for k in range(len(P))) for j in range(3)] for i in range(3)]
    (Sxx, Sxy, Sxz), (Syx, Syy, Syz), (Szx, Szy, Szz) = R

    # Horn's symmetric 4x4; its top eigenvector is the optimal rotation quaternion
    N = [
        [Sxx + Syy + Szz, Syz - Szy,        Szx - Sxz,        Sxy - Syx],
        [Syz - Szy,       Sxx - Syy - Szz,  Sxy + Syx,        Szx + Sxz],
        [Szx - Sxz,       Sxy + Syx,       -Sxx + Syy - Szz,  Syz + Szy],
        [Sxy - Syx,       Szx + Sxz,        Syz + Szy,       -Sxx - Syy + Szz],
    ]
    # shift to make it positive definite so power iteration finds the LARGEST eigenvalue
    shift = 1.0 + max(abs(N[i][j]) for i in range(4) for j in range(4)) * 4.0
    M = [[N[i][j] + (shift if i == j else 0.0) for j in range(4)] for i in range(4)]

    v = [1.0, 0.1, 0.2, 0.3]
    lam = 0.0
    for _ in range(5000):
        w = [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
        nrm = math.sqrt(sum(x * x for x in w))
        if nrm == 0.0:
            break
        w = [x / nrm for x in w]
        if max(abs(w[i] - v[i]) for i in range(4)) < 1e-14:
            v = w
            break
        v = w
    lam = sum(v[i] * sum(N[i][j] * v[j] for j in range(4)) for i in range(4))

    q0, q1, q2, q3 = v
    rot = [
        [q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 - q0*q3),             2*(q1*q3 + q0*q2)],
        [2*(q1*q2 + q0*q3),             q0*q0 - q1*q1 + q2*q2 - q3*q3, 2*(q2*q3 - q0*q1)],
        [2*(q1*q3 - q0*q2),             2*(q2*q3 + q0*q1),             q0*q0 - q1*q1 - q2*q2 + q3*q3],
    ]
    sq = sum(sum(x * x for x in p) for p in P) + sum(sum(x * x for x in q) for q in Q)
    msd = max(0.0, (sq - 2.0 * lam) / len(P))
    return rot, cm, cr, math.sqrt(msd)


def apply_fit(p, fit):
    rot, cm, cr = fit[0], fit[1], fit[2]
    r = matvec(rot, sub(p, cm))
    return [r[i] + cr[i] for i in range(3)]


# ---------------------------------------------------------------- parsing

def parse_pdb(path, chain):
    """{resnum: {"name": resname, "atoms": {atom: (x,y,z)}}} for one chain, heavy atoms."""
    res = {}
    with open(path) as fh:
        for ln in fh:
            if not ln.startswith(("ATOM", "HETATM")):
                continue
            if ln[21] != chain:
                continue
            atom = ln[12:16].strip()
            if atom.startswith("H") or ln[76:78].strip() == "H":
                continue
            num = int(ln[22:26])
            r = res.setdefault(num, {"name": ln[17:20].strip(), "atoms": {}})
            r["atoms"][atom] = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
    return res


def cif_columns(path):
    """Read the _atom_site header and return {name: index}, so COLS is never trusted blindly."""
    idx, order = {}, 0
    with open(path) as fh:
        for ln in fh:
            s = ln.strip()
            if s.startswith("_atom_site."):
                idx[s[len("_atom_site."):]] = order
                order += 1
            elif order and (s.startswith("ATOM") or s.startswith("HETATM")):
                break
    return idx


def parse_cif(path):
    """Chain -> {label_seq_id: {name, atoms, src, coordgrp, seqcond}} for heavy atoms."""
    idx = cif_columns(path)
    for name, want in COLS.items():
        got = idx.get(name)
        if got is None:
            sys.exit(f"{path}: mmCIF has no _atom_site.{name}")
        if got != want:
            sys.exit(f"{path}: _atom_site.{name} is column {got}, expected {want} "
                     f"-- RFD4 output format changed, re-check COLS")
    ncol = len(idx)
    out = {}
    with open(path) as fh:
        for ln in fh:
            if not ln.startswith(("ATOM", "HETATM")):
                continue
            f = ln.split()
            if len(f) != ncol:
                sys.exit(f"{path}: atom line has {len(f)} fields, header declares {ncol}")
            atom = f[COLS["label_atom_id"]]
            if atom.startswith("H"):
                continue
            ch = f[COLS["label_asym_id"]]
            num = int(f[COLS["label_seq_id"]])
            r = out.setdefault(ch, {}).setdefault(num, {
                "name": f[COLS["label_comp_id"]], "atoms": {},
                "src": f[COLS["annotation_src-coordinate-conditioned-region_1_atom"]],
                "coordgrp": f[COLS["condition_CoordinateGroup_1_atom"]],
                "seqcond": f[COLS["condition_sequence_1_residue"]],
            })
            r["atoms"][atom] = (float(f[COLS["Cartn_x"]]), float(f[COLS["Cartn_y"]]),
                                float(f[COLS["Cartn_z"]]))
    return out


# ---------------------------------------------------------------- motif model

def native_motif(di):
    """Ordered retained residues: (segment, auth resnum, 1-letter, is_contact).

    Only the contact residues are held at native identity. The non-contact passengers sit
    inside the segments to keep each one contiguous and were deliberately left free for
    redesign (design_inputs.json, step3_sequence_note) -- which is also what removes the
    unpaired Cys123. Requiring native identity at those 6 positions would be wrong.
    """
    out = []
    for seg in di["segments"]:
        lo, hi = seg["range"]
        seq = seg["sequence"]
        if len(seq) != hi - lo + 1:
            sys.exit(f"{seg['name']}: sequence/range mismatch")
        contacts = set(seg["contact_residues"])
        passengers = set(seg.get("non_contact_passengers", []))
        if contacts & passengers or contacts | passengers != set(range(lo, hi + 1)):
            sys.exit(f"{seg['name']}: contact/passenger lists do not partition {lo}-{hi}")
        for off, aa in enumerate(seq):
            auth = lo + off
            out.append((seg["name"], auth, aa, auth in contacts))
    return out


def runs(labels):
    """Group numerically consecutive label indices into runs."""
    out, cur = [], []
    for n in labels:
        if cur and n != cur[-1] + 1:
            out.append(cur)
            cur = []
        cur.append(n)
    if cur:
        out.append(cur)
    return out


# ---------------------------------------------------------------- per candidate

def check(cid, cif_path, motif, seg_lengths, native_pd1, native_partner, say):
    st = parse_cif(cif_path)
    if BINDER_CHAIN not in st:
        sys.exit(f"{cif_path}: no chain {BINDER_CHAIN}")
    binder = st[BINDER_CHAIN]
    target = st.get(TARGET_CHAIN, {})

    # --- 1. provenance -------------------------------------------------
    cond = {num: r for num, r in binder.items() if r["src"] not in (".", "?")}
    if not cond:
        say(f"{cid}  FAIL  no coordinate-conditioned residues in the CIF")
        return False, None
    for num, r in cond.items():
        if r["coordgrp"] != "1":
            say(f"{cid}  WARNING  binder {num} has src {r['src']} but CoordinateGroup "
                f"{r['coordgrp']}")

    # labels look like "B15"; keep the numeric part, require one chain tag
    tags = {r["src"][0] for r in cond.values()}
    if len(tags) != 1:
        say(f"{cid}  FAIL  provenance labels span several sources: {sorted(tags)}")
        return False, None
    lab = {}
    for num, r in cond.items():
        lab[int(r["src"][1:])] = num
    labels = sorted(lab)
    got_runs = runs(labels)
    got_lengths = [len(x) for x in got_runs]

    say(f"{cid}  {len(binder)} aa binder, {len(cond)} coordinate-conditioned residues")
    if len(cond) != len(motif):
        say(f"    FAIL  expected {len(motif)} conditioned residues, found {len(cond)}")
        return False, None
    if got_lengths != seg_lengths:
        say(f"    FAIL  conditioned residues group as {got_lengths}, "
            f"design_inputs.json segments are {seg_lengths}")
        return False, None

    # label -> native, in order; both sequences are the 27 motif positions
    pairs = []            # (segment, auth, aa1, is_contact, label, binder_resnum)
    for (seg, auth, aa, is_contact), l in zip(motif, labels):
        pairs.append((seg, auth, aa, is_contact, l, lab[l]))

    # native identity is required at the 21 contacts only
    bad_id = [(seg, auth, aa, bnum, binder[bnum]["name"])
              for seg, auth, aa, is_c, _, bnum in pairs
              if is_c and binder[bnum]["name"] != AA3[aa]]
    if bad_id:
        for seg, auth, aa, bnum, got in bad_id:
            say(f"    FAIL  {seg} contact PD-1 {auth}{aa} -> binder {bnum} is {got}, "
                f"expected {AA3[aa]}")
        return False, None
    n_contact = sum(1 for p in pairs if p[3])
    say(f"    provenance: {got_lengths} grouping matches segments; all {n_contact} contact "
        f"residues at native identity, {len(pairs) - n_contact} passengers redesigned")

    # the passengers are expected to change -- report what they became, and confirm the
    # unpaired Cys123 is gone, which design_inputs.json gives as a reason for freeing them
    pas = [(seg, auth, aa, bnum, binder[bnum]["name"])
           for seg, auth, aa, is_c, _, bnum in pairs if not is_c]
    say("      passengers: " + ", ".join(
        f"{auth}{aa}->{got}@{bnum}" for _, auth, aa, bnum, got in pas))
    cys = [p for p in pas if p[2] == "C"]
    for seg, auth, aa, bnum, got in cys:
        say(f"      native Cys{auth} was redesigned to {got} at binder {bnum}"
            + ("" if got != "CYS" else "  -- WARNING: still a free cysteine"))

    m3 = [p for p in pairs if p[0] == "M3"]
    if len(m3) != 1:
        say(f"    FAIL  expected exactly one M3 residue, provenance gives {len(m3)}")
        return False, None
    _, m3_auth, m3_aa, _, m3_label, m3_bnum = m3[0]
    m3_res = binder[m3_bnum]
    say(f"    M3 = PD-1 auth {m3_auth}{m3_aa} -> provenance label {tags.pop()}{m3_label} "
        f"-> binder residue {m3_bnum} ({m3_res['name']}), "
        f"sequence condition {m3_res['seqcond']}")

    # --- 2. hold-out fit ----------------------------------------------
    mob, ref = [], []
    for seg, auth, aa, _, _, bnum in pairs:
        if seg == "M3":
            continue
        nat = native_pd1.get(auth)
        if nat is None:
            sys.exit(f"{NATIVE_PD1}: no residue {auth}")
        for at in BACKBONE:
            if at in binder[bnum]["atoms"] and at in nat["atoms"]:
                mob.append(binder[bnum]["atoms"][at])
                ref.append(nat["atoms"][at])
    fit = kabsch(mob, ref)
    # self-check: applying the transform must reproduce the eigenvalue RMSD. Catches a
    # transposed rotation, which would leave fit[3] correct but move M3 to nonsense.
    applied = math.sqrt(sum(dist(apply_fit(mob[i], fit), ref[i]) ** 2
                            for i in range(len(mob))) / len(mob))
    if abs(applied - fit[3]) > 1e-4:
        sys.exit(f"{cid}: kabsch self-check failed -- applied RMSD {applied:.6f} != "
                 f"eigenvalue RMSD {fit[3]:.6f}; the rotation convention is wrong")
    say(f"    hold-out fit: M1+M2+M4 backbone, {len(mob)} atoms, "
        f"RMSD {fit[3]:.2f} A (M3 excluded from the fit)")

    nat_m3 = native_pd1.get(m3_auth)
    shared = [at for at in nat_m3["atoms"] if at in m3_res["atoms"]]
    devs = {at: dist(apply_fit(m3_res["atoms"][at], fit), nat_m3["atoms"][at])
            for at in shared}
    m3_rmsd = math.sqrt(sum(d * d for d in devs.values()) / len(devs))
    ca_dev = devs.get("CA")
    say(f"    M3 deviation under that fit: CA {ca_dev:.2f} A, "
        f"all-atom RMSD {m3_rmsd:.2f} A over {len(devs)} shared heavy atoms")
    say("      per atom: " + ", ".join(f"{a} {devs[a]:.2f}"
                                       for a in sorted(devs, key=lambda x: devs[x])))

    # whole-motif fit, for context
    mob_all, ref_all = [], []
    for seg, auth, aa, _, _, bnum in pairs:
        nat = native_pd1[auth]
        for at in BACKBONE:
            if at in binder[bnum]["atoms"] and at in nat["atoms"]:
                mob_all.append(binder[bnum]["atoms"][at])
                ref_all.append(nat["atoms"][at])
    say(f"    whole-motif fit (all 27, for context): RMSD "
        f"{kabsch(mob_all, ref_all)[3]:.2f} A over {len(mob_all)} atoms")

    # --- 3. superposition-free internal distances ----------------------
    worst, worst_at = 0.0, None
    n_pairs = 0
    for seg, auth, aa, _, _, bnum in pairs:
        if seg == "M3":
            continue
        if "CA" not in binder[bnum]["atoms"] or "CA" not in native_pd1[auth]["atoms"]:
            continue
        d_gen = dist(m3_res["atoms"]["CA"], binder[bnum]["atoms"]["CA"])
        d_nat = dist(nat_m3["atoms"]["CA"], native_pd1[auth]["atoms"]["CA"])
        n_pairs += 1
        if abs(d_gen - d_nat) > worst:
            worst, worst_at = abs(d_gen - d_nat), (seg, auth)
    say(f"    internal check (no superposition): M3 CA to the other {n_pairs} motif CAs, "
        f"largest change {worst:.2f} A (at {worst_at[0]} {worst_at[1]})")

    # --- 4. does M3 still touch PD-L1? --------------------------------
    partner_auth, partner_same = None, None
    if target:
        best, best_res = None, None
        per_res = {}
        for tnum, tr in target.items():
            dmin = min(dist(ta, ma) for ta in tr["atoms"].values()
                       for ma in m3_res["atoms"].values())
            per_res[tnum] = (dmin, tr["name"])
            if best is None or dmin < best:
                best, best_res = dmin, (tnum, tr["name"])
        verdict = "contact" if best <= CONTACT_CUTOFF else "NO contact"
        say(f"    contact in the generated complex: M3 closest heavy atom to chain A is "
            f"{best:.2f} A, at PD-L1 auth {best_res[0] + CHAIN_A_LABEL_TO_AUTH} "
            f"{best_res[1]} (label {best_res[0]}) -> {verdict} at the "
            f"{CONTACT_CUTOFF} A cutoff")
        # ... but is it the SAME PD-L1 residue Glu84 touches in 4ZQK? RFD4 conditioned the
        # motif's internal geometry, not its pose against the target, so the proposed dock
        # is free to put the motif on a different patch. Saying "the contact is retained"
        # without this comparison would overclaim.
        partner_auth = best_res[0] + CHAIN_A_LABEL_TO_AUTH
        if native_partner is not None:
            npl = native_partner[0] - CHAIN_A_LABEL_TO_AUTH
            same = partner_same = best_res[0] == npl
            nd = per_res.get(npl)
            say(f"      native partner was PD-L1 auth {native_partner[0]} "
                f"{native_partner[1]} at {native_partner[2]:.2f} A; here that residue is "
                + (f"{nd[0]:.2f} A away" if nd else "absent")
                + ("  -- SAME partner" if same
                   else "  -- DIFFERENT partner, so RFD4's proposed pose is not the native "
                        "pose; AF3 decides the pose, this is only the proposal"))
    else:
        best = None
        say("    contact: chain A absent from this CIF, cannot check")

    return True, {"cid": cid, "m3_bnum": m3_bnum, "ca_dev": ca_dev, "m3_rmsd": m3_rmsd,
                  "fit_rmsd": fit[3], "internal": worst, "contact": best,
                  "partner_auth": partner_auth, "partner_same": partner_same}


# ---------------------------------------------------------------- main

def main():
    for p in (DESIGN_INPUTS, MAP, NATIVE_PD1):
        if not os.path.exists(p):
            sys.exit(f"{p} not found")
    di = json.load(open(DESIGN_INPUTS))["settings"]["motif_scaffolding"]
    motif = native_motif(di)
    seg_lengths = [s["length"] for s in di["segments"]]
    if len(motif) != di["retained_residue_count"]:
        sys.exit(f"motif has {len(motif)} residues, design_inputs.json says "
                 f"{di['retained_residue_count']}")

    native_pd1 = parse_pdb(NATIVE_PD1, "B")
    if not native_pd1:
        sys.exit(f"{NATIVE_PD1}: no atoms on chain B at PDB column 22. If this file predates "
                 f"the column fix in scripts/prepare_target.py, regenerate it.")
    native_pdl1 = parse_pdb(NATIVE_PDL1, "A") if os.path.exists(NATIVE_PDL1) else {}

    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    say("Structural verification of the retained motif, with Glu84 (M3) held out of the fit.")
    say("Companion to results/motif_verification.txt, which verifies 20 of 21 contacts by")
    say("sequence but cannot say anything about M3: its pattern is a single 'E'.")
    say()
    say(f"motif: {len(motif)} residues, segments "
        + ", ".join(f"{s['name']} auth {s['range'][0]}-{s['range'][1]} ({s['length']})"
                    for s in di["segments"]))
    say(f"M3 = PD-1 auth 84 Glu, the only single-residue segment.")
    say(f"heavy-atom contact cutoff {CONTACT_CUTOFF} A; fit on {'/'.join(BACKBONE)}")
    say()

    # native reference: which PD-L1 residue does Glu84 touch in 4ZQK, and how closely?
    # Needed to tell "M3 still touches PD-L1" from "M3 still touches the same place".
    native_partner = None
    if native_pdl1 and 84 in native_pd1:
        best, best_res = None, None
        for tnum, tr in native_pdl1.items():
            dmin = min(dist(ta, ma) for ta in tr["atoms"].values()
                       for ma in native_pd1[84]["atoms"].values())
            if best is None or dmin < best:
                best, best_res = dmin, (tnum, tr["name"])
        native_partner = (best_res[0], best_res[1], best)
        say(f"native reference (4ZQK): Glu84 closest heavy atom to PD-L1 chain A is "
            f"{best:.2f} A, at auth {best_res[0]} {best_res[1]} -- this is why M3 is in "
            f"the motif.")
        say()

    rows = list(csv.DictReader(open(MAP), delimiter="\t"))
    ms = [r for r in rows if r["setting"] == "motif" and r["status"] == "ok"]
    if not ms:
        sys.exit("no usable motif candidates in the map")

    ok_all, summaries = True, []
    for r in ms:
        stem = r["source_cif"].replace("_generated.cif", "")
        path = os.path.join(CIF_DIR, stem, r["source_cif"])
        if not os.path.exists(path):
            say(f"{r['candidate_id']}  FAIL  {path} not found")
            ok_all = False
            continue
        ok, summary = check(r["candidate_id"], path, motif, seg_lengths,
                            native_pd1, native_partner, say)
        ok_all &= ok
        if summary:
            summaries.append(summary)
        say()

    say("summary")
    say(f"  {'id':6} {'M3 at':>6} {'fit RMSD':>9} {'M3 CA dev':>10} {'M3 RMSD':>8} "
        f"{'internal':>9} {'contact':>8} {'partner':>9}")
    for s in summaries:
        c = f"{s['contact']:.2f}" if s["contact"] is not None else "n/a"
        pa = s["partner_auth"]
        pt = "n/a" if pa is None else f"{pa}{'=' if s['partner_same'] else '!='}nat"
        say(f"  {s['cid']:6} {s['m3_bnum']:>6} {s['fit_rmsd']:>9.2f} {s['ca_dev']:>10.2f} "
            f"{s['m3_rmsd']:>8.2f} {s['internal']:>9.2f} {c:>8} {pt:>9}")
    say()
    if ok_all and summaries:
        worst_ca = max(s["ca_dev"] for s in summaries)
        held = all(s["contact"] is not None and s["contact"] <= CONTACT_CUTOFF
                   for s in summaries)
        say(f"All {len(summaries)} ms candidates: the generated mmCIF's own provenance maps a "
            f"glutamate to PD-1 auth 84, and that glutamate sits within "
            f"{worst_ca:.2f} A (CA, worst case) of native Glu84 after a fit that excluded it.")
        say("M3 is therefore verified structurally, not by the single-letter sequence match.")
        if held:
            say(f"It is also within {CONTACT_CUTOFF} A of PD-L1 in every candidate, so the "
                f"retained residue sits at an interface in RFD4's proposed complex.")
        else:
            say(f"NOTE: at least one candidate places M3 beyond the {CONTACT_CUTOFF} A cutoff "
                f"from chain A -- the residue is retained but it touches nothing. Report that.")
        same_n = sum(1 for s in summaries if s["partner_same"])
        if same_n < len(summaries):
            say()
            say(f"IMPORTANT, do not overclaim: in {len(summaries) - same_n} of "
                f"{len(summaries)} candidates M3's closest PD-L1 residue is NOT the one "
                f"Glu84 touches in 4ZQK"
                + (f" (auth {native_partner[0]} {native_partner[1]})" if native_partner
                   else "")
                + ". RFD4 conditioned the motif's internal geometry, not its pose against")
            say("the target, so the proposed docking pose is its own prediction. What is "
                "verified here is that the motif residues were retained at native geometry")
            say("-- NOT that the candidates reproduce the native PD-1 binding pose. Whether "
                "a candidate reaches the Tyr56/Met115/Tyr123 surface is decided by AlphaFold 3")
            say("in step 5 (scripts/score.py), not by this file.")
        say()
        say("With this, all 21 retained PD-1 contacts are verified: 20 by sequence "
            "(motif_verification.txt) and Glu84 structurally here.")
    else:
        say("At least one candidate failed structural verification -- do not claim the full "
            "motif in the deck until this is resolved.")

    os.makedirs("results", exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
