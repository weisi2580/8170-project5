#!/usr/bin/env python3
"""Pull binder sequences out of RFD4-Proteina output, write the FASTA files AF3 needs.

RFD4-Proteina emits annotated mmCIF holding BOTH chains (new binder + PD-L1 target) with
generated residue identities, so no ProteinMPNN step is required -- this script is the bridge
from step 2 straight to step 4.

  in : designs/{de_novo,motif}/inference_samples/*_generated.cif
  out: designs/de_novo/dn01.fasta .. dn05.fasta
       designs/motif/ms01.fasta   .. ms05.fasta
       designs/candidate_map.tsv   (candidate ID <-> source file, so IDs are never silently
                                    reassigned; slide 7 commits to preserving the association)

The binder is identified as the chain that is NOT the target: the target is the 115 aa PD-L1
sequence in config/target.fasta. If a design has no second chain, or the binder sequence is
degenerate (all one residue, or shorter than MIN_LEN), it is recorded as FAILED and still gets
an ID -- failures are reported, not dropped.

stdlib only, by project convention. Run under SLURM, not on the login node.

Usage:
    python3 scripts/extract_sequences.py            # write FASTAs
    python3 scripts/extract_sequences.py --dry-run  # report only
"""
import argparse
import glob
import os
import sys

TARGET_FASTA = "config/target.fasta"
TARGET_ID = "PDL1_4ZQK_chainA"
MIN_LEN = 20
SETTINGS = [("de_novo", "dn"), ("motif", "ms")]

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}


def read_fasta(path):
    out, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line.upper().replace(" ", ""))
    if name:
        out[name] = "".join(buf)
    return out


def parse_cif_chains(path):
    """Return {chain_id: sequence} from an mmCIF _atom_site loop, stdlib only.

    Reads the loop header to find column positions rather than assuming the standard order,
    because the order is not guaranteed by the format.
    """
    cols, rows, in_loop = [], [], False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0])
                in_loop = True
                continue
            if in_loop:
                if s.startswith(("ATOM", "HETATM")):
                    rows.append(s.split())
                elif s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                    if rows:
                        break
                    in_loop = bool(cols)
    if not cols or not rows:
        return {}

    def idx(*names):
        for n in names:
            if n in cols:
                return cols.index(n)
        return None

    i_chain = idx("label_asym_id", "auth_asym_id")
    i_comp = idx("label_comp_id", "auth_comp_id")
    i_seq = idx("label_seq_id", "auth_seq_id")
    if None in (i_chain, i_comp, i_seq):
        return {}

    chains, seen = {}, set()
    for r in rows:
        if max(i_chain, i_comp, i_seq) >= len(r):
            continue
        ch, comp, rid = r[i_chain], r[i_comp].upper(), r[i_seq]
        key = (ch, rid)
        if key in seen:
            continue
        seen.add(key)
        chains.setdefault(ch, []).append(THREE_TO_ONE.get(comp, "X"))
    return {c: "".join(v) for c, v in chains.items()}


def classify(seq, target):
    """Why this binder sequence is unusable, or None if it is fine."""
    if not seq:
        return "empty chain"
    if seq == target:
        return "identical to target"
    if len(seq) < MIN_LEN:
        return f"too short ({len(seq)} aa < {MIN_LEN})"
    if len(set(seq)) == 1:
        return f"degenerate (all {seq[0]})"
    unknown = seq.count("X")
    if unknown > len(seq) * 0.1:
        return f"{unknown}/{len(seq)} unparsable residues"
    if len(set(seq)) <= 3:
        return f"near-degenerate (only {len(set(seq))} residue types)"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    target = read_fasta(TARGET_FASTA).get(TARGET_ID)
    if not target:
        sys.exit(f"{TARGET_ID} not found in {TARGET_FASTA}")
    print(f"target {TARGET_ID}: {len(target)} aa\n")

    rows, n_ok, n_fail = [], 0, 0
    for setting, prefix in SETTINGS:
        # RFD4 nests one directory per design:
        # inference_samples/<name>_<n>/<name>_<n>_generated.cif
        pattern = f"designs/{setting}/inference_samples/*/*_generated.cif"
        paths = sorted(glob.glob(pattern))
        print(f"=== {setting}: {len(paths)} design(s) from {pattern}")
        if not paths:
            print("    none yet -- run scripts/run_design.sh (step 2) first")
        for n, path in enumerate(paths, start=1):
            cid = f"{prefix}{n:02d}"
            chains = parse_cif_chains(path)
            # the binder is whichever chain is not the target
            cands = {c: s for c, s in chains.items() if s != target}
            if not cands:
                seq, chain = "", "-"
            else:
                # longest non-target chain; ties broken by chain id for determinism
                chain, seq = sorted(cands.items(), key=lambda kv: (-len(kv[1]), kv[0]))[0]
            why = classify(seq, target)
            status = "FAILED" if why else "ok"
            if why:
                n_fail += 1
            else:
                n_ok += 1
            print(f"    {cid}  chain {chain:>2}  {len(seq):>3} aa  {status}"
                  + (f"  [{why}]" if why else "")
                  + f"  <- {os.path.basename(path)}")
            if seq and not why:
                print(f"         {seq}")
            rows.append((cid, setting, os.path.basename(path), chain, len(seq), status,
                         why or "", seq))

            if not args.dry_run and not why:
                out = f"designs/{setting}/{cid}.fasta"
                with open(out, "w") as fh:
                    fh.write(f">{cid}\n")
                    for i in range(0, len(seq), 60):
                        fh.write(seq[i:i + 60] + "\n")
        print()

    if not rows:
        print("Nothing to do.")
        return 1

    if not args.dry_run:
        with open("designs/candidate_map.tsv", "w") as fh:
            fh.write("candidate_id\tsetting\tsource_cif\tbinder_chain\tlength_aa\t"
                     "status\tnote\tsequence\n")
            for r in rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
        print("wrote designs/candidate_map.tsv")

    print(f"\n{n_ok} usable, {n_fail} failed, {len(rows)} total")
    if n_fail:
        print("Failed candidates keep their IDs and stay in candidate_map.tsv "
              "-- report them, do not renumber the rest.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
