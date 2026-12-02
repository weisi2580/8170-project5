#!/usr/bin/env python3
"""Build one AlphaFold Server job file for all candidates, to upload in a single submission.

Each job is a two-chain complex: the designed binder + PD-L1 (4ZQK chain A).
Format matches the alphafoldserver dialect used in ../project1/af3_*/.

Usage:
    python3 scripts/make_af3_jobs.py                 # all candidates found
    python3 scripts/make_af3_jobs.py --dry-run       # validate without writing

Input : designs/de_novo/*.fasta, designs/motif/*.fasta   (one sequence per file,
        named dn01.fasta ... ms05.fasta -- the candidate ID is the stem)
Output: predictions/af3_jobs.json
"""
import argparse, glob, json, os, re, sys

TARGET_FASTA = "config/target.fasta"
TARGET_ID    = "PDL1_4ZQK_chainA"
SEED         = 1
OUT          = "predictions/af3_jobs.json"
VALID_AA     = set("ACDEFGHIKLMNPQRSTVWY")

def read_fasta(path):
    """Return {header_first_token: sequence}."""
    out, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name: out[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line.upper().replace(" ", ""))
    if name: out[name] = "".join(buf)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    target = read_fasta(TARGET_FASTA).get(TARGET_ID)
    if not target:
        sys.exit(f"{TARGET_ID} not found in {TARGET_FASTA}")
    print(f"target {TARGET_ID}: {len(target)} aa")

    paths = sorted(glob.glob("designs/de_novo/*.fasta")) + sorted(glob.glob("designs/motif/*.fasta"))
    if not paths:
        print("\nNo candidate FASTA files yet -- nothing to submit.")
        print("Expected designs/de_novo/dn01.fasta .. designs/motif/ms05.fasta,")
        print("written by the sequence-design step (step 3). Backbones come from step 2 (GPU).")
        return 1

    jobs, problems = [], []
    for p in paths:
        cid = os.path.splitext(os.path.basename(p))[0]
        if not re.fullmatch(r"(dn|ms)\d{2}", cid):
            problems.append(f"{p}: id '{cid}' is not dnNN or msNN"); continue
        recs = read_fasta(p)
        if len(recs) != 1:
            problems.append(f"{p}: expected 1 sequence, found {len(recs)}"); continue
        seq = next(iter(recs.values()))
        bad = sorted(set(seq) - VALID_AA)
        if bad:
            problems.append(f"{p}: non-standard residues {bad}"); continue
        if not 20 <= len(seq) <= 200:
            problems.append(f"{p}: length {len(seq)} outside the 20-200 aa range expected of a binder")
        jobs.append({
            "name": f"p5_{cid}_PDL1",
            "modelSeeds": [str(args.seed)],
            "sequences": [
                {"proteinChain": {"sequence": seq,    "count": 1}},
                {"proteinChain": {"sequence": target, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 3,
        })
        print(f"  {cid}: {len(seq)} aa binder + {len(target)} aa target")

    if problems:
        print("\nproblems:", *problems, sep="\n  ")
        if any("non-standard" in p or "not dnNN" in p or "expected 1" in p for p in problems):
            sys.exit("fix the above before submitting")

    if args.dry_run:
        print(f"\ndry run: {len(jobs)} jobs valid, nothing written")
        return 0

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        json.dump(jobs, fh, indent=1)
    print(f"\nwrote {OUT}: {len(jobs)} jobs, {os.path.getsize(OUT)/1024:.0f} KB")
    print("Upload that one file at alphafoldserver.com, then unpack the results into predictions/.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
