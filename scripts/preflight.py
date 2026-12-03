#!/usr/bin/env python3
"""Pre-flight check for the RFD4 specs, so a typo fails here and not after a GPU allocation.

Checks, for config/rfd4_de_novo.yaml and config/rfd4_motif.yaml:
  1. the file is valid YAML with exactly one design key
  2. the `input` path exists
  3. every preserved contig token names a chain/residue range that REALLY EXISTS in the input
     CIF, in label_seq_id numbering (the numbering RFD4 uses)
  4. every res_id inside a sel('...') exists too, and hotspot residues are the expected
     Tyr/Met/Tyr -- this is the check that would have caught auth-vs-label confusion
  5. the motif spec's retained residue count matches config/design_inputs.json

stdlib + pyyaml (pyyaml ships with the rfd4 venv). Run under SLURM.
"""
import glob
import json
import os
import re
import sys

try:
    import yaml
except ImportError:
    sys.exit("pyyaml not available -- run this inside the rfd4 venv")

CIF = "data/raw/4zqk.cif"
EXPECT_HOTSPOT = {39: "TYR", 98: "MET", 106: "TYR"}   # label numbering, chain A


def load_cif_residues(path):
    """{chain: {label_seq_id: comp_id}} from the _atom_site loop."""
    cols, res, in_loop = [], {}, False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0])
                in_loop = True
                continue
            if in_loop and s.startswith(("ATOM", "HETATM")):
                r = s.split()
                try:
                    ch = r[cols.index("label_asym_id")]
                    rid = r[cols.index("label_seq_id")]
                    comp = r[cols.index("label_comp_id")]
                except (ValueError, IndexError):
                    continue
                if rid == ".":
                    continue
                res.setdefault(ch, {})[int(rid)] = comp
            elif in_loop and res and s.startswith("#"):
                break
    return res


def preserved_tokens(contig):
    """[(chain, lo, hi)] for preserved segments; expandable tokens are skipped."""
    out = []
    for tok in [t.strip() for t in contig.split(",")]:
        if not tok or tok == "/0":
            continue
        m = re.fullmatch(r"([A-Za-z]+)(\d+)-(\d+)", tok)
        if m:
            out.append((m.group(1), int(m.group(2)), int(m.group(3))))
            continue
        m = re.fullmatch(r"([A-Za-z]+)(\d+)", tok)
        if m:
            out.append((m.group(1), int(m.group(2)), int(m.group(2))))
            continue
        if re.fullmatch(r"[A-Za-z0-9_]*:?\d+(-\d+)?[PRD]?", tok):
            continue   # expandable, named or not
        out.append(("?", tok, tok))   # unparsable -> reported
    return out


def sel_residues(text):
    """[(chain, [res_ids])] from every sel('chain/.../[ids]') in a spec."""
    found = []
    for m in re.finditer(r"sel\('([^']+)'\)", text):
        parts = m.group(1).split("/")
        if len(parts) < 3:
            continue
        chain, rid = parts[0], parts[2]
        if rid.strip() == "*":
            continue
        ids = []
        for piece in re.findall(r"\d+(?:-\d+)?", rid):
            if "-" in piece:
                a, b = piece.split("-")
                ids.extend(range(int(a), int(b) + 1))
            else:
                ids.append(int(piece))
        if ids:
            found.append((chain, ids))
    return found


def main():
    if not os.path.exists(CIF):
        sys.exit(f"missing {CIF} -- curl -o {CIF} https://files.rcsb.org/download/4ZQK.cif")
    res = load_cif_residues(CIF)
    print(f"{CIF}: " + ", ".join(f"chain {c} {len(v)} res "
                                 f"({min(v)}-{max(v)})" for c, v in sorted(res.items())))

    problems = []
    for spec in sorted(glob.glob("config/rfd4_*.yaml")):
        print(f"\n=== {spec}")
        raw = open(spec).read()
        try:
            doc = yaml.safe_load(raw)
        except yaml.YAMLError as e:
            problems.append(f"{spec}: invalid YAML: {e}")
            print(f"    INVALID YAML: {e}")
            continue
        keys = [k for k in doc if k != "global_args"]
        print(f"    design keys: {keys}")
        if len(keys) != 1:
            problems.append(f"{spec}: expected exactly 1 design key, got {keys}")
        body = doc[keys[0]]

        inp = body.get("input")
        print(f"    input: {inp}  {'OK' if inp and os.path.exists(inp) else 'MISSING'}")
        if not inp or not os.path.exists(inp):
            problems.append(f"{spec}: input not found: {inp}")

        contig = body.get("contig", "")
        print(f"    contig: {contig}")
        per_chain = {}
        for chain, lo, hi in preserved_tokens(contig):
            if chain == "?":
                problems.append(f"{spec}: unparsable contig token '{lo}'")
                print(f"      token '{lo}': UNPARSABLE")
                continue
            have = res.get(chain, {})
            missing = [r for r in range(lo, hi + 1) if r not in have]
            per_chain[chain] = per_chain.get(chain, 0) + (hi - lo + 1)
            tag = "OK" if not missing else f"MISSING {missing}"
            print(f"      preserved {chain}{lo}-{hi} ({hi-lo+1} res): {tag}")
            if missing:
                problems.append(f"{spec}: {chain}{lo}-{hi} missing residues {missing}")
        print("    preserved per chain: "
              + ", ".join(f"{c}={n}" for c, n in sorted(per_chain.items()))
              + f"  (total {sum(per_chain.values())})")

        for chain, ids in sel_residues(raw):
            have = res.get(chain, {})
            missing = [r for r in ids if r not in have]
            if missing:
                problems.append(f"{spec}: sel chain {chain} missing res {missing}")
                print(f"      sel {chain}: MISSING {missing}")

        conds = body.get("conditions", {}) or {}
        print(f"    conditions: {sorted(conds)}")
        hot = conds.get("C_HOT", {})
        for ids in hot.values() if isinstance(hot, dict) else []:
            for entry in ids:
                for chain, rids in sel_residues(str(entry)):
                    for r in rids:
                        got = res.get(chain, {}).get(r)
                        exp = EXPECT_HOTSPOT.get(r)
                        ok = (exp is None) or (got == exp)
                        print(f"      hotspot {chain}{r} = {got}"
                              + ("" if ok else f"  EXPECTED {exp}  <-- WRONG NUMBERING?"))
                        if not ok:
                            problems.append(
                                f"{spec}: hotspot {chain}{r} is {got}, expected {exp}")
            if "motif" in spec:
                pass

        if "motif" in spec and os.path.exists("config/design_inputs.json"):
            # Compare only the MOTIF SOURCE chain. The target chain is a preserved segment too,
            # but it is not a "retained PD-1 residue" -- counting it gave a false 142 vs 27.
            di = json.load(open("config/design_inputs.json"))["settings"]["motif_scaffolding"]
            want = di["retained_residue_count"]
            src = di["motif_source"]["chain"]
            got = per_chain.get(src, 0)
            if got != want:
                problems.append(f"{spec}: retains {got} residues from chain {src} but "
                                f"design_inputs.json says {want}")
                print(f"    MISMATCH: chain {src} {got} preserved vs "
                      f"design_inputs.json {want}")
            else:
                print(f"    retained count from chain {src} matches "
                      f"design_inputs.json: {want}")

    print("\n" + "=" * 60)
    if problems:
        print(f"{len(problems)} PROBLEM(S):")
        for p in problems:
            print("  -", p)
        return 1
    print("all checks passed -- specs are safe to run")
    return 0


if __name__ == "__main__":
    sys.exit(main())
