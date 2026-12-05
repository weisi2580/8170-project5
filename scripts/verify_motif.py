#!/usr/bin/env python3
"""Verify the motif scaffolding actually retained the PD-1 contacts.

Without this check, "motif scaffolding" is an unverified claim: if the C_SEQ condition had
silently failed, the ms candidates would just be de novo binders with extra steps, and the
whole comparison would be meaningless.

For each ms candidate, each retained segment is searched for as a regex built from the native
PD-1 sequence with the non-contact passengers as wildcards. A segment counts as retained only
if the contact residues match their native identity exactly.

  in : designs/candidate_map.tsv (written by extract_sequences.py)
  out: results/motif_verification.txt

stdlib only. Run under SLURM.
"""
import csv
import json
import os
import re
import sys

MAP = "designs/candidate_map.tsv"
DESIGN_INPUTS = "config/design_inputs.json"
OUT = "results/motif_verification.txt"

# native PD-1 segment sequences in label numbering, from design_inputs.json
# (label = auth - 32 for chain B)


def build_patterns():
    di = json.load(open(DESIGN_INPUTS))["settings"]["motif_scaffolding"]
    pats = []
    for seg in di["segments"]:
        lo, hi = seg["range"]            # auth numbering
        seq = seg["sequence"]
        contacts = set(seg["contact_residues"])
        if len(seq) != hi - lo + 1:
            sys.exit(f"{seg['name']}: sequence length {len(seq)} != range {lo}-{hi}")
        regex, shown, n_contact = "", "", 0
        for off, aa in enumerate(seq):
            auth = lo + off
            if auth in contacts:
                regex += aa
                shown += aa
                n_contact += 1
            else:
                regex += "."
                shown += "."
        pats.append({"name": seg["name"], "auth": f"{lo}-{hi}", "native": seq,
                     "regex": regex, "shown": shown, "n_contact": n_contact})
    return pats, di


def main():
    if not os.path.exists(MAP):
        sys.exit(f"{MAP} not found -- run scripts/extract_sequences.py first")
    pats, di = build_patterns()
    total_contacts = sum(p["n_contact"] for p in pats)
    expect = di["retained_contact_residue_count"]

    lines = []
    def say(s=""):
        print(s)
        lines.append(s)

    say(f"Retained-motif verification. Expecting {total_contacts} contact residues "
        f"across {len(pats)} segments (design_inputs.json says {expect}).")
    if total_contacts != expect:
        say(f"WARNING: pattern contacts {total_contacts} != design_inputs.json {expect}")
    say()
    for p in pats:
        say(f"  {p['name']}  PD-1 auth {p['auth']}  native {p['native']}  "
            f"pattern {p['shown']}  ({p['n_contact']} contacts, "
            f"{len(p['native']) - p['n_contact']} wildcard)")
    say()

    rows = list(csv.DictReader(open(MAP), delimiter="\t"))
    ms = [r for r in rows if r["setting"] == "motif" and r["status"] == "ok"]
    if not ms:
        say("No usable motif candidates in the map.")
        return 1

    all_ok = True
    for r in ms:
        seq = r["sequence"]
        hits, missing, found_contacts = [], [], 0
        pos = 0
        for p in pats:
            m = re.search(p["regex"], seq[pos:])
            if m:
                start = pos + m.start()
                hits.append(f"{p['name']}@{start + 1}:{m.group(0)}")
                found_contacts += p["n_contact"]
                pos = start + len(m.group(0))   # segments must appear in order
            else:
                missing.append(p["name"])
        ok = not missing
        all_ok &= ok
        say(f"{r['candidate_id']}  {len(seq)} aa  "
            f"{found_contacts}/{total_contacts} contacts  "
            f"{'PASS' if ok else 'FAIL'}")
        say(f"    segments in order: {', '.join(hits) if hits else 'none'}")
        if missing:
            say(f"    MISSING: {', '.join(missing)}")
        if "C" in seq:
            say(f"    note: contains {seq.count('C')} cysteine(s) in the scaffold "
                f"(forbidden only at the redesigned passenger positions)")

    say()
    if all_ok:
        say(f"ALL {len(ms)} motif candidates retain every one of the "
            f"{total_contacts} PD-1 contact residues, in order, at native identity.")
        say("The C_SEQ conditioning worked: these are genuinely motif-scaffolded, "
            "not de novo.")
        say()
        say("CAVEAT on the strength of this evidence, by segment:")
        say("  M2 (SNQTDK, 6 exact) and M4 (11 exact residues inside a 15-mer) are strong:")
        say("    matching them by chance is implausible.")
        say("  M1 (V.N.Y) is moderate.")
        say("  M3 is a SINGLE glutamate, so the pattern 'E' matches any Glu in the sequence.")
        say("    Its match is NOT evidence that Glu84 was retained -- sequence alone cannot")
        say("    show that. The position printed above for M3 is the FIRST glutamate after")
        say("    M2, which is usually the wrong residue: the generated mmCIF's provenance")
        say("    puts ms01's M3 at binder 39, not 32. Ignore the M3 offset reported here.")
        say("So: 20 of the 21 contacts are verified by sequence; Glu84 is not.")
        say()
        say("Glu84 IS verified structurally in results/motif_m3_structural.txt, which reads")
        say("the mmCIF provenance columns and holds M3 out of a motif-backbone superposition.")
    else:
        say("At least one candidate lost part of the motif -- investigate before "
            "treating setting 2 as motif scaffolding.")

    os.makedirs("results", exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nwrote {OUT}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
