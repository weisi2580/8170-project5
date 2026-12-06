#!/usr/bin/env python3
"""Build a SYNTHETIC AlphaFold-Server-shaped fixture, to debug scripts/score.py offline.

=============================== READ THIS FIRST ===============================
Everything this script writes is FAKE. The confidence numbers are generated from a
seeded RNG; they are not predictions of anything. Its only purpose is to exercise the
file-matching, JSON-key and geometry code paths in scripts/score.py so that the first
run against the real AlphaFold Server download is not also the first run of the parser.

Refuses to write inside predictions/, results/ or figures/, so fixture output can never
be mistaken for, or silently overwrite, real AF3 results. Score it with an --out-dir
outside results/ too.
===============================================================================

Shape reproduced, per the AlphaFold Server download:

  <out>/fold_p5_dn01_pdl1/
      fold_p5_dn01_pdl1_model_0.cif          ... _model_4.cif
      fold_p5_dn01_pdl1_summary_confidences_0.json   ... _4.json
      fold_p5_dn01_pdl1_full_data_0.json            ... _4.json
      fold_p5_dn01_pdl1_job_request.json
      terms_of_use.md

  summary_confidences_N.json: iptm, ptm, ranking_score, has_clash, fraction_disordered,
                              chain_iptm, chain_ptm, chain_pair_iptm, chain_pair_pae_min
  full_data_N.json          : atom_chain_ids, atom_plddts, token_chain_ids,
                              token_res_ids, pae

Coordinates are REAL, which is the point: BOTH chains come from the same RFD4 generated
complex, so the two are in one coordinate frame and actually touch. Chain A of the fixture is
the designed binder (chain B of the RFD4 file) and chain B is PD-L1 (chain A of the RFD4 file,
already numbered 1..115 in label numbering, which is exactly how AF3 numbers the bare 115 aa
sequence we submitted). So parse_atoms, split_chains and the Tyr56/Met115/Tyr123 contact gate
all run on a real two-chain interface. Only the confidences are invented.

Caveat: the pose is RFD4's proposal, NOT an AF3 prediction. Contact counts coming out of a
fixture run describe what the design tool proposed and must never be reported as results.

  usage: python3 -I scripts/make_af3_fixture.py --out <dir outside the repo>
"""
import argparse
import json
import os
import random
import sys

CAND_MAP = "designs/candidate_map.tsv"
TARGET_PDB = "data/target/pdl1_chainA.pdb"
DN_DIR = "designs/de_novo/inference_samples"
MS_DIR = "designs/motif/inference_samples"
TARGET_OFFSET = 17          # auth - 17 = the 1..115 numbering AF3 uses for the bare sequence
FORBIDDEN = ("predictions", "results", "figures")


def parse_generated_cif(path, chain="B"):
    """[(resnum, resname, atom, element, x, y, z)] for one chain of an RFD4 mmCIF."""
    cols, rows = [], []
    with open(path) as fh:
        for ln in fh:
            s = ln.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0])
            elif s.startswith(("ATOM", "HETATM")):
                rows.append(s.split())
    i = {c: n for n, c in enumerate(cols)}
    out = []
    for r in rows:
        if r[i["label_asym_id"]] != chain:
            continue
        out.append((int(r[i["label_seq_id"]]), r[i["label_comp_id"]],
                    r[i["label_atom_id"]], r[i["type_symbol"]],
                    float(r[i["Cartn_x"]]), float(r[i["Cartn_y"]]), float(r[i["Cartn_z"]])))
    return out


def parse_target_pdb(path):
    """Same tuple shape, renumbered to 1..115 as AF3 numbers a bare submitted sequence."""
    out = []
    with open(path) as fh:
        for ln in fh:
            if not ln.startswith("ATOM"):
                continue
            f = ln.split()
            out.append((int(f[5]) - TARGET_OFFSET, f[3], f[2], f[-1],
                        float(f[6]), float(f[7]), float(f[8])))
    return out


def write_cif(path, binder, target):
    """Minimal mmCIF with the _atom_site columns AF3 emits; chain A binder, chain B target."""
    hdr = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id",
           "label_comp_id", "label_asym_id", "label_entity_id", "label_seq_id",
           "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy",
           "B_iso_or_equiv", "auth_seq_id", "auth_asym_id", "pdbx_PDB_model_num"]
    with open(path, "w") as fh:
        fh.write("data_fixture\n#\nloop_\n")
        for c in hdr:
            fh.write(f"_atom_site.{c}\n")
        n = 0
        for ch, ent, atoms in (("A", "1", binder), ("B", "2", target)):
            for rn, comp, at, el, x, y, z in atoms:
                n += 1
                fh.write(f"ATOM {n} {el} {at} . {comp} {ch} {ent} {rn} ? "
                         f"{x:.3f} {y:.3f} {z:.3f} 1.00 50.00 {rn} {ch} 1\n")
        fh.write("#\n")


def residue_list(atoms):
    seen, out = set(), []
    for rn, *_ in atoms:
        if rn not in seen:
            seen.add(rn)
            out.append(rn)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="output dir, OUTSIDE the repo's real dirs")
    ap.add_argument("--models", type=int, default=5)
    ap.add_argument("--seed", type=int, default=20261206)
    a = ap.parse_args()

    real = os.path.realpath(a.out)
    for bad in FORBIDDEN:
        if real == os.path.realpath(bad) or real.startswith(os.path.realpath(bad) + os.sep):
            sys.exit(f"refusing to write a synthetic fixture into {bad}/ -- pick another dir")
    os.makedirs(real, exist_ok=True)
    rng = random.Random(a.seed)

    made = []
    with open(CAND_MAP) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            r = dict(zip(hdr, ln.rstrip("\n").split("\t")))
            if r.get("status") != "ok":
                continue
            cid = r["candidate_id"]
            base = DN_DIR if r["setting"] == "de_novo" else MS_DIR
            stem = r["source_cif"].replace("_generated.cif", "")
            cif_in = os.path.join(base, stem, r["source_cif"])
            binder = parse_generated_cif(cif_in, r["binder_chain"])
            if not binder:
                sys.exit(f"{cif_in}: no chain {r['binder_chain']}")
            b_res = residue_list(binder)
            # target from the SAME file, so both chains share one frame and the interface is
            # real. Taking it from data/target/pdl1_chainA.pdb instead puts the two chains in
            # different frames, and every contact test then trivially returns zero.
            target = parse_generated_cif(cif_in, "A")
            t_res = residue_list(target)
            if len(t_res) != 115:
                sys.exit(f"{cif_in}: chain A has {len(t_res)} residues, expected 115")

            job = f"fold_p5_{cid}_pdl1"
            d = os.path.join(real, job)
            os.makedirs(d, exist_ok=True)

            # invented confidences, ranked so model_0 is the best -- AF3 returns them ranked
            iptms = sorted((round(rng.uniform(0.18, 0.88), 2) for _ in range(a.models)),
                           reverse=True)
            for k in range(a.models):
                write_cif(os.path.join(d, f"{job}_model_{k}.cif"), binder, target)
                iptm = iptms[k]
                json.dump({
                    "iptm": iptm, "ptm": round(min(0.95, iptm + 0.06), 2),
                    "ranking_score": round(iptm * 0.9, 2),
                    "has_clash": 0.0, "fraction_disordered": round(rng.uniform(0, 0.3), 2),
                    "chain_iptm": [iptm, iptm], "chain_ptm": [iptm, iptm],
                    "chain_pair_iptm": [[1.0, iptm], [iptm, 1.0]],
                    "chain_pair_pae_min": [[0.6, round(30 - 28 * iptm, 2)],
                                           [round(30 - 28 * iptm, 2), 0.6]],
                    "_FIXTURE": "SYNTHETIC -- not a prediction",
                }, open(os.path.join(d, f"{job}_summary_confidences_{k}.json"), "w"), indent=1)

                tok = ["A"] * len(b_res) + ["B"] * len(t_res)
                base_pae = 30 - 28 * iptm
                pae = [[round(1.0 if ci == cj else max(0.5, rng.gauss(base_pae, 1.5)), 2)
                        for cj in tok] for ci in tok]
                json.dump({
                    "atom_chain_ids": ["A"] * len(binder) + ["B"] * len(target),
                    "atom_plddts": [round(rng.uniform(55, 95), 2) for _ in binder]
                                   + [round(rng.uniform(80, 97), 2) for _ in target],
                    "token_chain_ids": tok,
                    "token_res_ids": b_res + t_res,
                    "pae": pae,
                    "_FIXTURE": "SYNTHETIC -- not a prediction",
                }, open(os.path.join(d, f"{job}_full_data_{k}.json"), "w"))

            json.dump({"name": f"p5_{cid}_PDL1", "_FIXTURE": "SYNTHETIC"},
                      open(os.path.join(d, f"{job}_job_request.json"), "w"))
            open(os.path.join(d, "terms_of_use.md"), "w").write("fixture placeholder\n")
            made.append((cid, len(b_res), iptms[0]))

    print(f"SYNTHETIC fixture written to {real}")
    print(f"{len(made)} candidates x {a.models} models. Invented ipTM of model_0:")
    for cid, n, ip in made:
        print(f"  {cid}  binder {n} aa  ipTM {ip}  (FAKE)")
    print("\nNone of these numbers mean anything. Score it with, e.g.:")
    print(f"  python3 -I scripts/score.py --pred-dir {real} --out-dir {real}/_scored")
    return 0


if __name__ == "__main__":
    sys.exit(main())
