#!/usr/bin/env python3
"""Parse 4ZQK, split chains, and compute the PD-1 / PD-L1 interface from coordinates.

No external deps: reads mmCIF _atom_site records directly.
Outputs: data/target/pdl1_chainA.pdb, data/target/pd1_chainB.pdb,
         config/interface.csv, config/target.fasta
"""
import csv, math, os, sys
from collections import OrderedDict, defaultdict

CIF = "data/raw/4zqk.cif"
CUTOFF = 4.5  # heavy-atom contact distance, Angstrom

THREE2ONE = {
 'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
 'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
 'THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}

def parse_atom_site(path):
    """Yield dicts for each _atom_site row of the first model."""
    cols, rows, in_loop, header = [], [], False, False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1]); in_loop = True; header = True; continue
            if header and (s.startswith("ATOM") or s.startswith("HETATM")):
                header = False
            if in_loop and not header:
                if s.startswith("#") or s == "":
                    if rows: break
                    continue
                if not (s.startswith("ATOM") or s.startswith("HETATM")): break
                f = s.split()
                if len(f) != len(cols): continue
                rows.append(dict(zip(cols, f)))
    return rows

rows = parse_atom_site(CIF)
if not rows:
    sys.exit("could not parse _atom_site from " + CIF)

model1 = {r.get("pdbx_PDB_model_num", "1") for r in rows}
first_model = sorted(model1)[0]

atoms = []          # (chain, resseq, resname, atomname, x, y, z)
seqs  = defaultdict(OrderedDict)
for r in rows:
    if r.get("pdbx_PDB_model_num", "1") != first_model: continue
    if r["group_PDB"] == "HETATM" and r["label_comp_id"] != "MSE": continue
    if r.get("label_alt_id", ".") not in (".", "A"): continue
    ch   = r["auth_asym_id"]
    comp = r["label_comp_id"]
    if comp not in THREE2ONE: continue      # drop waters/ligands
    try: num = int(r["auth_seq_id"])
    except ValueError: continue
    el = r.get("type_symbol", "C")
    if el == "H": continue
    x, y, z = float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])
    atoms.append((ch, num, comp, r["label_atom_id"], x, y, z))
    seqs[ch][num] = THREE2ONE[comp]

chains = sorted(seqs)
print("chains found:", {c: f"{len(seqs[c])} residues, {min(seqs[c])}-{max(seqs[c])}" for c in chains})

# ---- interface between chain A and chain B --------------------------------
A = [a for a in atoms if a[0] == "A"]
B = [a for a in atoms if a[0] == "B"]
print(f"chain A atoms: {len(A)}, chain B atoms: {len(B)}")

contacts = defaultdict(list)   # (chain, resnum, resname) -> [(partner res, dist)]
c2 = CUTOFF * CUTOFF
for ch1, n1, r1, an1, x1, y1, z1 in A:
    for ch2, n2, r2, an2, x2, y2, z2 in B:
        dx, dy, dz = x1-x2, y1-y2, z1-z2
        d2 = dx*dx + dy*dy + dz*dz
        if d2 <= c2:
            d = math.sqrt(d2)
            contacts[("A", n1, r1)].append((f"{r2}{n2}", d))
            contacts[("B", n2, r2)].append((f"{r1}{n1}", d))

os.makedirs("data/target", exist_ok=True)
with open("config/interface.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["chain", "protein", "resnum", "resname", "one_letter",
                "n_contact_atom_pairs", "min_dist_A", "partners"])
    for (ch, num, rn) in sorted(contacts, key=lambda k: (k[0], k[1])):
        lst = contacts[(ch, num, rn)]
        partners = sorted({p for p, _ in lst})
        w.writerow([ch, "PD-L1" if ch == "A" else "PD-1", num, rn, THREE2ONE[rn],
                    len(lst), f"{min(d for _, d in lst):.2f}", ";".join(partners)])

for ch, name in (("A", "PD-L1"), ("B", "PD-1")):
    res = sorted({(k[1], k[2]) for k in contacts if k[0] == ch})
    print(f"\n{name} (chain {ch}) interface residues, {len(res)} total:")
    print("  " + ", ".join(f"{THREE2ONE[rn]}{num}" for num, rn in res))

# ---- write per-chain PDB + fasta -----------------------------------------
def write_pdb(chain, path):
    n = 0
    with open(path, "w") as fh:
        for i, (ch, num, comp, an, x, y, z) in enumerate(
                [a for a in atoms if a[0] == chain], start=1):
            el = an[0] if an[0] in "CNOS" else "C"
            # PDB fixed columns: 13-16 atom name, 17 altLoc, 18-20 resName, 21 blank,
            # 22 chainID, 23-26 resSeq. The blank after the 4-char atom name is altLoc and
            # must be there -- without it resName lands in 17-19 and every field through
            # resSeq is one column early, so a strict column parser reads a blank chain.
            fh.write(f"ATOM  {i:5d} {an:<4s} {comp:>3s} {ch}{num:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}\n")
            n = i
        fh.write("TER\nEND\n")
    return n

for ch, fn in (("A", "data/target/pdl1_chainA.pdb"), ("B", "data/target/pd1_chainB.pdb")):
    print(f"wrote {fn}: {write_pdb(ch, fn)} atoms")

with open("config/target.fasta", "w") as fh:
    for ch, name in (("A", "PDL1_4ZQK_chainA"), ("B", "PD1_4ZQK_chainB")):
        nums = sorted(seqs[ch])
        seq = "".join(seqs[ch][n] for n in nums)
        fh.write(f">{name} residues {nums[0]}-{nums[-1]} len={len(seq)}\n")
        for i in range(0, len(seq), 60): fh.write(seq[i:i+60] + "\n")
        print(f"{name}: {len(seq)} aa, numbering {nums[0]}-{nums[-1]}")
