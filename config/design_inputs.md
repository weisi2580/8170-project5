# Design inputs for step 2 (backbone generation)

Machine-readable twin: `config/design_inputs.json`.

**The motif is not chosen here — it is computed.** The plan fixes the rule (`docs/plan.md`,
slides 6 and 10): *"The contacts define the motif; the distance cutoff is fixed before the
runs."* The cutoff is 4.5 Å heavy-atom, fixed in `config/interface.csv` before any design run.
So the retained motif is **every PD-1 residue that contacts PD-L1 at 4.5 Å** — all 21 of them,
with none selected or dropped by judgment. Auth numbering of 4ZQK throughout.

## Target (both settings)

PD-L1, chain A of 4ZQK, auth 18–132, 115 aa, `data/target/pdl1_chainA.pdb`.

## Hotspots (both settings)

`[A56, A115, A123]` — Tyr56, Met115, Tyr123 on PD-L1.

Same three residues in both settings, by design: they are the aim point handed to the design
tool *and* the success criterion in scoring ("did the candidate reach the intended surface?").
Hotspots sit on the target, so giving them to the de novo runs does not make those runs less
de novo (CLAUDE.md decision 4).

## Setting 1 — de novo

| | |
|---|---|
| candidates | 5, IDs `dn01`–`dn05` |
| retained contacts | none |
| binder length | 60–95 aa, sampled |
| contig | `A18-132/0 60-95` |
| hotspots | `[A56,A115,A123]` |

60–95 aa matches the setting-2 length window, so the two settings produce comparably sized
binders and the comparison is not confounded by length.

## Setting 2 — motif scaffolding

**Retained: 27 residues from PD-1 in 4 segments, containing all 21 interface contacts.**
That is the number the results deck needs; the plan only said "selected PD-1 contacts".

| segment | chain B range | len | sequence | contact residues | passengers |
|---|---|---|---|---|---|
| M1 | 64–68 | 5 | `VLNWY` | 64, 66, 68 | 65, 67 |
| M2 | 73–78 | 6 | `SNQTDK` | 73–78 (all) | — |
| M3 | 84–84 | 1 | `E` | 84 | — |
| M4 | 122–136 | 15 | `LCGAISLAPKAQIKE` | 122, 124, 126, 127, 128, 130, 131, 132, 133, 134, 136 | 123, 125, 129, 135 |

21 contacts + 6 passengers = 27. Contig:

```
A18-132/0 0-10/B64-68/3-10/B73-78/3-12/B84-84/10-30/B122-136/0-10
```

→ binder length 60–95 aa (27 motif + 33–68 scaffold).

### Why the segments are cut this way

The 21 contact residues fall into four runs along chain B. Each segment is the **shortest
continuous stretch that covers its contacts**; the 6 "passengers" are non-contact residues that
sit *between* contacts in the same run, so excluding them would mean cutting a segment into
pieces for no reason.

Two features of the structure, not choices:

* **M3 is a single residue.** Glu84 is the last ordered residue before the **85–92 chain break**
  in 4ZQK chain B, so there is no longer run to cut around it. A one-residue motif segment is
  legal in the contig and it is what the rule produces, so it stays. Glu84 contacts Phe19 /
  Gly119 / Gly120 — the rim of the footprint, away from the three hotspots — so it widens the
  retained interface rather than reinforcing the center.
* **M4 spans 122–136 as one run.** Leu122 and Gly124 are weak contacts (1 atom pair each) but
  they *are* contacts at 4.5 Å, and they sit two residues from Ile126, so the whole 122–136
  stretch is one segment rather than 122–124 plus 126–136 separated by a 1-residue gap.

### Coverage of the hotspots

The retained motif includes every PD-1 residue touching Tyr56, Met115 and Tyr123, so the motif
and the scoring criterion are consistent by construction:

* Tyr123 ← Tyr68, Thr76, Lys78, Leu122, Gly124, Ile126, Ile134, Glu136
* Met115 ← Ile126, Ser127, Leu128, Ala132, Ile134
* Tyr56 ← Ala132, Gln133, Ile134

Largest single contributors: Gln75 (34 atom pairs), Tyr68 (31), Ala132 (28), Ile134 (25),
Thr76 (20), Lys78 (18), Glu136 (17).

## Note for step 3 (sequence design)

Hold the **21 contact residues** at their native PD-1 identity; let ProteinMPNN redesign the
**6 passengers** (B65, B67, B123, B125, B129, B135) along with the scaffold. They make no
PD-L1 contact, so they are not part of the motif's function — and this removes **Cys123**,
which would otherwise put an unpaired cysteine in all five `ms` candidates.

## After step 2

RFD4-Proteina returns backbones with no sequence. Step 3 (ProteinMPNN/LigandMPNN, CPU) assigns
sequences; only then does `scripts/make_af3_jobs.py` have something to submit. Keep failed runs
under their original IDs — slide 7 commits to that.
