# CMP_SC 8170 Project 5 — Designing a PD-L1 binder, de novo vs. motif scaffolding

**Question.** Can we design a protein that binds PD-L1 at the surface PD-1 uses?
**Secondary.** Does the design route also change confidence in the predicted interface?

| | Setting 1 · de novo | Setting 2 · motif scaffolding |
|---|---|---|
| retained contacts | none | selected PD-1 contact residues |
| candidates | 5 | 5 |
| design | RFD4-Proteina | RFD4-Proteina |
| evaluation | AlphaFold 3, candidate + PD-L1 | same |

**Hypothesis.** Retained contacts reach the intended site more often.

## Target (`config/`, `data/target/`)

PD-L1 from **4ZQK** chain A — the PD-1 / PD-L1 complex, so the target surface is defined by
real contacts rather than assumed.

| | chain | residues | numbering |
|---|---|---|---|
| PD-L1 (target) | A | 115 | 18–132 |
| PD-1 (natural binder, motif source) | B | 106 | 33–146 |

`scripts/prepare_target.py` parses the mmCIF directly (no external deps), splits the chains, and
recomputes the interface from coordinates at a **4.5 Å heavy-atom cutoff** — the cutoff is fixed
here, before any design run.

### PD-L1 interface residues, ranked by contact atom pairs

18 residues contact PD-1 at this cutoff. The three residues named in the plan — Tyr56, Met115
and Tyr123 — are all confirmed interface residues, and Tyr123 is the single largest contributor:

| rank | residue | contact pairs | min dist (Å) | in plan |
|---|---|---|---|---|
| 1 | Tyr123 | 55 | 2.70 | ✓ |
| 2 | Lys124 | 27 | 2.91 | |
| 3 | Gln66 | 23 | 2.91 | |
| 4 | Asp122 | 19 | 2.56 | |
| 5 | Tyr56 | 18 | 3.55 | ✓ |
| 6 | Arg113 | 17 | 2.65 | |
| 7 | Arg125 | 16 | 2.61 | |
| 8 | Ala121 | 15 | 2.68 | |
| 9 | Met115 | 9 | 3.79 | ✓ |

Remaining: Phe19, Val23, Asp26, Ile54, Ser117, Gly120, Glu58, Gly119, Val76 (≤ 7 pairs each).

**Tyr56 / Met115 / Tyr123 are used for both purposes in this project**: as the hotspot residues
handed to the design tool, and as the success criterion for whether a candidate reached the
intended surface. Tyr123 alone carries 55 of the 230 interface contact pairs, and the three
span the PD-1 footprint, so they locate the site unambiguously. The full ranked table
(`config/interface.csv`) is kept as supporting evidence for that choice, not as a revision of it.

Note that hotspots and retained contacts are different things: hotspots are residues on the
**target** that tell the design tool where to aim, while retained contacts are residues carried
over from **PD-1**. Specifying hotspots therefore does not make setting 1 any less de novo.

## Layout

```
config/     target.fasta, interface.csv          — fixed inputs, set before runs
data/raw/   4zqk.cif                             — downloaded, gitignored
data/target/pdl1_chainA.pdb, pd1_chainB.pdb      — split chains
designs/    de_novo/, motif/                     — RFD4-Proteina output
predictions/                                     — AlphaFold 3 output, candidate + PD-L1
results/    scores, interface overlap per candidate
figures/    plots and overlays
scripts/    prepare_target.py, ...
```

## Status

- [x] Target prepared and interface recomputed from 4ZQK
- [ ] Design runs — 5 de novo, 5 motif scaffolding
- [ ] Sequence design for generated backbones
- [ ] AlphaFold 3 evaluation, candidate + PD-L1
- [ ] Scoring: ipTM / pTM / PAE, interface overlap vs. the target surface
