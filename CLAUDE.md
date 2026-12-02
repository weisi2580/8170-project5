# CMP_SC 8170 Project 5 — working context

Read this first. It carries the decisions that are not derivable from the code.

## What this project is

Design a protein that binds **PD-L1** at the surface **PD-1** uses, two ways, and compare them.
Full approved plan: `docs/plan.md` (text of every slide + speaker notes), deck in `docs/plan_deck.pptx`.

| | Setting 1 · de novo | Setting 2 · motif scaffolding |
|---|---|---|
| retained contacts | none | selected PD-1 contact residues |
| candidates | 5 | 5 |

**Deadline: results presentation December 11, 2026.** Plan was presented December 2, 2026.

## Decisions already fixed — do not silently change these

1. **Target** = PD-L1, chain A of 4ZQK (115 aa, auth numbering 18–132). Chain B is PD-1, the
   motif source. Both split out to `data/target/`.
2. **Interface cutoff = 4.5 Å heavy-atom.** Fixed before any design run, as the plan promised
   ("the distance cutoff is fixed before the runs", slides 6 and 10). Recomputed from coordinates
   by `scripts/prepare_target.py` → `config/interface.csv`. This closes the plan's only open item.
3. **Tyr56 / Met115 / Tyr123** serve two roles: hotspot residues handed to the design tool, and
   the success criterion for "did the candidate reach the intended surface?". These are the three
   residues named throughout the plan — keep them, for consistency with what was presented.
   The full ranked interface table exists as supporting evidence, not as a reason to revise.
4. **Hotspots ≠ retained contacts.** Hotspots are residues on the *target* (PD-L1) telling the
   design tool where to aim; retained contacts are residues carried over from *PD-1*. Giving the
   de novo runs hotspots does not make them less de novo.
5. **Evaluation** = AlphaFold 3 via the public AlphaFold Server (web, manual submission), each
   candidate predicted **together with PD-L1**. Same procedure for both settings — that identity
   is the whole basis of the comparison. See `project1/af3_*/` in the parent repo for the
   expected `server_output/` shape.
6. **Metrics** (slide 8): **ipTM** is the primary ranking score; **interface PAE** (lower better)
   and **binder pLDDT** (higher better) are secondary. Finalist selection (slide 9): first ask
   whether the predicted binder reaches the Tyr56/Met115/Tyr123 surface, then rank survivors by
   ipTM, break close scores with interface PAE and binder pLDDT, and record the reasoning.
7. **Scope language**: these are predicted structures and model confidence, never affinity.
   Five per setting makes this a *descriptive* comparison, not a powered one. Keep that hedge.

## Gap in the plan that must be handled

The plan goes design → AlphaFold 3 in one hop. It cannot: RFD4-Proteina outputs **backbone
coordinates with no sequence**, and AlphaFold 3 needs a sequence. A **sequence-design step
(ProteinMPNN / LigandMPNN) belongs between them**. It runs fine on CPU. Mention it in the
results deck so the pipeline is defensible.

## Pipeline status

| # | step | machine | GPU | status |
|---|---|---|---|---|
| 1 | target prep, interface recompute | laptop | no | **done** |
| 2 | backbone generation, RFD4-Proteina ×10 | **GPU cluster** | **yes** | not started |
| 3 | sequence design for those backbones | laptop | no | not started |
| 4 | AlphaFold 3, candidate + PD-L1, ×10 | AF Server (web) | no | generator ready, waits on sequences |
| 5 | scoring: ipTM / interface PAE / binder pLDDT + interface overlap | laptop | no | not started |
| 6 | figures, side-by-side 3D views | laptop | no | not started |

Step 2 is the only GPU-bound step. Everything else runs on a laptop or in the browser.

## AlphaFold Server is manual, but only twice

There is no public AF3 API. The server does accept **one JSON holding many jobs**, so the ten
candidates go up in a single submission. `scripts/make_af3_jobs.py` writes that file
(`predictions/af3_jobs.json`, gitignored since it is regenerable); it validates candidate IDs,
rejects non-standard residues, and pairs every binder with the 115 aa PD-L1 chain.

The two manual steps: upload the JSON at alphafoldserver.com, and unpack the downloaded results
into `predictions/`. The server returns 5 ranked models per job -- follow project 4 and report
the top-ranked model, with the best of the 5 in parentheses where it differs.

## Conventions

* Candidate IDs keep setting and index together and never get renamed: `dn01`–`dn05`,
  `ms01`–`ms05`. Slide 7 commits to preserving the ID↔setting association, including failures —
  **record failed runs, do not drop them**.
* Scripts are dependency-light where possible; `scripts/prepare_target.py` parses mmCIF with the
  standard library alone so it runs anywhere, including a bare cluster login node.
* `data/raw/*.cif` is gitignored — re-fetch with
  `curl -o data/raw/4zqk.cif https://files.rcsb.org/download/4ZQK.cif`.
* Reusable code from the sibling project 4 (`../project4/scripts/`): `score.py`, `viewer.py`,
  `viewer_template.html`, `plots.py`, `overlays.py`. Prefer adapting those over writing new.

## Reference material not in this repo (too large to push)

Local only, in the parent directory `/Users/wlnqr/Workspace/CS-8170-FS26/`:
`RFD4-Proteina.pdf` (52 MB, the course deck on the design tool),
`5_protein_biomolecule_interaction_2026_v7.pdf`, `summary AF3.docx`.

## Next action

Write the design inputs for step 2 — hotspot specification and, for motif scaffolding, which
PD-1 contact residues to retain plus the contig string — so that step 2 reduces to running one
command once a GPU is available. The retained-residue count is also a number the results deck
needs; right now the plan only says "selected PD-1 contacts".
