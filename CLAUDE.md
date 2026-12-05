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

## The plan's "gap" does not exist — SETTLED EMPIRICALLY 2026-12-03

This section used to assert: RFD4-Proteina outputs backbone coordinates with no sequence, so a
ProteinMPNN step must sit between design and AlphaFold 3. **That premise was wrong**, and the
first real run proves it. RFD4 is a conditional generative model over sequence *and* structure,
unlike RFdiffusion; `*_generated.cif` carries real residue identities.

The five de novo designs came out 65–80 aa with ordinary, diverse sequences, e.g. dn01
`SMTEHHTREERLAFFTSYVDDLASKYHLNETQKAELLHLAHKMVDADVPDSAIKSTLTKEAEHLSSE`. Nothing
poly-glycine, nothing missing.

**So there is no sequence-design step in this pipeline.** `scripts/extract_sequences.py` goes
straight from step 2's CIFs to the FASTA files `make_af3_jobs.py` wants. The deck should say
this plainly: the plan anticipated needing ProteinMPNN, the tool made it unnecessary — do not
describe an MPNN step that was never run.

Design observations worth a line in the deck: dn04 contains an internal sequence repeat
(`SVTSEILTLIEQGRMDEAQSLV` / `SAVLTLIEQGRFDEAKSLV`), i.e. the model proposed a repeat protein;
dn05 carries a lone cysteine. Both are observations about what the model proposed, not defects.

## Pipeline status

| # | step | machine | GPU | status |
|---|---|---|---|---|
| 1 | target prep, interface recompute | laptop | no | **done** |
| — | design inputs (specs for step 2) | login | no | **done** — `config/rfd4_*.yaml` |
| 2 | backbone+sequence generation, RFD4-Proteina ×10 | **GPU cluster** | **yes** | **done** — 10/10, jobs 315945 (dn) + 315948 (ms) |
| 3 | sequence design | — | — | **does not exist** — RFD4 emits sequences |
| 4 | AlphaFold 3, candidate + PD-L1, ×10 | AF Server (web) | no | **waiting on the manual upload** — `predictions/af3_jobs.json` is built |
| 5 | scoring: ipTM / interface PAE / binder pLDDT + interface overlap | cluster | no | `scripts/score.py` written, untested against real AF3 output |
| 6 | figures, side-by-side 3D views | cluster | no | `scripts/plots.py` written, untested |

### Step 2 results (2026-12-03)

10/10 candidates, all usable, no failures to report. Binder lengths 65–80 aa (dn) and
66–78 aa (ms). Sequences and the ID↔source-file map: `designs/candidate_map.tsv`.

`results/motif_verification.txt` (from `scripts/verify_motif.py`) confirms the motif
conditioning worked: all five ms candidates carry the retained PD-1 contacts in order at
native identity — but only 20 of 21 contacts can be verified that way, because Glu84 (M3) is a
single glutamate and the pattern `E` matches any Glu. **Glu84 is now verified structurally
(2026-12-05), so all 21 contacts are confirmed** — `results/motif_m3_structural.txt`, from
`scripts/verify_motif_structure.py`.

How, and what it does *not* show:

* RFD4 writes per-atom provenance into the generated mmCIF
  (`_atom_site.annotation_src-coordinate-conditioned-region_1_atom`,
  `condition_CoordinateGroup_1_atom`, `condition_sequence_1_residue`), so the binder
  residue ↔ motif position mapping is **read from the file, not inferred**. All five ms
  candidates: 27 coordinate-conditioned residues grouped `[5, 6, 1, 15]` exactly as the four
  segments, 21 contacts at native identity, 6 passengers redesigned (Cys123 → Leu/Val in
  every candidate, so the unpaired cysteine really is gone).
* Superimposing the **M1+M2+M4** backbone only (M3 held out, so it is a prediction) gives
  0.19–0.26 Å RMSD, and the M3 glutamate lands 0.38–1.29 Å (CA) from native Glu84. A
  superposition-free cross-check on M3-to-motif CA distances agrees (≤1.4 Å).
* **Do not overclaim pose.** In 5/5 candidates M3's nearest PD-L1 residue is auth 18/19, not
  the auth 120 Gly it touches in 4ZQK. RFD4 conditioned the motif's internal geometry, not its
  pose against the target, so its docking pose is its own proposal. What is verified is
  *retention at native geometry*, **not** reproduction of the native PD-1 binding pose —
  whether a candidate reaches the Tyr56/Met115/Tyr123 surface is AF3's call in step 5.
* Note the sequence-based script's reported M3 *offset* is unreliable (it finds the first Glu
  after M2 — binder 32 for ms01, where provenance says 39). Its PASS/FAIL is still valid;
  ignore its M3 position.
* Fixed along the way: `scripts/prepare_target.py` wrote PDB `resName` at columns 17–19
  instead of 18–20, shifting chainID/resSeq one column left, so a strict column parser read a
  blank chain. `data/target/*.pdb` regenerated; coordinates unchanged and `config/interface.csv`
  recomputed byte-identical, so no fixed decision moves.

Observation for the deck: the five ms candidates all look Ig/β-sheet-like, consistent with the
motif coming from PD-1's Ig domain, while the dn candidates span helical bundles, a
β-sandwich and a repeat protein (dn04). That contrast — retained contacts narrowing the
proposed fold space — is itself a reportable result.

Step 2 is the only GPU-bound step.

## Cluster facts (itiger, learned 2026-12-03)

* Partition `bigTiger`. itiger01 = 8×H100 80GB; itiger02–06 = 8×RTX 6000; itiger07–11 =
  8×RTX 5000. Several nodes sit in `drng`/`comp` at any time — do not pin a node.
* **Driver tops out at CUDA 12.6** (560.28.03). CUDA is only *minor*-version compatible, so a
  **cu13 torch build will not run here**. PyPI's default `torch` 2.14.1 *is* a cu13 build and
  `--extra-index-url` does not outrank it, so a naive `pip install rfd4-proteina[...]`
  silently produces a broken env (seen in job 315917). Fix, in `scripts/install_rfd4.sh`:
  install `torch` from `--index-url https://download.pytorch.org/whl/cu126` first
  (`torch 2.14.1+cu126` exists; the `+cu126` local version outranks bare `2.14.1`), then
  install `rfd4-proteina[all-cuda12]` with cu126 as the primary index. The script asserts
  `torch.version.cuda` starts with `12` and aborts otherwise.
* Tool lives at `/project/wliu9/rfd4` — venv + HF cache, deliberately outside the git repo.
  Read-only clone of the upstream repo (docs, examples) at `/project/wliu9/rfd4/repo`.
* **`../project4/scripts/` does not exist on the cluster.** CLAUDE.md's "prefer adapting those"
  note refers to the laptop. `scripts/score.py` was therefore written from scratch here.
* Weights are not pre-downloaded; runs pass `hf_ckpt_path=nvidia/RFD4-Proteina`.

## Numbering: three different systems, do not mix them

| context | PD-L1 target | hotspots Tyr56/Met115/Tyr123 |
|---|---|---|
| this repo, `config/interface.csv`, the deck | auth 18–132 | 56 / 115 / 123 |
| RFD4 specs (`res_id` = mmCIF `label_seq_id`) | `A1-115` | 39 / 98 / 106 |
| AF3 Server output (bare 115 aa sequence submitted) | 1–115 | 39 / 98 / 106 |

Both non-auth systems are auth − 17 for chain A (chain B is auth − 32). Using 56/115/123 in
either place scores or targets the wrong residues **without raising an error**.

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

## Design inputs — fixed 2026-12-03

`config/design_inputs.md` (+ `.json`). Hotspots `[A56,A115,A123]` for both settings; binder
length 60–95 aa in both.

The motif is **computed from the plan's rule, not chosen**: slides 6 and 10 say the contacts
define the motif at a cutoff fixed before the runs, so the motif is *every* PD-1 residue
contacting PD-L1 at 4.5 Å — **all 21, none dropped**. That lands on **27 retained residues in
4 segments**: B64–68, B73–78, **B84 (single residue)**, B122–136, the extra 6 being non-contact
passengers sitting between contacts in the same run.

B84 is a 1-residue segment because 4ZQK chain B **breaks at 85–92**; the rule keeps it anyway.
The 6 passengers are left free for redesign, which also removes the unpaired **Cys123**.

### Real RFD4 syntax — the first draft's contigs were wrong

RFD4-Proteina does **not** use RFdiffusion's Hydra interface. No `contigmap.contigs`, no
`ppi.hotspot_res`. Inputs are a YAML condition spec; the CLI is `rfd4-generate inputs=... `
`num_replicates=N out_dir=...` (Hydra `key=value`, not `--flags`). Hotspots are a `C_HOT`
condition; the binder recipe is `C_CRDGRP` (target backbone, free pose) + `C_SEQ` (target
sequence known) + `C_HOT`. Contigs are **comma-separated**, e.g. `"60-95, /0, A1-115"`.

**Numbering trap:** RFD4 `res_id` is mmCIF `label_seq_id`, not auth. Recomputed from
`data/raw/4zqk.cif`, offsets uniform over every residue: **chain A label = auth − 17**,
**chain B label = auth − 32**. So PD-L1 is `A1-115`, hotspots are `39 / 98 / 106`, and the
motif segments are `B32-36`, `B41-46`, `B52`, `B90-104`.

Ready-to-run specs: **`config/rfd4_de_novo.yaml`**, **`config/rfd4_motif.yaml`**.
`config/design_inputs.{md,json}` remain the auth-numbered reference and the deck's source of
numbers; the YAMLs are what the tool actually eats.

Unverified detail: whether a single-residue preserved segment (`B52`) is accepted. If it is
rejected, record it and rerun without M3 — do not drop the contact silently.

Earlier draft dropped Glu84/Leu122/Gly124 as "weak" contacts. That was judgment on top of the
plan's rule and is reverted — if a contact is inside the cutoff it is in the motif.

## Next action

Run step 2 on the GPU cluster: 5 backbones per setting from `config/design_inputs.json`, via
SLURM. Needs the RFD4-Proteina checkpoint + its CLI on the cluster — **verify the contig
syntax against that CLI** before the run; the strings above are written in RFdiffusion style.
