# Project 5 plan deck — full text

Presented December 2, 2026. Slide body text followed by the speaker notes, extracted from
`docs/plan_deck.pptx`. This is the approved plan; treat it as the specification.

## Slide 1 — CMP_SC 8170   /   PROJECT 5 PLAN

- Designing protein binders
- for PD-L1
- Comparing de novo and motif-scaffolded designs
- December 2, 2026

**Notes.** 0:35. Our task is to design a protein that binds PD-L1 the way PD-1 does. We will build candidates two ways: de novo, generating a new binder from scratch, and motif scaffolding, keeping selected PD-1 contacts and building a new protein around them. Both settings use the same target and the same evaluation procedure. We will review all proposed candidates and choose one finalist for the results presentation.

## Slide 2 — The experimental reference

- Target
- PD-L1 — chain A of 4ZQK — is the immune checkpoint protein a candidate must bind.
- Reference complex
- Chain B is PD-1, its natural partner. The structure shows how the two sit together.
- The target site
- PD-1’s contacts centre on PD-L1’s Tyr56, Met115 and Tyr123 — the surface to reach.
- PD-L1
- PD-1
- Tyr56 · Met115 · Tyr123
- Cartoon rendered from 4ZQK coordinates — chains A and B

**Notes.** 0:55. PD-1 and PD-L1 are two different proteins. Chain A of 4ZQK is PD-L1, our target, and chain B is PD-1. The experimental structure shows how they sit next to each other and which surface they use to interact. Those contacts centre on PD-L1 residues Tyr56, Met115 and Tyr123, and that is the surface our designs need to reach. Since our candidates may differ from PD-1, we are comparing where they sit on PD-L1. Source: https://umsystem.instructure.com/courses/412859/files/47106229?module_item_id=13102693

## Slide 3 — Research question

- PRIMARY QUESTION
- Can we design a protein that binds PD-L1 the way PD-1 does?
- Secondary · does the design route also change confidence in the predicted interface?
- Target interface
- PD-1’s contact surface on PD-L1: Tyr56, Met115, Tyr123.
- De novo
- Generate a new binder from scratch, dissimilar to PD-1.
- Motif scaffolding
- Keep selected PD-1 contacts and build a new protein around them.
- Hypothesis
- Retained contacts will reach the intended site more often.

**Notes.** 0:55. Our goal is a protein that binds PD-L1 at the same surface PD-1 uses, so the known complex gives us the interface to aim for: Tyr56, Met115 and Tyr123. The brief lets designs be similar or dissimilar to PD-1, and that is our comparison. De novo means a new binder generated from scratch. Motif scaffolding means keeping selected PD-1 contacts and building a new protein around them. We expect the retained contacts to reach the intended site more often. Confidence is a separate outcome and could go either way, so we will report both observations.

## Slide 4 — Design and evaluation tools

- 01
- DESIGN
- RFD4-Proteina
- Input the PD-L1 sequence from 4ZQK chain A. Generate candidates two ways.
- 02
- EVALUATION
- AlphaFold 3 (proposed)
- Predict each candidate together with PD-L1 using the same evaluation setup.
- 03
- REVIEW
- Score table and 3D viewer
- Compare confidence and inspect where each candidate sits on the target.

**Notes.** 1:00. The course brief specifies RFD4-Proteina for creating candidates, with the PD-L1 sequence from chain A of 4ZQK as the input. We propose AlphaFold 3 for the second step because it predicts the structure of a pair and provides confidence measures. The design tool proposes the candidate. The evaluation tool predicts the candidate together with the same target. This gives us comparable outputs across the two design conditions.

## Slide 5 — Setting 1 · De novo

- PD-L1
- target site
- de novo candidates
- Schematic: new folds, nothing retained from PD-1
- Five candidates
- Generate new binders from scratch — the dissimilar designs the brief calls de novo.
- Nothing retained
- No part of the PD-1 interface is carried into the design.
- Baseline
- Record where each predicted binder sits relative to the Tyr56 / Met115 / Tyr123 surface.

**Notes.** 0:55. These are the dissimilar designs the brief calls de novo: new binders generated from scratch, with nothing carried over from PD-1. This gives us a baseline for where the model places a candidate when it has only the target to work from. Some may land on the intended surface and others elsewhere. Each outcome matters because it tells us what the model proposes without any retained contacts.

## Slide 6 — Setting 2 · Motif scaffolding

- PD-L1
- PD-1 (faded)
- retained contacts
- 4ZQK coordinates: the PD-1 contacts a scaffold would keep
- Five candidates
- Keep selected PD-1 contact residues and build a new protein around them.
- Retained motif
- The kept contacts anchor the design to PD-L1’s Tyr56 / Met115 / Tyr123 surface.
- Open detail
- The contacts define the motif; the distance cutoff is fixed before the runs.

**Notes.** 1:05. The second setting keeps part of what already works. Motif scaffolding carries selected PD-1 contact residues into the design and builds a new protein around them, so the candidate is anchored to the surface we care about. We take that motif from the PD-1 contacts in 4ZQK; the remaining choice is the distance cutoff that defines it, which we fix before the runs. The same downstream evaluation applies to both settings.

## Slide 7 — A matched comparison

- TEN CANDIDATES, TWO SETTINGS
- 1
- 1
- 2
- 2
- 3
- 3
- 4
- 4
- 5
- 5
- De novo
- Motif-scaffolded
- 10
- proposed candidates reviewed before one finalist is selected
- Same setup
- Same PD-L1 target and the same evaluation procedure for both design routes.
- Run record
- Track each candidate’s ID, design route, evaluation output, and any run failure.
- Descriptive scope
- Five per setting gives equal representation; the small sample makes this a descriptive comparison.

**Notes.** 1:05. Five de novo and five motif-scaffolded gives both routes equal representation. That count is our proposed plan. We will preserve the association between candidate IDs and settings so we can explain every result. Each condition gets the same evaluation procedure. The small sample makes this a descriptive comparison of our runs, and we will report individual scores as well as any group pattern.

## Slide 8 — Computational evaluation

- ▲
- ipTM
- HIGHER IS BETTER
- Confidence in how the binder and PD-L1 are positioned together.
- ▼
- Interface PAE
- LOWER IS BETTER
- Uncertainty in the relative placement of the two proteins near the interface.
- ▲
- Binder pLDDT
- HIGHER IS BETTER
- Local structure confidence within the binder. Review the contact region in 3D.
- Scope.
- These measures describe predicted structures and model confidence. Actual binding or affinity would require experimental measurements.

**Notes.** 1:25. ipTM is our main ranking score because the interface matters for this project. Interface PAE gives a more detailed view of uncertainty across the two partners. Binder pLDDT tells us how confident the predictor is in the local structure of the candidate itself. We will also inspect where the predicted binder lands relative to the reference. These measures describe predicted structures and model confidence. Actual binding or affinity would require experimental measurements.

## Slide 9 — Selecting one finalist

- Reaches the site
- First check whether the predicted binder contacts the Tyr56 / Met115 / Tyr123 surface.
- Primary ranking
- Rank the rest by ipTM; break close scores with interface PAE and binder pLDDT.
- Decision record
- Explain why the finalist ranked ahead and report any conflicting signals.
- One finalist
- The most promising computational candidate in this set

**Notes.** 1:10. We will start by asking whether the predicted binder actually reaches the intended surface, then look for an interpretable pose. Among plausible candidates, ipTM gives us a consistent starting point. When scores are close, we will compare interface uncertainty and the binder’s local confidence. We will document the decision so people can see which evidence mattered and which measures disagreed. The finalist is our most promising computational candidate in this set.

## Slide 10 — What we’ll show on December 11

- 01
- Candidate score table
- Report both settings, all candidate scores, and the selected finalist.
- 02
- Side-by-side 3D views
- Show the experimental reference and representative predicted placements.
- 03
- Interpretation
- Discuss whether retaining PD-1 contacts changed placement or confidence.
- Open item.
- Take the motif from the PD-1 contacts in 4ZQK; fix the distance cutoff before the runs.

**Notes.** 1:00. The results will show the full set of candidates, the score differences, and views that make the placements easy to compare. We will explain why we chose one finalist and whether the motif-scaffolded route gave a clearer result in this set. If the scores conflict or both groups look similar, that is still a result worth reporting. Our remaining setup decision is the distance cutoff that defines the motif. We will take it from the PD-1 contacts in 4ZQK and fix it before the runs.

