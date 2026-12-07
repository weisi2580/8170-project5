# Finalist selection — reasoning on the record

Slide 9 of the plan fixed the procedure before the results existed:

> ask whether the predicted binder reaches the Tyr56/Met115/Tyr123 surface, then rank
> survivors by ipTM, break close scores with interface PAE and binder pLDDT, and record
> the reasoning.

Applied to `results/scores.tsv` (top-ranked AF3 model per candidate).

## Step 1 — the on-target gate

All ten candidates pass. Every one contacts all three hotspot residues, and every minimum
heavy-atom distance is between 2.3 and 4.0 A, comfortably inside the 4.5 A cutoff that was
fixed before the design runs. The gate eliminates nobody, so it cannot order the field.

That is itself a result, and it is reported as one: the plan's hypothesis was that retained
contacts would reach the intended site *more often*. Both routes reached it 5/5.

## Step 2 — rank by ipTM

| rank | id | setting | ipTM | 5-model spread |
|---|---|---|---|---|
| 1 | ms03 | motif | 0.90 | 0.00 |
| 2 | dn04 | de novo | 0.88 | 0.02 |
| 3 | ms05 | motif | 0.87 | 0.01 |

The native 4ZQK complex scores 0.87, so all three sit at or above the value AF3 gives a
complex that is known to exist.

## Step 3 — is 0.90 vs 0.88 a real gap?

The gap is 0.02. AlphaFold Server returns five models per job, and the spread across those
five is this run's own noise estimate: the **median within-job spread is 0.020**, exactly the
size of the gap. So the two cannot be separated on the primary metric, and the plan's
tie-break applies. This threshold comes from the data, not from picking a convenient cutoff.

## Step 4 — tie-break on the secondary metrics

| | interface PAE (lower better) | binder pLDDT (higher better) |
|---|---|---|
| ms03 | 3.96 | 92.17 |
| **dn04** | **3.39** | **94.73** |

Both secondary metrics favour dn04, and they agree. dn04 also has the lowest interface PAE
and the highest binder pLDDT of all ten candidates, and both beat the native complex
(5.35 and 88.75).

## Finalist: **dn04**

A 65 aa de novo binder. ipTM 0.88, interface PAE 3.39, binder pLDDT 94.73, contacts all three
hotspots at 2.35 / 3.42 / 2.42 A. It is the de novo route that produced it, which is the
opposite of what the plan's hypothesis predicted.

ms03 is named alongside it throughout: on the primary metric it leads, and the choice between
them rests on a tie-break, not on a clear separation.

## What this selection does not claim

These are predicted structures and model confidence. Nothing here measures affinity, and
nothing was made or tested in a lab. Five candidates per setting makes the comparison
descriptive, not powered.

One candidate shows why the gate alone is not enough: **ms04 passes the on-target gate (3/3
hotspots) with a binder pLDDT of 44.3** — a chain the model predicts as essentially
disordered can still be draped across the right surface and register contacts. The gate
answers "where", never "how confidently".
