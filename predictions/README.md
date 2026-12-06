# AlphaFold Server step — instructions for whoever runs the upload

There is no public AlphaFold 3 API, so this one step is manual. It is the only manual step in
the pipeline, and it only has to be done once: all ten candidates are packed into a single job
file.

## What to do

1. **Get the job file**: `predictions/af3_jobs.json` in this repo (4.7 KB, 10 jobs).
2. Go to **https://alphafoldserver.com** and sign in with a Google account.
3. Upload `af3_jobs.json`. The server accepts one JSON holding many jobs — do **not** submit
   the candidates one at a time.
4. Wait for all ten to finish, then download the results.
5. **Unpack them into `predictions/`** following the layout below, and commit.

## Required layout — please read this part

`scripts/score.py` finds candidates by looking for a **directory whose name contains the
candidate ID** (`dn01`–`dn05`, `ms01`–`ms05`). If the download unpacks into some other shape,
the scoring script will report "no candidate directories" and score nothing.

```
predictions/
  dn01/                       <- name must contain "dn01"
    fold_..._model_0.cif
    fold_..._summary_confidences_0.json
    fold_..._full_data_0.json
    ... (ranks 1-4 as well)
  dn02/
  ...
  ms05/
```

Notes:

* The job names in the JSON are `p5_dn01_PDL1` … `p5_ms05_PDL1`, so a folder named
  `p5_dn01_PDL1` works fine — the ID is in there. Do not rename the IDs.
* Keep **all five ranked models** per candidate, not just the top one. We report the top-ranked
  model with the best of the five in parentheses where they differ.
* Keep the `summary_confidences` **and** `full_data` JSONs. ipTM comes from the former;
  interface PAE and binder pLDDT come from the latter.
* If a job fails or returns nothing, **leave the folder in place (even empty) and say so** —
  failed candidates are reported, not dropped, and they keep their IDs.

## What each job contains

Every job is a two-chain complex: the designed binder plus PD-L1 (chain A of 4ZQK, 115 aa,
residues 18–132 in the paper's numbering). Both settings use the identical procedure — that
sameness is the whole basis of the comparison, so please do not change any job settings.

| ID | setting | binder length |
|---|---|---|
| dn01–dn05 | de novo | 65–80 aa |
| ms01–ms05 | motif scaffolding | 66–78 aa |

## The native reference run (already here)

`predictions/fold_4zqk_native_pd1_pdl1_reference.zip` is an AlphaFold 3 run of the **native**
4ZQK PD-1/PD-L1 complex. It is not a design and is never scored as one: it is the anchor that
says what AF3 reports for a complex known to exist, and the ceiling to read candidate scores
against. It is also a self-test of the hotspot numbering -- native PD-1 must contact
Tyr56/Met115/Tyr123, and if it does not, the AF3-numbering conversion is wrong.

Extract it outside the repo (it is 13 MB unpacked, and the zip is what we track), then pass it
to the scorer:

```bash
REF=/project/wliu9/claude_scratch/af3_native_ref
mkdir -p $REF && unzip -q predictions/fold_4zqk_native_pd1_pdl1_reference.zip -d $REF
python3 -I scripts/score.py --reference $REF
```

Measured 2026-12-06 from the top-ranked model: **ipTM 0.87, interface PAE 5.35, PD-1 pLDDT
88.75, 3/3 hotspots**.

## After the results are in

Someone runs, on the cluster:

```bash
source /project/wliu9/rfd4/venv/bin/activate
python scripts/score.py --reference $REF   # -> results/scores.tsv, results/scores_summary.txt
python scripts/plots.py      # -> figures/fig1..3
```

Heads-up: neither script has been run against real AlphaFold Server output yet, so expect to
adjust field names or the file-matching patterns on the first try.
