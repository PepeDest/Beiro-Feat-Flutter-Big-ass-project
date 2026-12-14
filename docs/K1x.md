# K1-x: the sieve of K1 on the non-curated models of BioModels

Written 2026-12-14, before the download and the run. Step K1-x of `docs/ROADMAP_NEXT.md` (phase 4).

## Why

K1 used the 1075 manually curated models of BioModels. Family I (signals) gave 25.9 % "calm B" among 4730 resolved
pathways (K1n, F = 10). BioModels also has 1717 non-curated models. They are of lower quality, but they are more
models. K1-x asks if the fraction of "calm B" is the same there.

## Data

- The list: `cluster/data/biomodels_noncurated_manifest.tsv`, made on 2026-12-14 by
  `python cluster/make_biomodels_manifest.py --set noncurated`. SHA-256 of the list:
  7045d8eef5926e8e5a3682982b1e5831669b701bb34697f05e88a29231d1833b.
- The API gives 1717 non-curated models. 1444 have one main SBML file and a version. 273 are out (87 "Other",
  61 Python, 47 COMBINE archives, 30 SBML entries with no main XML file, 21 MATLAB, and others), see
  `cluster/data/biomodels_noncurated_manifest_excluded.tsv`.
- **Size cap (fixed now, from the sizes in the list only).** The 1444 files have 4.96 GB together, and the largest
  has 209 MB. The very large files are mostly genome-scale models. K1 cannot use them (K1 stops above 300 species).
  The project rule asks the user before a download over 1 GB. We keep the files of 2 MB or less: 974 models, 259 MB.
- `cluster/fetch_biomodels.py --set noncurated --max-size 2000000` downloads them to
  `cluster/data/biomodels_noncurated/` and checks the size and the SHA-256 of each file against the list.

## Method

The code of K1n without a change: `e43_k1_noise_floor.run_model` (the steady state, the reduced Jacobian with two
steps, the families I and II, the calm test with the noise floor, F = 10 the main value). The driver
`experiments/e59_k1x.py` runs it on each model with 3 workers and writes `cluster_out_k/k1x/`.

## Rules (fixed before the run)

| # | Question | Rule |
|---|---|---|
| K1x-s | Does the code still give the K1n result on the synthetic kernels? | "pass" if the synthetic task of K1n gives "pass" again |
| K1x-1 | What enters? | Descriptive: the status of each model (ok, unstable, events, and so on), the number of models and of pathways in families I and II, the number of "noise" pathways |
| K1x-2 | Is "calm B" as common as in the curated models? | Family I, F = 10, resolved pathways. Difference d = (fraction in K1-x) − (fraction in K1n, 25.9 %). 95 % bootstrap CI of d, with 2000 resamples of the models in each set (seed 20261214). "higher" if the CI is above 0, "lower" if it is below 0, "no difference" otherwise |
| K1x-3 | The two sets together | Descriptive: the pooled fraction of "calm B" (family I, F = 10) over the models of K1n and K1-x, and the number of models with at least one "calm B" pathway |

If K1x-s fails, K1x-1 to K1x-3 are "invalid".

## Expectation (before the run)

Fewer models enter than in K1, because non-curated models often do not have a stable steady state. Among those that
enter, we expect a fraction of "calm B" close to 26 % ("no difference"), because the reason for "calm B" in K1-m (two
paths of opposite sign) is a common motif. This is a guess.

## Results

Run of 2026-12-14, 3 workers (from 13:30 on 4 cores), 972 of 974 models in about 1 h. Output `cluster_out_k/k1x/`
(not in git), verdicts `results/e59_k1x.json`, logs `results/e59_k1x_run.log` and `results/e59_k1x_rerun.log`.

**Two models did not stop (post hoc).** MODEL1807190001 and MODEL1910020002 ran for more than 4 h (every other model
took at most 124 s). The rules had no time limit. On the request of the user we stopped them after 4 h and ran them
again from the start, each in its own process, with a limit of 1 h (`e59_k1x.py --rerun`). Both reached the limit
again, so they have the status "timeout". The analysis counts them with this status. They cannot change K1x-2,
because a model without a result has no pathways.

| # | Result | Verdict |
|---|---|---|
| K1x-s | the synthetic task of K1n | pass |
| K1x-1 | of 974 models: **166 ok**, 250 with events or rate rules, 210 without a steady state, 164 that roadrunner cannot load, 121 too small or too large, 45 unstable (and 1 unstable at the second step), 15 negative, 2 timeout. Family I: 68 models, 8485 pathways, 8297 resolved, 188 "noise". Family II: 94 980 pathways, 1370 "noise", 23.2 % "calm B" | descriptive |
| K1x-2 | "calm B" in family I: **37.0 % (3073 of 8297)** in K1-x against 25.9 % in K1n. d = +11.1 points, 95 % CI [+3.8, +18.9] | **higher** |
| K1x-3 | the two sets: 154 models, 13 027 resolved pathways, **33.0 % "calm B"**. 106 of the 154 models have at least one "calm B" pathway | descriptive |

**Post hoc (not a verdict):**
- The largest model (MODEL1505110000, 533 resolved pathways, 45 % "calm B") does not make the difference: without it
  the fraction is 36.5 %.
- Four models of one series (MODEL1303260015 to MODEL1303260018) give 1649 resolved pathways and 797 "calm B"
  pathways. They are versions of one model, so the 68 models are not 68 independent systems.
- The median over the models is 26.0 %, the same as K1n. 53 of the 68 models have at least one "calm B" pathway.

### What K1-x shows

1. The non-curated models give more "calm B" in family I than the curated ones (37 % against 26 %), and the rule
   says "higher". The pooled fraction of the two sets is 33 %.
2. The difference comes from the large models with many inputs. The median model has the same fraction as K1n.
3. This was against the expectation ("no difference"). The expectation was a guess.
