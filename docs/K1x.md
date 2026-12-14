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

(After the run.)
