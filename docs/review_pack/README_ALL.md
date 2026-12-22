# Review pack: five papers on used and wasted information

This pack holds five draft papers by Alexander Beiro (independent researcher), with the data, the rules and a check
script for each one. The papers are not published. The pack is complete: a reader needs no other file for a review.

**Start here:** open a new chat for each paper. Attach the two files of the paper from `chat/`, and paste prompt A from
`PROMPT.md`. A review needs no code editor, no repository and no terminal.

## 1. The papers

| Paper | Title | Question | Main claim of the paper |
|---|---|---|---|
| D | How much viability needs no information? | Which part of the survival gain of two published agent models remains when the agent is blind? | A slow forager keeps 30 % of its gain, a fast one 1 to 3 %. A blind Kuramoto agent keeps 4 to 15 %. |
| E | Under causal interventions, every bit counts | Does the chemotaxis pathway of *E. coli* carry information that it does not need? | No, if the interventions are causal. This is a theorem for the linear model with a response of positive Laplace transform. |
| F | The free choices of Causal Leverage Density | Does a proposed score of used information rate driven oscillators above passive rocks? | No choice with a bias correction does, out of 240 choices in total. |
| J | Used information with a thermodynamic price | Is there a measure of used information that the heat bounds? | Yes, the used flow U_C. It does not predict the fitness in new environments. |
| K | Every bit counts, or not | When can a pathway carry wasted bits, and how often does this occur? | A necessary and sufficient condition. About one signal pathway in four in the curated BioModels meets it. |

## 2. How the papers depend on each other

Each paper can be read alone. The best order for all five is E, K, J, D, F.

- E and K share the theory of causal garblings. K extends the theorem of E and applies it to models and data.
- J defines the measure U_C. D, E, F and K cite it.
- D and F are controls of other proposals (agent models, and Causal Leverage Density).

The papers cite each other as "companion paper". Two older companion papers are not in this pack: "Does an information
score of organisation predict persistence?" and "Semantic information in linear Gaussian systems". Their source is in
the public repository.

## 3. What the pack contains

| Folder | Content | For whom |
|---|---|---|
| `chat/` | two files for each paper: `paper_X.pdf` and `paper_X_context.md` | every reviewer |
| `full_data/` | the complete tables and results, one folder for each paper | a reviewer who can run Python |

The text file of a paper holds small data tables, the main numbers, the stored verdicts, the dates of the rules, the rule
files and the long proofs. So the reader can check a paper without code.

Each folder in `full_data/` contains:

| Item | Content |
|---|---|
| `paper_X.pdf` | the paper |
| `README.md` | each data file and each column of this paper |
| `data/*.csv` | the data, one row for each unit, run or pathway |
| `data/json/` | the stored results, with the verdict of each rule |
| `data/PROOFS.md` | the long form of the proofs (E, J and K only) |
| `rules/*.md` | the rules, with the results added below them |
| `check_numbers.py` | a script that computes the main numbers again from the CSV files |

`full_data/RULE_DATES.csv` lists each commit that changed a file in `rules/`.

## 4. How to compute the numbers again (optional)

The scripts need Python 3 and numpy 2.0 or later (K needs no numpy). Run each script in the folder of its paper:

```
cd full_data/paper_D
python check_numbers.py
```

The output of each script is also in part 2 of the text file of the paper. The scripts read only the CSV files. They do not run the simulations again. They cover the main numbers, not all numbers.

## 5. Common words

| Word | Meaning |
|---|---|
| viability | the number that says how well the system survives. Each paper defines its own |
| semantic information | the smallest part of the information that keeps the viability (Kolchinsky and Wolpert 2018) |
| garbling | an intervention that destroys a part of the information in the sensor channel |
| causal | uses only the past of the signal |
| calm A, calm B | calm A: no bit can be removed without a loss. calm B: a sign change exists, so some signal has wasted bits |
| U_C | the used flow of paper J |
| F_free | the fraction of the viability gain that an agent with no information keeps |
| CLD | Causal Leverage Density |
| rule, verdict | a test with a threshold that the author wrote before the run, and its result |
| post hoc, "check after the data" | a check that the author chose after the data were known. It never changes a verdict |

Short codes such as "D2" or "K1n" are names of steps in the rule files.

## 6. The dates of the rules

The author wrote the rules before the runs, in a git repository. For each rule file, the first row in
`RULE_DATES.csv` (part 4 of the text file) is the first version. The later rows add results, corrections or new steps.

- A reader can compare these dates with the public repository:
  `https://github.com/PepeDest/Beiro-Feat-Flutter-Big-ass-project`, branch `niche-k`. The branch `main` is older, and
  most of these rule files are not there.
- Git dates come from the computer of the author. They are not an independent time stamp.
- The rule files name scripts (`experiments/`) and results (`results/`). These paths refer to the repository.

## 7. Limits of this pack

- No expert has checked the proofs.
- The papers D and K use models of other authors. The pack does not contain these models or the raw data of the seven
  experiments of K. All are public, with references in the papers.
- D has no single lives of the forager, and E has no simulated trajectories. The runs did not store them, or they are
  not in the pack. The README of each paper gives the details.
- In paper F, one choice has an interval limit at 0.500. The script gives 168 and 68, and the paper gives 169 and 67.
- The table of 500 000 networks in paper J has five significant digits. The text file of J uses a random sample of
  100 000 of these networks, so its rank correlations differ from the paper in the third digit.
