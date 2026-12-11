# Check of the proofs (paper J)

**Nota in italiano.** Questo pacchetto contiene le dimostrazioni del paper "Used information with a thermodynamic
price" e uno script che le controlla. Il testo è in inglese. Il lavoro richiesto è sotto, nella sezione "What to do".
Bastano Python 3 e i pacchetti numpy e scipy. Tempo stimato: 2–4 ore per leggere, 3 secondi per lo script.

## Contents

| File | What |
|---|---|
| `PROOFS.md` | Each mathematical statement of the paper, with its full proof |
| `check_proofs.py` | Checks each algebraic step in exact rational arithmetic on random systems, and Lemma 1 numerically |
| `main.pdf` (if present) | The paper. The proofs are in Appendix A |

## What to do

1. Install Python 3.9 or later, then the two packages:
   ```bash
   pip install numpy scipy
   ```
2. Run the script from this folder:
   ```bash
   python check_proofs.py
   ```
   Each check prints PASS or FAIL. The last line is "All checks pass." when every check passes.
3. Read `PROOFS.md`. For each statement, answer three questions:
   1. Are the assumptions complete?
   2. Is each step of the proof correct?
   3. Is the statement new, as far as you know, or is it in the literature?
4. Look at the "Point to check" in Section 3 (Lemma 1). It is the step that needs the most care. Proposition 4
   (Section 3b) uses the same step.
5. Write your answers in a short text or in comments on `PROOFS.md`. Send them back.

## What the script proves and what it does not prove

- The script catches an error in a formula or a sign. It does not replace the proofs.
- Parts 1 to 3 are exact. An identity passes only if the difference is exactly 0 in rational arithmetic.
- Part 4 (Lemma 1 and Proposition 4) is numerical, in floating point, on 900 random cases. A pass means "no
  counterexample found".
- Section 5 of `PROOFS.md` lists the statements of the paper that are NOT proofs (numerical results). Do not check
  them as proofs.
