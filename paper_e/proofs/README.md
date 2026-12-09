# Check of the proofs (paper E)

**Nota in italiano.** Questo pacchetto contiene i due teoremi del paper "Under causal interventions, every bit counts"
e uno script che li controlla. Il testo è in inglese. Il lavoro richiesto è sotto, nella sezione "What to do". Bastano
Python 3 e i pacchetti numpy e scipy. Servono le basi di analisi complessa (funzioni analitiche limitate nel
semipiano, principio del massimo modulo, funzioni esterne). Tempo stimato: 2–3 ore per leggere, circa 3 minuti per lo
script.

## Contents

| File | What |
|---|---|
| `PROOFS.md` | Theorems 2 and 3 of the paper, with each step |
| `check_proofs.py` | Checks each step numerically on the E. coli pathway and on random causal filters |
| `main.pdf` (if present) | The paper |

## What to do

1. Install Python 3.9 or later, then the two packages:
   ```bash
   pip install numpy scipy
   ```
2. Run the script from this folder:
   ```bash
   python check_proofs.py
   ```
   Each check prints PASS or FAIL. The last line gives the count. On our PC: 12 PASS, 0 FAIL.
3. Read `PROOFS.md`. For each theorem, answer three questions:
   1. Are the assumptions complete?
   2. Is each step of the proof correct?
   3. Is the statement new, as far as you know, or is it in the literature?
4. Look at the "Points to check". Step 3 of Theorem 2 and Steps 2 and 5 of Theorem 3 need the most care.
5. Write your answers in a short text or in comments on `PROOFS.md`. Send them back.

## What the script proves and what it does not prove

- The script catches an error in a formula, a sign or a factor. It does not replace the proofs.
- All checks are numerical, in floating point. A pass means "no counterexample found".
