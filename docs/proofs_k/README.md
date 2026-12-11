# Check of Theorem 4 (niche K)

**Nota in italiano.** Questa cartella contiene la dimostrazione completa del Teorema 4 di `docs/K.md` e uno script che
la controlla. Il testo è in inglese. Bastano Python 3 e i pacchetti numpy e scipy. Lo script dura circa un minuto.

| File | What |
|---|---|
| `PROOFS.md` | Theorem 4, the lemma it needs, and Corollaries 4.1, 4.2 and 4.3, each with its full proof |
| `check_theorem4.py` | 11 numerical checks: the representation of Lemma 1, the cases (a′) and (b), the three corollaries |

## What to do

1. Run `python check_theorem4.py`. Each check prints PASS or FAIL. The last line is "All checks pass." when every
   check passes.
2. Read `PROOFS.md`. For each statement, answer three questions:
   1. Are the assumptions complete?
   2. Is each step of the proof correct?
   3. Is the statement in the literature?
3. Look at the "Points to check" in Section 2. Lemma 1 (iv) carries the new part (a′).

The checks are numerical, in floating point. A pass means "no counterexample found". It is not a proof.
