# Round 6: state of the work (2026-12-29, 22:55 UTC)

- Scouts 701 to 740 are done: 11 KEEP (701, 703, 704, 706, 707, 710, 711, 717, 718, 720, 722), 28 FIRE, 1 without a report
  (736: a safety filter stopped the scout twice, and I do not try again). Scouts 741 to 800 start after the weekly reset
  (2026-12-30, 07:00 UTC): groups 741-760 (`index_2.md`), 761-780 (`index_3.md`), 781-800 (`index_4.md`).
- **722 (upgrade of step C1), my check:** for on/off Markov signals and any causal pathway, the copy is optimal for the mean
  covariance if and only if, after every past, "held on" minus "held off", weighted with exp(-(a+b)t), is not negative.
  I did the sufficiency proof again by hand. My linear programs agree in 7422 of 7422 random cases
  (`own_checks/c722_exact_rule.py`). In 709 of them one single step comparison is negative and the rule still holds.
- **Critics to start after the reset:** E1 = 722, 701, 710 (one theorem, and the overlap). E2 = 706, 707, 704, 720 (memory and noise).
  E3 = 717, 718, 711, 703. E4 = 719: does Pavan, Segal and Toikka 2014, or Renault, Solan and Vieille, already hold C1? Also
  715: is the exclusion of chemotaxis in `docs/idee5/critics/D2.md` wrong?
- 2026-12-29, 23:00 UTC: the user said to go on although the plan limit can end. Started now: scouts 741-780 and critics E1 to
  E4. Scouts 781-800 start when places are free. If the limit stops agents, start only the numbers with no report file.
- 2026-12-29: scouts 761-780 done, 0 KEEP. Scouts 781-800 started.
