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
- 2026-12-30, 11:15 UTC: the weekly limit stopped the run on 2026-12-29. Resumed after the reset. Scouts 741-760 done: 0 KEEP.
  Scouts 781-800: 5 reports exist (0 KEEP), 15 run now. Critics E2, E3 and E4 run now.
- **Critic E1: ALIVE, 35 % inside paper K.** 722, 701 and 710 are ONE theorem with an exact identity: the loss of any causal
  law-keeping recoding is the sum of D(past) over its switches into disagreement. The words "every past" must be "almost every
  past". In discrete time with a + b > 1 the rule is different. The certificate of 722 is only a remark.
- **My check of the identity:** proof done again by hand (it holds). Simulation in continuous time with a nonlinear adapting
  pathway (`own_checks/c722_identity_continuous.py`): 4 of 4 cases agree within the noise, with D of one sign and of two signs.
