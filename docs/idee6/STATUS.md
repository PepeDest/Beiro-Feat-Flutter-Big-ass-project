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
- 2026-12-30, 11:40 UTC. **Critic E4: C1 for general monotone signals is DEAD as new (10 %).** Battaglini and Lamba 2019,
  Proposition 2, gives the transfers. I read the page: finite Markov types, dominance, allocation monotone along all histories,
  "only sufficient". The exact on/off rule (722 with the identity of E1) is not there: 30 to 35 %. Not opened: Battaglini 2005,
  Battaglini and Coate 2008 (two types). Open them before the theorem goes into paper K.
- **Critic E2:** 706, 707 and 720 DEAD. 704 ALIVE 30 % (noisy on/off sensor, line f >= q(1-q), "only if" not proved). C1 needs no
  Markov property (corollary with the chain of pasts).
- **800 (deletion, y <= x):** proof done again by hand, it holds. My exact dynamic program agrees (`own_checks/c800_deletion.py`): 0 gains
  in 720 cases of the class. The other half ("deletion helps a saturating pathway") lives mostly at one fixed read time. Critic E5
  examines it.
- Waiting: critics E3 and E5, scouts 791 and 792, `index_4.md`.
- 2026-12-30: round closed. E3 and E5: 703, 711, 717, 718 and 800 DEAD as steps, kept as remarks (step C7). A third seed of the 722 check: 1188 of 1188 agree (8610 in total). Result: `docs/IDEE_2026-12-30.md` and phase 12 of the roadmap.
