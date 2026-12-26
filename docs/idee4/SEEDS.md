# 200 starting angles, all from our base

## A. Theorem 4: generalise it
301 Theorem 4 for vector signals (two or more inputs with their own causal garblings): when can a cell drop one input entirely?
302 Theorem 4 for vector outputs or a viability that reads several outputs at once: a matrix version with positive-real functions
303 A quadratic viability (variance of the target): exact necessary and sufficient condition, not only the residue form for linear systems
304 Garblings with a fixed delay cost or a maximum memory: how much memory does the witness filter need before bits become wasted?
305 First-order (cheap, biochemical) garblings only: the condition when the cell can only build low-pass filters, not all-pass ones
306 Minimum number of species needed to build the all-pass witness as a mass-action network: a cost of forgetting
307 A quantitative Theorem 4: a lower and upper bound on the FRACTION of wasted bits from the depth of the negative part of Phi
308 Location of the real zero versus the signal rate: closed form of the wasted fraction for one real zero and a two-exponential signal
309 Time-varying (periodic) signals and Floquet pathways: Theorem 4 with a circadian or cell-cycle background
310 Non-stationary viability: a single decision at a deadline T instead of a steady state. Does the calm A/B split survive?
311 Theorem 4 for discrete events (Poisson arrivals of ligand, point-process garbling by thinning): which molecules can be ignored?
312 Garbling by thinning receptors (fewer receptors) instead of filtering: relation of our |H|<=1 class with receptor number
313 Non-Gaussian signals (telegraph on/off environments): is every bit still needed for a linear pathway? Build a counterexample or a proof
314 Nonlinear pathway with a non-Gaussian signal: the smallest departure from Proposition 5 that creates wasted bits
315 Second-order Volterra term: perturbation theory of the calm A/B label for a weakly nonlinear pathway
316 Robust version: Theorem 4 when the signal spectrum is only known to be in a class (completely monotone with a rate band)
317 Theorem 4 on networks in space: a filter in space and time (gradient sensing along a cell), spatial wasted bits
318 The converse design problem: given a signal, which pathway of n steps uses every bit with the lowest heat?
319 Feedback through the environment (the action changes the signal, as in run-and-tumble): closed-loop version of Theorem 4
320 The relation of Phi(t) with the Nevanlinna-Pick problem: how many finite measurements decide calm A/B with certainty?

## B. Why incoherence is calm B in only 28 %: explain our own result
321 A closed formula for calm B in an incoherent feedforward loop from amplitudes and time constants of the two arms, tested on K1
322 The ordering rule: calm B if the faster arm is the weaker one? Find the smallest two-path rule that predicts the K1 labels
323 Why metabolism: does mass conservation (moieties such as ATP+ADP, NAD+NADH) force real zeros? Conservation laws and zeros
324 Reversible reactions and product inhibition as the source of the negative path in glycolysis models
325 Stoichiometric coupling (cofactor use at two places of a pathway, turbo design of glycolysis) as a generator of calm B
326 Does thermodynamic distance from equilibrium of the reactions on the path predict calm B? Use the eQuilibrator prices
327 The statistics of random Jacobians: expected fraction of real right-half-plane zeros in random sparse stable matrices versus our 25.9 %
328 Relative degree and pathway length: how the calm B fraction grows with the distance from input to output in K1
329 Input-output pairs in the same model share zeros: transmission zeros of the whole model, and "hub" species that create them
330 Predict calm B from the sign of the steady-state gain and the sign of the first response only: how many pathways are left?
331 Calm B and control coefficients of metabolic control analysis: link K(0) and K(inf) signs with flux and concentration control theorems
332 Summation and connectivity theorems of metabolic control analysis extended to K(lambda) at each lambda: a new identity?
333 Is calm B a mark of allosteric regulation? Compare models with the regulation removed
334 Inverse response (undershoot) of metabolites after a glucose pulse in real metabolomics data versus the K1 prediction
335 Evolutionary view: random networks selected for homeostasis get more or fewer real zeros than unselected ones
336 The effect of enzyme saturation on the zero: when does Michaelis-Menten saturation move a zero across the axis?
337 Time-scale separation and quasi-steady-state reduction: does model reduction create or remove calm B labels?
338 Structural (parameter-free) calm B: which stoichiometric networks have a real zero for ALL rate constants?
339 Structural calm A: which networks can never have a real zero, beyond negative feedback? A sign-pattern theorem
340 Cancellation of poles and zeros: conserved pools make hidden modes, and what they do to the information

## C. A measured calm B: find the first real one
341 Glucose pulse in yeast: ATP and glycolytic intermediates undershoot. Open time-series metabolomics with fine sampling
342 *E. coli* glucose upshift or pulse metabolomics in seconds: inverse responses against the calm B list of our models
343 Red blood cell 2,3-BPG and ATP time courses: the Holzhutter model is calm B in many pathways. Is there open data?
344 Calvin cycle light steps: induction and overshoot of metabolites, open leaf time courses
345 Photosynthesis chlorophyll fluorescence or gas exchange with light steps: inverse response of assimilation or stomata
346 Stomatal conductance "wrong-way response" to humidity steps: a famous inverse response. Is it calm B, and what bits does it waste?
347 Insulin or glucagon and hepatic glucose: inverse response in clamp data that is open
348 Glucose-insulin minimal model with open CGM and meal data: sign of K(lambda) from glucose to insulin
349 Baroreflex: heart rate and pressure with open spontaneous or step data (PhysioNet), sign of the kernel across lambda
350 Respiratory CO2 response: inverse or biphasic ventilation responses with open data
351 Pupil light reflex with white-noise light: kernels are measurable, and the ipRGC path adds a slow arm
352 Postural control and balance: non-minimum phase plant, open force-plate data. What does the nervous system waste?
353 Zebrafish or fly optomotor with white-noise visual motion: behaviour kernel, open data
354 *C. elegans* salt or odour chemotaxis neurons (ASE, AWC, AWA) with pulses: open calcium kernels
355 *C. elegans* AFD temperature kernels: biphasic response functions, open data
356 *Drosophila* larva with optogenetic white noise (reverse correlation of turning): behaviour kernels, open data
357 *Drosophila* olfactory neuron kernels with natural plume input (white-noise odour), open data
358 Auditory nerve and cochlear nucleus reverse correlation: open sets, oscillating signals and the phase rule of Corollary osc
359 Plant calcium or root gravitropism kernels: a step response that first goes the wrong way
360 p53, Hes1, Smad or Wnt dynamics after steps in single cells: open traces with incoherent feedforward (Smad, Wnt)

## D. Use the signal that matters: natural statistics
361 Natural signals are the missing half: measured autocovariances of ligand signals in tissue, and whether they are calm
362 Glucose in humans (open CGM data): is the daily glucose signal calm or oscillating, and which pathway needs which bits?
363 Hormone pulses (cortisol ultradian, LH, growth hormone): an oscillating signal. Use Corollary osc on glucocorticoid models
364 Kolodkin 2013 cortisol model is calm B (12 pathways) in K1: does the ultradian rhythm fall in the wasted region?
365 Light for plants (measured PAR under clouds and leaves): spectrum plus photosynthesis model gives wasted bits
366 Temperature series for ectotherms and thermosensing pathways
367 Nutrient fluctuations in the gut or ocean around a bacterium: calm or not, from open tracks or simulation of plumes
368 Turbulent odour plumes: is the odour concentration along a FIXED point calm? Open plume data against K7 (moving flies)
369 Natural sounds and modulation spectra with the auditory nerve: do natural sounds fall in the wasted region?
370 Natural movies and the retina: S1R found waste because cells remove the mean. What if the viability is contrast change?
371 Calcium oscillations as signals: decode with CaMKII, NFAT models of BioModels, wasted bits by the phase rule
372 Heart-beat driven signals (shear stress, stretch) to endothelial pathways: one oscillating mode at 1 Hz, phase rule
373 Circadian entrainment by natural light: which bits of the light signal does the clock waste?
374 Yeast in natural stress sequences: correlated stresses and the Hog1/Msn2 kernels
375 Bacterial signals from own motion: run-and-tumble with rotational diffusion plus persistence, when does the signal stop being calm?

## E. How many bits are wasted: numbers, not labels
376 Use the SDP to compute the wasted FRACTION for all 1230 calm B pathways of K1 under a common worst or typical signal
377 The worst calm signal for each pathway: a max-min problem, the largest fraction that can ever be wasted. A universal bound?
378 Conjecture: the wasted fraction for a calm signal and a single real zero is at most some constant. Prove or break it
379 The price of the wasted bits in ATP for the priced reactions of K1p
380 Trade-off curve viability versus bits, e_C(delta), as a universal curve: is (1-delta)^2 a bound for all calm A pathways?
381 Prove or disprove: e_C(delta) >= c (1-delta)^2 with the best c for one decay rate. Paper E has 2.5 % numerically
382 Bits per molecule: the smallest receptor number that keeps the viability within delta, from the E optimum
383 Ranking pathways by "robustness to noise": calm A pathways lose viability with any noise, calm B may gain. Predict which
384 Noise that helps: in calm B a causal garbling RAISES the viability. Find a biological pathway where added filtering improves the function
385 A design rule for synthetic biology: which extra step increases the viability in a calm B pathway, from Theorem 4 witness
386 Information versus timing: a wasted bit in frequency terms. Which frequency bands are wasted, and are they fast or slow?
387 The learning rate and transfer entropy versions of the wasted fraction: do they agree in sign with the Theorem 4 label?
388 Rate-distortion of the calm B pathways: is there a phase transition in the optimal filter when delta grows?
389 Wasted bits with finite cell life: the information cost to learn that a bit is useless
390 A dimensionless number for wasted bits from a step response (undershoot area over total area), exact bound

## F. Chemotaxis: go deeper than paper E
391 *E. coli* drift limit: motor passes 42 % of the bits. Why does one motor lose so much, and do several flagella recover it?
392 Prediction of the drift speed from the information per stage against measured drift speeds in open data
393 Steep gradients: beyond the shallow-gradient form, does receptor saturation create wasted bits (E6b shows 0.42 at 8 per mm)?
394 Fold-change detection and logarithmic sensing: Weber law as a garbling that is free? Our classes with scale invariance
395 Adaptation time variation between cells (open FRET data): does each cell keep the optimum for its own run time?
396 *V. alginolyticus* and *P. putida* (K3): a testable prediction, bits wasted only if the kernel is 2-3 times slower. Open kernels?
397 Marine bacteria with short runs in nutrient pulses: when does speed noise make bits useless?
398 Sperm chemotaxis: helical swimming gives an oscillating signal and a known kernel. Phase rule of Corollary osc
399 Eukaryotic gradient sensing (Dictyostelium): spatial and temporal bits, which are wasted? Open data on LEGI kernels
400 Chemotaxis with two attractants: which bits does a cell drop when signals conflict (theorem for two inputs)?
401 pH, temperature or oxygen taxis of *E. coli* with inverted responses (Tar/Tsr balance): sign changes with adaptation level
402 Thermotaxis of *E. coli*: the response inverts with methylation. A natural calm B?
403 The behavioural estimate 0.66: what part is lost in the motor, what in rotational diffusion, using our stage analysis
404 Chemotaxis kernel of *R. sphaeroides*, *B. subtilis* or *S. meliloti*: an inverted or two-cluster system with two arms of opposite sign
405 Optimal kernels: the best E. coli kernel under a heat price. Is the measured biphasic kernel the optimum?

## G. The price: paper J and T4, T5
406 A tight price for used information: replace the learning rate with a quantity whose bound is reached. Which one?
407 T5 says U_C <= chemical entropy production is false. Find the correct inequality (with a kinetic factor), or the exact worst case
408 A thermodynamic uncertainty relation for the used flow: precision of the viability costs heat
409 Which networks come close to the bound U_C = q_X? Study the top 0.1 % of our one million networks: a design principle
410 Measured heat of whole cells (Gibbs dissipation limit) as a ceiling for the used bits per second of *E. coli* and yeast
411 The cost of the adaptation energy in chemotaxis (SAM use) against the used bits: number from known rates
412 Kinetic proofreading as used information: bits, heat and the U_C formula on a known network
413 Price for a calm B pathway: does garbling the wasted bits save heat? Compute the heat with and without the witness filter
414 Speed limits: used flow versus response time, a trade-off in our random networks
415 U_C for a non-scalar Markov environment: does the static formula break, and does U_C become more than a yes/no gate?
416 U_C with a tolerance delta on the viability (paper J says "we did not test it"): does it give U_C a real rank?
417 Fitness in evolving agents: "more used information does not generalise better". Explain it with specialisation, a theorem or a test
418 Landauer cost of forgetting: calm B pathways that drop bits must erase them. Is a causal filter free in heat?
419 Used information in growth: Kelly bets with a sensor. U_C against the growth-rate value of information (exact inequality)
420 Horizon effect: used information for viability at a horizon T, and the smallest T at which a bit pays its heat

## H. Our agents: paper D and first-passage times
421 The forager threshold is 11 % below the geometric prediction. Derive the correct threshold with a renewal theory
422 F_free as a function of speed: a closed formula for the blind forager (encounter rate theory), explains 30 % and 3 %
423 Phase transition in the forager: is the semantic threshold a true transition? Finite-size scaling on the existing outputs
424 The viability of a blind agent as a universal baseline: Levy or ballistic search gives F_free in other agent models
425 The value of information curve of the forager is a plateau then a drop: predict the plateau from first-passage theory
426 The Kuramoto agent: analytic theory of the shift of the critical coupling by an agent with zero information
427 F_free measured in real organisms: mutants without sensors (non-chemotactic bacteria, blind flies) in open data
428 F_free for *E. coli*: cheA/cheY mutants against wild type in open swimming or colonisation data. How much needs information?
429 F_free of plants or animals: anosmic or blind mutants and survival or foraging, from open data sets
430 A viability gain that needs information, by gene knock-out fitness data (RB-TnSeq, Keio) for sensors: sensor genes by condition
431 First-passage times of a cell with a sensor: an exact formula for the exit time in our linear homeostat (S3: 3.5 times longer)
432 The time after which a scrambled agent dies: observational versus interventional semantic information, scaling law
433 Semantic information of a population: when one member senses and others follow. F_free of followers
434 Ageing or death as a loss of used information: S3 homeostat with a decaying sensor, compared with open mortality curves
435 G: the transfer entropy bound fails after the first step in 16 %. Characterise exactly when, and give the correct bound

## I. The retina, brain and S-phase data on our disk
436 Retina: the viability should be prediction of the future stimulus, not tracking. Predictive information with the measured kernels
437 Retina: transient cells waste bits of natural movies only by mean removal. Predict which ones waste bits of eye-movement signals
438 Marmoset parasol versus midget: the phase rule for flicker frequency, against known temporal sensitivity
439 Same retina cells with white noise and natural movies: does the kernel change so that every bit counts in the natural case?
440 Allen Barcoding: the neurons that remove the mean grow from 17 % in LGd to 32 % in high areas (post hoc). Confirm in another open set
441 Hierarchy of the mouse visual system: the time scale and the real zero of K(lambda), in the Allen Neuropixels sets
442 Kernel zeros of LGN lagged cells: a known neuron class with a delayed response. Calm B in the brain?
443 ON-OFF incoherence in the retina as an incoherent feedforward loop: the two-arm formula of group B on real cells
444 Adaptation of the kernel with contrast: does the zero of K(lambda) move? Open contrast adaptation sets
445 Efficient coding theory predicts biphasic filters at high SNR: derive that efficient coding implies calm B, a theorem that links two fields
446 Predictive coding or whitening filters are non-minimum phase or not: a classical theorem says causal whitening is minimum phase. Consequence for wasted bits
447 Population of cells: single cells waste bits, but the pair ON+OFF does not. Test on simultaneously recorded cells
448 Spike history effects: does refractoriness create or remove wasted bits in our recorded cells?

## J. Yeast, E. coli and mammalian traces on our disk
449 Sfp1 with H2O2: the one candidate. Is there an independent open data set (other lab) that repeats the early nuclear entry?
450 Sfp1, Msn2 and Dot6 together: the pair of factors as two arms with opposite signs. Does the cell use the difference?
451 Granados yeast data: which pairs of factors carry redundant bits? Theorem for a vector output on real data
452 Decoding downstream of Msn2: promoters as filters. Which promoter wastes which bits of Msn2 pulses?
453 NF-kB: poly(I:C) and the low dose of Pam3CSK4 differ. The kernel versus dose, nonlinear Volterra view
454 ERK with random light: improve the fit with a nonlinear model (LN) and ask the question again with Proposition 5
455 ERK pulses to gene expression (Fos, Fra1): incoherent feedforward with a slow arm, open data
456 Cell-cycle dependence (K4c): the kernel changes with the phase, periodic garbling theory of seed 309
457 Mother machine growth under nutrient shifts: ppGpp and ribosome allocation overshoot. Is the growth response calm B?
458 *E. coli* nutrient upshift: the growth rate and ribosome fraction respond with undershoot. Open shift data and a growth-law model
459 Bacterial antibiotic response: growth and survival with periodic doses, oscillating signal and the phase rule
460 Heterogeneity: distribution over single cells of the real-zero position as a new measurable phenotype, with a hierarchical fit

## K. Fitted models, parameters and experiments design
461 SalazarCavazos EGFR model: 2768 robust calm B pathways. What mechanism, and what is the experiment that shows it?
462 The parameter-free part: a semialgebraic certificate that a pathway is calm B for all parameters in a box (sum of squares)
463 Optimal experiment to decide calm A or B with the fewest samples: input design (steps, pulses, chirps), power analysis for real noise
464 A statistical test for a real zero from a noisy step response, with correct error rates (the missing tool that broke K2, K4, K8)
465 A non-parametric confidence band of K(lambda) from noisy single-cell data: Laplace transform is easy at high lambda, hard at low
466 The Laplace transform at one lambda can be measured directly: an exponentially decaying input. Design a "one-shot" experiment
467 Bayesian sieve: probability of calm B for each pathway with parameter priors from BRENDA and SABIO-RK
468 Sloppy models: does the sign change follow the stiff or the sloppy directions in PEtab?
469 Whole-cell or large kinetic models (yeast, *E. coli* k-ecoli457, Millard 2017): calm B in one well-tested big model with validation data
470 Drug targets: in a calm B pathway, slowing one enzyme can raise the output. List predictions for known inhibitors
471 Disease variants: red blood cell enzyme deficiencies move the zero. Holzhutter model with known mutants
472 Compare species: the same pathway (glycolysis) in yeast, *Trypanosoma*, red cell, *L. lactis* models. Is calm B conserved?
473 Plant models (Calvin cycle, Arnold 2011 family of models): do all published versions agree on calm B?
474 Model pairs that explain the same data but differ in the calm label: a use for our test as a model selection tool

## L. Neighbour theories that our theorem can reach
475 Fundamental limits of control (Bode integral, waterbed) for non-minimum phase plants: the exact link with wasted bits
476 The good regulator and internal model principle: a pathway that uses every bit must contain a model? With calm signals
477 Fold-change detection and adaptation theory (perfect adaptation has a zero at s=0): the boundary case of calm B, with integral feedback
478 Antithetic integral feedback: real zeros, noise, and what bits an adapted circuit drops
479 Information bottleneck: when is the bottleneck solution causal, and does it agree with our viability optimum?
480 Fluctuation-response: get K(lambda) from spontaneous fluctuations without any input, a new way to use open single-cell data
481 Fluctuation-dissipation violation and calm B: must a passive (equilibrium) system be calm A? A theorem with reciprocity
482 Theorem idea: a system in detailed balance, input and output conjugate, has a completely monotone response, so every bit counts. Calm B costs energy?
483 The minimum dissipation needed for a real zero in the right half plane: a thermodynamic cost of an inverse response
484 Active matter and Markov chains: cycle affinity needed for non-monotone responses, link with known bounds on oscillation coherence
485 Causal emergence or coarse graining: which macrovariables keep the calm label?
486 Data processing in cascades: calm B at one stage and calm A at the output. Rules of composition for stages
487 Population coding by cell-to-cell variability: many cells with different zeros, does the tissue use every bit?
488 Collective sensing (quorum, tissue averaging) as a causal garbling with |H|<=1: when is averaging free?
489 Economics or ecology of attention: species that ignore cues. Calm B in population dynamics models (predator-prey, stage-structured)
490 Ecosystem models: press perturbation versus pulse, inverse responses in food webs (known sign reversals), with our sieve code
491 Epidemic models: incidence response to contact changes, does a policy signal with a real zero waste information?
492 Climate or carbon cycle box models with inverse response: does a known zero make early signals misleading? Only if our theorem is needed
493 Pharmacology: tolerance and rebound models (indirect response, feedback) are they calm B? Dosing frequency that wastes drug
494 Gene regulatory networks (E. coli, yeast motifs): incoherent feedforward loops with measured parameters, how many are calm B?
495 Neuromodulator or synaptic short-term plasticity (facilitation plus depression): two arms of opposite sign, which spikes are wasted?
496 Immune T cell receptor adaptive kinetic proofreading: incoherent limited signalling, antagonism as wasted or harmful bits
497 Morphogen dynamics (Shh, BMP) with temporal adaptation: which part of the time course does the cell not need?
498 Developmental timing: decision at a deadline with integrated signal (seed 310) and open single-cell fate data
499 A short synthesis: one measurable number for "how much of its information a cell uses", with a table over all known pathways
500 The strongest single experiment that a wet lab could do to test Theorem 4, with a full protocol and simulated power
