390 | FIRE | Undershoot area ratio cannot bound wasted bits, only undershoot depth bounds the gain (sup V(H) - V(1) <= 2U, two lines) | Middleton/Vidyasagar undershoot limits (https://www.bohrium.com/paper-details/on-undershoot-and-nonminimum-phase-zeros/812354016859127809-2478, search only) | theory | 3% | novelty 1, fit 4, feasibility 5, interest 2.

391 | FIRE | Motor noise private to each motor averages only partly, E7 already gives 0.42 (1) and 0.60 (4), limit 0.95 | Mears 2014 (https://elifesciences.org/articles/01916, search only) | theory, no open multi-motor stimulus data found | 4% | novelty 1, fit 3, feasibility 3, interest 2.

392 | FIRE | Stage information rates cannot predict E. coli drift speed: independent noise changes bits, not linear mean drift, the bound test is Mattingly's | [Mattingly 2021](https://arxiv.org/abs/2102.11732) | theory, drift data not found | 3% | novelty 1, fit 2, feasibility 2, interest 2.

393 | FIRE | Saturation gives no wasted bits for Gaussian signals (Prop. 5), E6b's equal drop of rate and drift is likely an on/off gain effect, a remark for paper E | [closest](https://arxiv.org/abs/2508.21220) (search only) | theory + 1 h PWS | 8 % | novelty 2, fit 4, feasibility 5, interest 2.

394 | FIRE | Weber law/FCD as free garbling: by definition for a constant scale, false for other bits (our log-sensing E. coli: all bits count), nonlinear case is Proposition 5's corollary | Shoval et al., FCD and scalar symmetry (https://www.weizmann.ac.il/mcb/alon/sites/mcb.UriAlon/files/shoval-foldchangedetectionandscalarsymmetry.pdf, search only) | theory | 3 % | novelty 1, fit 3, feasibility 4, interest 2.

395 | FIRE | Each E. coli cell has the adaptation time optimal for its own run time | https://arxiv.org/pdf/1511.08230 (search only) | no open paired data found, our theorem gives calm A for every adaptation time, so it does not belong | 3 % | novelty 2, fit 1, feasibility 1, interest 3.

396 | KEEP (small) | Reversing swimmers waste bits iff response lag exceeds about run time, K3-1 flips at tau1=0.22 s (post hoc) | https://arxiv.org/html/1011.3278 (search only, marine step-response page bot-blocked) | theory, open kernel data not found | 15% | novelty 2, fit 5, feasibility 2, interest 3.

397 | FIRE | Independent speed noise cannot make bits useless in calm swimmers (trivial corollary) | https://pmc.ncbi.nlm.nih.gov/articles/PMC4317561/ (search only) | theory | 2% | novelty 1, fit 3, feasibility 5, interest 2.

398 | FIRE | Sperm phase error implies wasted bits: degenerate (near-periodic signal, threshold ~1 degree at assumed noise, trivially exceeded, theory's assumptions barely hold) | [Jikeli 2015](https://www.nature.com/articles/ncomms8985) (search only) | theory, no open data found | 3% | novelty 1, fit 2, feasibility 2, interest 2.

399 | FIRE | Linear LEGI with a faster activator wastes no spatial or temporal bit, calm B needs a slow activator or over-adaptation (one line from Theorem 4) | https://www.nature.com/articles/ncomms6367 (search only) | theory, no open kinetic data found | 6 % | novelty 1, fit 4, feasibility 4, interest 2.

400 | FIRE | Conflicting attractants make E. coli drop or waste bits: collapses to our scalar case (one velocity, shared adaptation), two-input theorem is textbook | https://pmc.ncbi.nlm.nih.gov/articles/PMC2838042/ | no open mixed-step data found | 5% | novelty 2, fit 4, feasibility 2, interest 2.

401 | FIRE | Opposite Tar/Tsr signs give no wasted bits: with input only in free energy, K has one sign, this is our lemma restated, thermotaxis is in 402 | https://onlinelibrary.wiley.com/doi/10.1111/mmi.12070 (search only) | theory, no open pH traces found | 5% | novelty 1, fit 4, feasibility 3, interest 2.

403 | FIRE | Split of the 0.66 gap into motor and rotational diffusion: rotational diffusion is in the bound, so it is not a loss | Mattingly et al., search only (https://arxiv.org/abs/2407.07264) | data: joint per-cell openness not checked | 3% | novelty 1, fit 4, feasibility 2, interest 2.

404 | FIRE | Step-response area opposite to first response makes chemotaxis calm B | https://nemenmanlab.org/~ilya/images/4/47/Rao-etal-08.pdf (search only) | no open traces found | 7% | novelty 2, fit 3, feasibility 1, interest 3.

405 | FIRE | Biphasic E. coli kernel maximizes drift under a heat price. Known. For an exponential signal, the drift depends only on K(lambda) | Tjalma et al. https://arxiv.org/pdf/2301.03964 (search only) | theory | 3 % | novelty 1, fit 2, feasibility 2, interest 3.

406 | FIRE | Price q>=l+l^2/F (conditional Fisher) beats T4 and is exact for one-variable sensors, but is a corollary, only a paper J paragraph | https://arxiv.org/abs/2504.09981 (also https://arxiv.org/html/2512.24877v1) | theory | 5% | novelty 1, fit 4, feasibility 5, interest 2.

408 | FIRE | Claim: U_C limits the viability gain, so precision costs heat. False: U_C < 0 in 48 of 1388 helpful systems, and blind stiffness gives precision at almost no heat. The rest is a one-line corollary | https://arxiv.org/abs/2504.09981 | theory | 3% | novelty 1, fit 3, feasibility 1, interest 2.

409 | FIRE | U_C/q_X near 1 is the textbook limit of a fast, nearly reversible linear sensor, not a network design principle (same limit as report 407) | [Sensory capacity](https://arxiv.org/abs/1509.02111) (search only) | theory | 4% | novelty 1, fit 4, feasibility 5, interest 2.

410 | FIRE | Whole-cell heat limit caps used bits/s: ceiling about 1e8 bit/s against 0.01 measured, so it cannot fail, our results unused | https://arxiv.org/abs/2407.07264 | heat tables (Niebel 2019), access not checked | 2 % | novelty 1, fit 2, feasibility 5, interest 1.

411 | FIRE | SAM adaptation cost far exceeds the used bits' price (about 10^6-fold by hand, depends on gradient) | Sartori et al. 2014 (https://arxiv.org/pdf/1404.1027, search only) | theory, published rates | 3% | novelty 1, fit 2, feasibility 5, interest 2.

