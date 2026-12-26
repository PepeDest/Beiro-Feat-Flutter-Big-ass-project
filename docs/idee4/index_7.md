434 | FIRE | Sensor decay in S3 fits any rising mortality curve, so tests nothing; Theorem 4 unused | [Karin 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6889273/) (search only) | theory; no joint sensor-survival data checked | 3% | novelty 2, fit 1, feasibility 2, interest 2

435 | FIRE | Data processing gives TE_t <= I(Y_t;Z_t\|X_t). DT assumes a decoder with full sensor memory, which the fixed agent lacks. The result is one line, not a roadmap item. A remark can close G4. | Fox-Tishby https://arxiv.org/pdf/1606.01947 (search only) | theory | 5% | novelty 1, fit 4, feasibility 5, interest 2

436 | FIRE | Predicting s(t+tau) only reweights K(r) by r^tau: for calm signals no calm A kernel changes, and predictive information itself cannot rise under filtering. | Temporal prediction in retina, search only (https://www.nature.com/articles/s41467-026-77399-y) | theory (data on disk, underpowered) | 3% | novelty 1, fit 3, feasibility 4, interest 2

437 | FIRE | S1R already ran eye-movement movies; drift-only labels follow from the kernel (Corollary 4.1d) | Karamanlis 2025, search only (https://retina.uni-goettingen.de/wp-content/uploads/2024/12/Karamanlis_etal_2024_Nature.pdf) | theory/data on disk | 5 % | novelty 1, fit 4, feasibility 3, interest 2

438 | FIRE | Parasol waste flicker bits below midget frequency (Corollary 4.2). Pure flicker: trivial; broadband: free lambda. Parasol/midget difference already seen (S1R). | pmc.ncbi.nlm.nih.gov/articles/PMC1189140 (search only) | no open phase/behaviour test found | 4 % | novelty 2, fit 4, feasibility 2, interest 2

439 | FIRE | Natural movies make each retina kernel use every bit: unlikely, small effect, viability chosen; w_v=Cov(spike,later signal) needs no kernel, only an S1R robustness line | https://www.eneuro.org/content/13/5/ENEURO.0060-26.2026 (search only) | data on disk (Karamanlis-Gollisch) | 6% | novelty 2, fit 4, feasibility 4, interest 2

440 | FIRE | Mean-removing neurons grow from LGd to higher areas. Theorem 4 unused; label confounded with noise. | O'Shea 2025 (https://pmc.ncbi.nlm.nih.gov/articles/PMC11850277/) | No second set found | 5% | novelty 1, fit 2, feasibility 2, interest 2

441 | FIRE | 1/λ* grows along the mouse visual hierarchy. Too few calm B units; λ* mixes delay and lobe balance | https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1012355 (search only) | https://dandiarchive.org/dandiset/000563, already used | 3% | novelty 3, fit 4, feasibility 1, interest 2

443 | FIRE | ON-OFF retinal input follows the two-arm rule. Crossover inhibition adds with the same sign (push-pull), so no zero. | [Neuron 2016](https://www.cell.com/neuron/pdf/S0896-6273(16)30004-6.pdf) (search only) | theory; no open ON-block data found (one search) | 4 % | novelty 2, fit 3, feasibility 1, interest 2

444 | FIRE | Contrast adaptation moves or creates the zero of K(lambda); gain plus speed cannot, only lobe balance, a known effect | [Liu–Gollisch 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4521887/) | [Dryad](https://datadryad.org/dataset/doi:10.5061/dryad.7r7n7) (search only) | 7 % | novelty 2, fit 3, feasibility 2, interest 2

446 | FIRE | A minimum-phase causal whitener, and optimal prediction of a calm signal in white noise, are calm A. All-pass keeps information but flips the label (textbook) | https://www.researchgate.net/publication/2792306 (search only) | theory | 4% | novelty 1, fit 3, feasibility 5, interest 2

447 | FIRE | An ON+OFF pair removes each cell's wasted bits: false for mirror pairs, since Phi only doubles | https://pmc.ncbi.nlm.nih.gov/articles/PMC10016624/ (search only) | theory; S1R retina data too thin | 3% | novelty 1, fit 3, feasibility 2, interest 2

448 | FIRE | A stable spike-history loop cannot change a cell's calm A/B label (feedback moves no zeros; our motif lemma covers this) | https://pmc.ncbi.nlm.nih.gov/articles/PMC4970242/ (search only) | theory | 3% | novelty 1, fit 3, feasibility 4, interest 2

449 | FIRE | Another lab sees the early Sfp1 nuclear entry under H2O2 | [Marion 2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC521938) (search only) | no independent open time course found ([our source](https://datashare.ed.ac.uk/handle/10283/2901)) | 3% | novelty 2, fit 4, feasibility 1, interest 2

450 | FIRE | A weighted difference of Msn2, Dot6 and Sfp1 is calm B; any two unlike responses give this for some unmeasured weight. | Lin 2015 https://www.nature.com/articles/nature15710 | https://doi.org/10.7488/ds/2214 | 4% | novelty 2, fit 3, feasibility 2, interest 2

451 | FIRE | Pair redundancy is published, and the one-input vector theorem reduces to Theorem 4. Side note: the unused two-colour file can repeat the Mig1/NaCl label. | Granados et al. 2018 (https://pmc.ncbi.nlm.nih.gov/articles/PMC6003323) | https://doi.org/10.7488/ds/2214 | 3 % | novelty 1, fit 2, feasibility 4, interest 2

452 | FIRE | Some Msn2 promoters have calm B and waste bits; by hand, activating models are calm A by form, and K4b data already failed the fit | [Hansen & O'Shea 2015](https://elifesciences.org/articles/06559v2) | [Zenodo 2755026](https://zenodo.org/records/2755026), used in K4b | 4% | novelty 2, fit 3, feasibility 2, interest 3

453 | FIRE | NF-kB kernel sign changes with dose (Volterra). Step-only data cannot identify the kernel; dip is near noise; dose-moving zero is textbook | Yu and Sontag, https://arxiv.org/abs/2403.13862 (search only) | none that passes; no open pulse data found (from report 453.md) | 3% | novelty 1, fit 3, feasibility 1, interest 2

454 | FIRE | LN refit of K4a ERK leaves the label unchanged: for Gaussian input K_eff=cL, same zeros (Bussgang); pulse-input extrapolation is model choice | https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1011155 (search only) | data open, Zenodo 7808385 (per docs/K4.md) | 3% | novelty 1, fit 4, feasibility 2, interest 2

455 | FIRE | ERK-to-Fos/Fra-1 kernel is calm B (unlikely: it needs sustained ERK to push output below start) | Gillies 2017, https://pubmed.ncbi.nlm.nih.gov/29199017/ (search only) | https://doi.org/10.6084/m9.figshare.27047617 (search only; ERK not randomized) | 5% | novelty 2, fit 3, feasibility 3, interest 2
