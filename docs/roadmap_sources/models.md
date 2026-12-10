# Open data that can extend K1 (BioModels sieve) and J (price of a bit)

Date of the checks: 2026-12-10. "Checked" means that we opened the landing page, the API, or the licence page on
that date. A number with "(paper)" comes from a publication and is older. Scores: 10 = use it next, 1 = not useful.

Computations of ours that the table refers to:

- **K1+**: re-run the K1 sieve (load, steady state, stability, Jacobian, calm test) on more SBML models.
- **K1-osc**: a set of oscillating models (circadian, cell cycle, calcium), for the "unstable" branch or a limit-cycle
  version of the sieve.
- **K1-cross**: a second, independent check of a K1 model in another format or simulator (CellML, JWS, PEtab).
- **J-price**: a price for one bit in ATP or in J, from reaction free energies and from cell heat rates.
- **CRN**: realistic priors for the random chemical reaction networks (stoichiometry, sizes, rate constants).

## 1. Mechanistic models

| Resource | URL | What it holds, size | Format | Licence, bulk terms | API | Use for us | Score |
|---|---|---|---|---|---|---|---|
| BioModels, non-curated branch | https://biomodels.org (search facet `curationstatus:Non-curated`) | Checked by the search API: 1717 non-curated entries, 1474 of them SBML, 676 with the tag "ODE model" (327 constraint-based). The whole database: 2813 entries with a curation status (1096 curated, 1717 non-curated) | SBML (L2/L3), some COMBINE, Python, MATLAB | CC0 (checked on biomodels.org/termsofuse) | REST: `biomodels.org/search?format=json`, `/model/files/<id>`, `/model/download/<id>`, `sha256sum` per file (already used by K1). FTP releases stop at 2023-09-13 | K1+: about 600 to 700 more ODE models with the same code and the same SHA-256 rule. Expect lower quality: no curator check, more models without a steady state or without kinetics | **9** - same format, same API and same licence as K1, so this doubles the sample at nearly zero cost |
| BioModels, path2models | https://biomodels.org/path2models | About 140 000 models generated from KEGG/MetaCyc/BioCarta (paper, 2013). Kinetics are generic (modular rate laws with default parameters) | SBML | CC0 | FTP archives | Not for K1: the parameters are not measured, so a "calm" label says nothing about biology. Possible use for CRN, as a set of realistic network topologies | 3 - topology only |
| JWS Online | https://jjj.bio.vu.nl/models/ , REST: https://jjj.bio.vu.nl/rest/models/?format=json | Checked by the REST list: **826 models, all with status CURATED** (1 constraint-based). Large overlap with BioModels (JWS curates for BioModels and FAIRDOMHub) | SBML, PySCeS, Mathematica, JWS | No licence on the page, only "(c) 2002-2026 Triple-J Group". Models are from published papers | Yes, a JSON REST list and `/rest/models/<slug>/...` | K1-cross: a second curated encoding of many K1 models, and K1+ for the JWS-only models (find them by DOI or name match) | 6 - good for a cross-check, unknown number of new models, unclear licence |
| CellML / Physiome Model Repository (PMR) | https://models.physiomeproject.org | Checked by the JSON API (`Accept: application/vnd.physiome.pmr2.json.1`): **1108 exposures** (curated, documented models). Strong in electrophysiology, calcium, cell cycle, metabolism | CellML 1.0/1.1/2.0 | Mostly CC BY 3.0 per model workspace (secondary source, check each workspace) | Yes, Collection+JSON on any URL; OAuth only for private content | K1+ and K1-osc: many calcium and cardiac oscillators. Needs a CellML to SBML or a CellML to Python step (libcellml, OpenCOR, or `cellml2sbml`-type tools); electrophysiology models are often stiff and have no steady state | 6 - new models not in BioModels, but a format conversion and many DAE or piecewise models |
| ODEbase | https://odebase.org | Checked: **662 models** (479 rational, 199 polynomial, 71 mass action), all from curated BioModels. The paper says that models with events or parameter rate rules are not in ODEbase | Maple, Reduce, SageMath, plus stoichiometry and rate vectors (paper) | Not stated on the site, free access (paper) | Web table, per-model export | CRN: exact symbolic ODEs, stoichiometric matrices and mass-action subsets of real models. Also K1-cross: a symbolic Jacobian for the K1b failures (29 models where `getFullJacobian()` failed) | 7 - exact symbolic Jacobians fix the K1b problem, and the mass-action set is a real-data prior for CRN |
| RuleHub (BioNetGen, PyBioNetGen) | https://github.com/RuleWorld/RuleHub | Checked by the GitHub API: 87 entries in `Published/`, plus `Tutorials/`, `Examples/`, `Working/` | BNGL (can export SBML through BioNetGen `writeSBML`) | MIT (repository) | GitHub | K1+ for signalling models with combinatorial complexity (EGFR, FcεRI, TCR). The expanded networks can have hundreds to thousands of species, more than the K1 limit of 300 | 4 - few models, many over the size limit |
| VCell published models | https://vcell.org/vcell-models | A list of published VCell models (1999 to now), no total on the page | VCML; SBML export only for non-spatial, deterministic BioModels | "(c) UConn Health, all rights reserved" on the page; no stated data licence | No public API stated; access through the VCell client | Low: many spatial models, no bulk access | 2 - no bulk API, many models are spatial |
| SBML Test Suite | https://github.com/sbmlteam/sbml-test-suite | About 1800 semantic test cases (case numbers to 01821 after release 3.4.0, from the release notes), each with expected results | SBML L1-L3 + CSV results | LGPL 2.1 | GitHub | Not for biology. Use it to test the K1 loader: run the cases with events, rate rules and algebraic rules through the K1 code to check that a "recovery" rule (see section 6) gives the expected trajectories | 4 - a code test, not data |
| PEtab benchmark collection | https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab | Checked: 35 benchmark problems: SBML + measured data + observables + parameter tables | SBML + TSV (PEtab) | BSD-3 for the repository; models and data keep the terms of their papers | GitHub, Python `benchmark_models_petab` | K1+ with **fitted** parameters (not only the published guess), and a check of how the calm label changes inside the parameter confidence region | 7 - small but the only set with data-fitted parameters and uncertainty |
| KiMoSys | https://kimosys.org | Kinetic models linked to their experimental data (fluxes, concentrations); count on a statistics page (not found on 2026-12-10) | SBML, CellML, COPASI, SBtab, COMBINE | Code GPL v2, docs CC BY 4.0; data licence per entry | No API stated | K1+ for a few metabolic kinetic models with data | 3 - small, no API |
| Large models: Recon3D | https://www.vmh.life , BiGG | 13 543 reactions, 4140 unique metabolites, 3288 genes (paper). **Not kinetic**: constraint-based (stoichiometry and flux bounds only), so no steady-state Jacobian and no K1 run | SBML (FBC), MAT, JSON | VMH terms; BiGG copy non-commercial | VMH and BiGG APIs | Only CRN (a real large stoichiometric matrix) and J (flux maps times ΔG gives an entropy production rate, see section 3) | 3 for K1 (none), 6 together with eQuilibrator |

Other checked collections with oscillating models are in section 5.

## 2. Kinetic parameters

| Resource | URL | What it holds, size | Format | Licence, bulk terms | API | Use for us | Score |
|---|---|---|---|---|---|---|---|
| SABIO-RK | https://sabiork.h-its.org (new interface, news item of 2026-04-16); REST still answers at https://sabio-old.h-its.org/sabioRestWebServices (status "UP" on 2026-12-10) | Curated kinetic laws with parameters and conditions: about 57 000 entries from about 5600 papers (2017, paper); version log shows v2.22 of 2024-11-22 | SBML per entry, TSV, BioPAX | **Non-commercial use only**, free for academic use, commercial use needs a licence from HITS (checked on the terms page) | REST (search, count, SBML export, TSV of parameters) | CRN: empirical distributions of kcat, Km, Ki, Hill numbers, to draw rate constants of random networks from real data instead of log-uniform guesses. K1: fill missing parameters | 7 - the best open source of full rate laws, academic licence is fine for a paper |
| BRENDA | https://www.brenda-enzymes.org | The largest enzyme database (kcat, Km, Ki for all EC classes). Release 2026.1: text file 71.6 MB, JSON 79.4 MB (do not download without need) | Flat text, JSON (schema 2.0.0), SOAP | **CC BY 4.0** since the recent releases (checked on copy.php and download.php); a note on Cali Fund benefit sharing for commercial users; the download needs acceptance of the licence | SOAP needs registration (e-mail + SHA-256 password), max 1 request per second | CRN priors (kcat, Km per EC class). The licence warning of older notes is no longer true: CC BY 4.0 allows bulk use with citation | 7 - large and now open, but noisy and not organism-specific |
| BioNumbers | https://bionumbers.hms.harvard.edu | Over 13 000 curated numbers (secondary source; about 4500 in the 2010 paper); has a "download the database" link on its resources page | Web pages, downloadable table | Terms not found (the site timed out twice on 2026-12-10). Cite the 2010 NAR paper | No API | J-price: single numbers with sources, for example "heat power of a cell can reach about 100 pW" (BNID 110889), the cost parameters of a gene (BNID 112159), ATP turnover per cell | 6 - many hand-checked numbers for J, but not a dataset to run code on |
| In vivo kcat (kapp,max) for E. coli | PNAS 2016, doi 10.1073/pnas.1514240113 (PubMed 26951675); follow-up PNAS 2020 (PubMed 32873645) | kapp,max from proteomics and fluxes over many growth conditions; correlates with in vitro kcat (r² = 0.62 in log scale). Coverage about 8 % of directional E. coli reactions (secondary source) | Supplementary tables (xlsx) | Journal supplementary, normal citation | None | CRN: in vivo rate scales, and the saturation level of enzymes (how far real enzymes sit from vmax), which sets the size of the linear-response window | 5 - small, one organism, but in vivo |
| ML-predicted kcat (DLKcat, TurNuP, UniKP etc.) | (not checked one by one) | Predicted kcat for whole genomes | Tables | Mostly open | Code on GitHub | Only as a fallback prior for CRN; predicted, not measured | 2 |

## 3. Thermodynamics, heat, entropy production

| Resource | URL | What it holds, size | Format | Licence | API | Use for us | Score |
|---|---|---|---|---|---|---|---|
| eQuilibrator (equilibrator-api, component contribution) | https://equilibrator.weizmann.ac.il , https://equilibrator.readthedocs.io , PyPI `equilibrator-api` | ΔG'° and ΔG'm of reactions with full covariance, corrections for pH, ionic strength and pMg; about 500 000 compounds from MetaNetX. Version 0.8.1 (2026-09-27), 0.9.0b2 (2026-12-07). The first init downloads about 1.5 GB of data | Python (offline after init) | MIT (PyPI) | Python API; website for single reactions | **J-price**: ΔG of ATP hydrolysis at cell conditions and of each reaction in a K1 model with KEGG/ChEBI annotations, so the entropy production rate σ = Σ J_r (−ΔG_r)/T of a model at its steady state. With RT ln 2 = 1.79 kJ/mol at 310 K and ΔG_ATP ≈ −50 kJ/mol in vivo, 1 ATP ≈ 28 k_B T ln 2 | **9** - the standard tool, open licence, offline, it gives the J price per bit directly |
| Component-contribution training data (TECRDB subset) | https://zenodo.org/records/3978440 | `TECRDB.csv` (1.7 MB), `formation_energies_transformed.csv` (51 kB), `redox.csv` (9 kB) | CSV | CC BY 4.0 | Zenodo | J-price: the measured equilibrium constants behind eQuilibrator, to check a ΔG on raw data | 6 - the measured layer under eQuilibrator; the CSV is above our 1 MB limit, so we did not open it |
| NIST TECRDB (SRD 74) | https://randr.nist.gov (doi 10.18434/t40w22) | Apparent equilibrium constants and enthalpies of enzyme reactions from about 1000 papers and about 400 reactions (2004 paper; the database grew later) | Web search interface, "Downloads" menu | US Government work, "(c) US Dept. of Commerce, all rights reserved" on the page; SRD terms | No API | Same as above. Better to use the Zenodo extract | 5 |
| Gibbs energy dissipation rate of whole cells | Nature Metabolism 2019, doi 10.1038/s42255-018-0006-7 | Cell-specific Gibbs energy dissipation rates of yeast and E. coli over glucose uptake rates; an upper limit (plateau) at the onset of overflow metabolism, at about the same value in both organisms | Paper + supplementary tables | Journal terms | None | **J-price**: a measured upper bound of the heat rate of a cell, which bounds U_C of paper J. Combined with kT ln 2, it gives the maximum bit rate a cell can pay | 8 - the most direct measured number for "the heat rate of the agent" |
| Single-cell calorimetry | Nature Communications 2020, doi 10.1038/s41467-020-16697-5 (open access) | Heat rates of single Tetrahymena cells, 1 to 4 nW, with 0.2 nW sensitivity | Paper | CC BY (journal) | None | J-price: a measured heat rate of one eukaryotic cell | 5 - one organism; data deposit not confirmed |
| Heat of mammalian cells (BioNumbers) | https://bionumbers.hms.harvard.edu/bionumber.aspx?id=110889 | "Heat power of a cell can reach about 100 pW" (rodent cells, microcalorimetry of 1982) | Web | see BioNumbers | None | J-price, order of magnitude | 4 |
| ATP budgets and costs | PNAS 2015 "The bioenergetic costs of a gene" (doi 10.1073/pnas.1514974112, Suppl. Table 3); PNAS 2021 "Physical bioenergetics" (doi 10.1073/pnas.2026786118, PMC8255778); review of flux-balance energy costs (arXiv 2205.00969, Annu. Rev. Condens. Matter Phys.) | ATP per mRNA, per protein, per cell division; whole-cell ATP and heat budgets | Papers, tables | Journal terms | None | J-price: ATP per molecule of signal. With a K1 pathway, the copy numbers of the signal and the turnover give ATP per bit | 7 - the per-molecule costs that turn a K1 channel into ATP per bit |
| Cost of a bit in signalling (theory) | bioRxiv 10.1101/2020.10.06.327700 ("The price of a bit"); PRL 2023 "the cost of sending a bit" (Physics 16, 133); PLoS Comp Biol 2014 on chemotaxis (PMC4263364); arXiv 1203.5426 | Model estimates, not data. Common result: real costs are many orders of magnitude above k_B T ln 2 | Papers | Journal terms | None | J: points of comparison for our price; not data to compute on | 4 |
| Entropy production from cell data | Science 2016 "Broken detailed balance at mesoscopic scales in active biological systems" (doi 10.1126/science.aac8167, flagella and primary cilia); hair-bundle estimates (arXiv 1803.04743, at least about 3 k_B/s from the tip position alone, up to about 10³ k_B/s with a second observable); single-cell transcriptomics landscape and flux (PMC11040366); broken detailed balance in transcription (arXiv 2405.12897) | Lower bounds of entropy production from trajectories | Papers; raw data availability not confirmed | Journal terms | None | J: lower bounds of σ for real cells, to compare with the U_C bound. The values are lower bounds on coarse variables, far below the heat rate | 4 - useful as "the measured σ is a weak lower bound" sentence, not as data |

## 4. Network structure

| Resource | URL | What it holds, size | Format | Licence, bulk terms | API | Use for us | Score |
|---|---|---|---|---|---|---|---|
| Rhea | https://www.rhea-db.org | Checked by the REST API: **19 005 reaction ids** in the TSV list (the 2025 home page gave 17 783 reactions and 14 654 compounds for release 139). Balanced, with ChEBI, linked to UniProt | RDF, TSV, BioPAX, rxn | **CC BY 4.0** (checked on the licence page via the API host) | REST (`/rhea?query=&format=tsv`), SPARQL | CRN: stoichiometries of real balanced reactions; J: the ChEBI ids feed eQuilibrator directly | 7 - open, clean, and joins well with eQuilibrator |
| Reactome | https://reactome.org | Checked: release **98**; human: 16 503 reaction-like events, 2889 pathways | BioPAX, SBML, SBGN, GMT, Neo4j | **Data CC0**, pictures CC BY 4.0, software Apache 2.0 (checked) | ContentService REST, Neo4j dump | CRN: real signalling and metabolic topologies (no kinetics) | 5 - open and large, but topology only |
| SIGNOR 4.0 | https://signor.uniroma2.it | Causal signed interactions: 40 940 edges among 13 768 entities (August 2025, NAR 2026 paper) | TSV, CausalTab, API | **CC BY 4.0** (checked on the about page) | Yes (download and query pages) | CRN and K1: signed causal graphs to check whether calm and non-calm K1 pathways differ in motif (negative feedback, feed-forward) | 5 - signs but no rates |
| OmniPath | https://omnipathdb.org | Prior knowledge from 100+ (site banner: 160+) resources: signalling, enzyme-PTM, complexes, intercellular | TSV, JSON | **Each source keeps its own licence**; the query parameter `license=academic` or `license=commercial` filters the records (checked on `/queries/interactions`) | REST, R `OmnipathR`, Python `omnipath` | Same as SIGNOR, larger, with licence filter | 5 |
| BiGG Models | https://bigg.bio (new); http://bigg.ucsd.edu (legacy, data frozen in October 2019) | New site: 4881 models; legacy: "more than 70" curated genome-scale models (for example iML1515: 2712 reactions, 1877 metabolites, 1516 genes) | SBML (FBC), JSON, MAT | Legacy: non-commercial use free, commercial use through UCSD licensing; new site licence not stated | REST v3 (`bigg.bio/api/v3/...`) | CRN: large real stoichiometric matrices; J: flux maps × ΔG (eQuilibrator) give σ of a whole cell | 5 - no kinetics |
| KEGG | https://www.kegg.jp | Pathways, reactions, compounds | KGML, flat files | **Not open**: website free for academic users; REST API "only for academic use by academic users", max 3 calls per second; bulk data through the **paid FTP subscription**; commercial use needs a licence (checked on legal.html and rest pages) | REST, 10 entries per `get` | Only for id mapping of a few compounds. Do not build a dataset on KEGG for a public release | 3 - licence blocks bulk use |
| MetaCyc / BioCyc | https://metacyc.org | 3284 pathways, 20 199 reactions, 20 642 metabolites (checked) | Flat files, BioPAX, SBML | **Data files need a licence and a paid BioCyc subscription (at least 5000 USD)**; only EcoCyc and one other organism are free (with a licence) (checked on the download page) | Web services | Same as KEGG: not for bulk use | 2 - paywall |

## 5. Oscillating models as a collection

No dedicated, maintained database of biochemical oscillators exists that we could verify. The best routes:

| Source | Size (checked 2026-12-10) | Use for us | Score |
|---|---|---|---|
| BioModels search API, keyword queries | "circadian": 75 entries (54 curated, 67 ODE); "cell cycle": 199 (122 curated, 154 ODE); "calcium": 126 (56 curated, 118 ODE); "oscillation": 47 (35 curated) | K1-osc: a query list fixed in advance, then the "unstable" set of K1 (185 models) can be split into limit cycles versus other instabilities | 8 - same pipeline, CC0 |
| PMR / CellML categories | 1108 exposures, with categories "Calcium dynamics", "Cell cycle", "Circadian rhythms", "Electrophysiology" | K1-osc after CellML conversion | 5 |
| JWS Online | 826 curated models, many glycolytic and calcium oscillators (Goldbeter, Kummer, Hynne type) | K1-osc and K1-cross | 5 |
| Cell Cycle Database (BMC Syst Biol 2007, PMC1995223) | Published yeast and mammalian ODE cell-cycle models; current URL and maintenance not confirmed | Probably superseded by BioModels | 2 |
| Physiome-ODE benchmark (arXiv 2502.07489, Zenodo 14878373) | 50 ODE datasets from biology, CC BY 4.0, for time-series forecasting | A ready list of ODE models that run; check overlap with PMR | 3 |
| ODE solver benchmark of 142 models from BioModels and JWS (Sci Rep 2021, doi 10.1038/s41598-021-82196-2) | 142 models | Stiffness information for K1c `quad` failures | 3 |

## 6. How many of the 283 "events or rate rules" models can a fixed rule recover?

**Tools that exist (checked).** libroadrunner 2.12.0 (the K1 version) has model-editing calls: `removeEvent`,
`removeEventAssignments`, `removeRules`, `removeAlgebraicRule`, `removeInitialAssignment`, and `add*` versions (checked in
the API reference and in the local installation). libSBML has the converter `SBMLRateRuleConverter` (option
`inferReactions`), which turns species rate rules into reactions, and the inverse `SBMLReactionConverter`
(python-libsbml is not installed on this PC). There is no "ignore events" option for `steadyState()`. A rate rule is not a
real problem: libroadrunner integrates rate-rule variables as state variables, so the K1 rule could keep them as extra
state components (with the selection `x'` for their rate).

**Our quick count (post-hoc, NOT the pre-registered K1 code, scripts in the scratchpad: `classify_excluded.py`,
`recover_test.py`, results in `excluded_classes.json`, `recover_results.json`).** From the XML of the 1075 cached
curated files, 287 models have events, rate rules or algebraic rules (283 of them load in roadrunner and are the K1
"events or rate rules" class). 136 have only events (109 of them have only time-triggered events, typically a dose or a
switch at a fixed time). 119 have only rate rules (81 on species, 32 on parameters, 6 on compartments or mixed). 32 have
both. None has algebraic rules. Then we applied two fixed rules and an approximation of K1 rules 1 to 4 (steady state with
the same thresholds, non-negative state, and stability of the full numeric Jacobian after we drop the eigenvalues with
|λ| ≤ 10⁻⁹ max |λ| as conserved directions, instead of the Qᵀ J Q of K1):

- **Rule E, delete all events and keep the initial values:** 60 of 136 pass (28 without a steady state, 27 unstable, 14
  negative, 7 errors or timeouts). 54 of the 60 have only time-triggered events.
- **Rule R, keep the rate rules as state variables:** 39 of 119 pass (22 unstable, 14 without a steady state, 3
  negative, 2 too small). Our script could not read the rate of 37 species with rate rules (a selection problem in the
  quick script, not a model problem), and 2 models have delays.

So a fixed rule can recover about **100 models** (60 + 39), and up to about 115 if the 37 untested models pass at the
same rate. This would raise the K1 entry set from 284 to about 380 to 400. Two cautions. (1) Rule E changes the model:
without its events, a model loses its dose or its switch, so its steady state is the steady state of "the model before
the first event". This is defensible only for time-triggered events, and it must be a new pre-registered family, not a
silent addition to K1. (2) The 32 models with both events and rate rules and the 2 delay models stay out.

## Sources opened (2026-12-10)

- BioModels search API and terms: https://biomodels.org/search?query=*:*&format=json , https://biomodels.org/termsofuse ,
  https://ftp.ebi.ac.uk/pub/databases/biomodels/releases/
- JWS Online: https://jjj.bio.vu.nl/models/ , https://jjj.bio.vu.nl/rest/models/?format=json
- PMR: https://models.physiomeproject.org , https://aucklandphysiomerepository.readthedocs.io/en/latest/webservice.html
- ODEbase: https://odebase.org , https://arxiv.org/abs/2201.08980
- RuleHub: https://github.com/RuleWorld/RuleHub
- SBML Test Suite: https://github.com/sbmlteam/sbml-test-suite
- PEtab benchmarks: https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab
- KiMoSys: https://kimosys.org ; VCell: https://vcell.org/vcell-models
- SABIO-RK: https://sabiork.h-its.org , https://sabio-old.h-its.org/sabioRestWebServices/status ,
  https://sabio-old.h-its.org/layouts/content/termscondition.gsp
- BRENDA: https://www.brenda-enzymes.org/copy.php , /download.php , /soap.php
- eQuilibrator: https://equilibrator.readthedocs.io/en/latest/ , https://pypi.org/project/equilibrator-api/ ,
  https://zenodo.org/records/3978440/latest , https://arxiv.org/abs/2103.00621
- NIST TECRDB: https://randr.nist.gov
- BioNumbers: https://bionumbers.hms.harvard.edu/bionumber.aspx?id=110889
- KEGG: https://www.kegg.jp/kegg/legal.html , https://www.kegg.jp/kegg/rest/
- Reactome: https://reactome.org/license , ContentService API
- SIGNOR: https://signor.uniroma2.it/about/
- OmniPath: https://omnipathdb.org , https://omnipathdb.org/queries/interactions
- BiGG: https://bigg.bio , https://bigg.bio/data_access , http://bigg.ucsd.edu
- Rhea: https://www.rhea-db.org REST API and licence page
- MetaCyc: https://biocyc.org/meta/ , https://biocyc.org/download.shtml
- libroadrunner API: https://libroadrunner.readthedocs.io/en/latest/PythonAPIReference/cls_RoadRunner.html
- libSBML rate-rule converter: https://sbml.org/software/libsbml/5.20.2/cpp-api/class_s_b_m_l_rate_rule_converter.html
