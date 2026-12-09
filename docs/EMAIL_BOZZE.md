# Bozze delle email

Le mandi tu, dal tuo indirizzo. Gli indirizzi dei ricercatori sono nei loro paper (la "corresponding author") o nella
pagina del loro gruppo. Allega i file indicati. Puoi cambiare tutto il testo.

| # | A chi | Perché | Allegato | Blocca arXiv? |
|---|---|---|---|---|
| 1 | Uno studente di fisica (italiano) | controllare le dimostrazioni dei paper J ed E | `paper_j_proofs_check.zip` e `paper_e_proofs_check.zip` | sì, per `paper_j` e `paper_e` |
| 2 | Un esperto di termodinamica stocastica | lo stesso controllo, a un livello più alto | `paper_j_proofs_check.zip` e il PDF di `paper_j` | facoltativa |
| 3 | Sowinski, Frank e Ghoshal (Rochester) | le scelte aperte dei loro due modelli | il PDF di `paper_d` | sì, per `paper_d` (o 3 settimane) |
| 4 | Mattingly, Machta ed Emonet | un parere sul nuovo risultato di E. coli | il PDF di `paper_e` | no |
| 5 | Bartlett e Sowinski (CLD) | la mappa delle 240 scelte di CLD | il PDF di `paper_f` | no |

Per l'email 2, autori adatti tra quelli citati: Horowitz, Esposito, Seifert, Barato, Hartich, Ouldridge. Scegline uno.

---

## Email 1. Allo studente di fisica (italiano)

**Oggetto:** Controllo di alcune dimostrazioni (termodinamica stocastica, sistemi lineari)

Ciao [nome],

ti scrivo per chiederti un aiuto. Ho scritto un paper sull'informazione "semantica" nei sistemi stocastici lineari.
Prima di pubblicarlo su arXiv voglio che qualcuno controlli le dimostrazioni.

Nello zip trovi:
- `PROOFS.md`: le dimostrazioni, una per una (circa 5 pagine, in inglese);
- `check_proofs.py`: uno script che controlla ogni passaggio con aritmetica esatta su sistemi casuali (3 secondi);
- `README.md`: le istruzioni.

Ti chiedo tre cose per ogni enunciato:
1. Le ipotesi sono complete?
2. Ogni passaggio è corretto?
3. Conosci un risultato uguale già pubblicato?

Il passaggio più delicato è il Lemma 1 (Sezione 3, "Point to check"). Servono le basi di processi di
Ornstein–Uhlenbeck, equazione di Lyapunov e algebra lineare. Stimo 2–4 ore.

C'è anche un secondo zip, più corto, per un altro paper (`paper_e_proofs_check.zip`): due teoremi di analisi
complessa (funzioni limitate nel semipiano, principio del massimo modulo). Se hai tempo, guarda anche quello. Le
istruzioni sono nel suo `README.md`.

Se trovi un errore, anche piccolo, scrivimelo. Ti ringrazio nei ringraziamenti del paper, se vuoi.

Grazie,
[il tuo nome]

---

## Email 2. A un esperto (inglese)

**Subject:** Request: a check of two short proofs on the learning rate and semantic information

Dear Prof. [surname],

I am an independent researcher. I wrote a paper on the thermodynamic price of semantic information in linear
stochastic systems. It uses the learning rate (information flow) of the bipartite framework, which your work
developed. Before I post it on arXiv, I want an expert to check two short results:

1. Lemma 1: the learning rate of an agent stays non-negative when a causal low-pass filter garbles its input channel.
2. Theorem 1: the "used flow" (a minimum of learning-rate differences over causal filters) is at most the heat rate of
   the agent.

The attached zip has the proofs (`PROOFS.md`, about 5 pages) and a script that checks each algebraic step in exact
arithmetic (3 seconds). The paper is attached too. The proofs are in its Appendix A.

I know your time is limited. A short answer ("correct", "known in [reference]", or "step X fails") helps me a lot.

Thank you,
[name]

---

## Email 3. A Sowinski, Frank e Ghoshal (inglese)

**Subject:** Your forager and Kuramoto models: a rebuild with zero-information controls, and six open choices

Dear Dr. Sowinski, Prof. Frank and Prof. Ghoshal,

I rebuilt the forager model of your PRX Life paper (2023) and the feedback Kuramoto model of your Phys. Rev. Research
paper (2024) from the text. I added controls with zero information: a blind agent that turns or kicks at random, and
an agent that reads but does not act. The results support your reading of the fast forager: a blind forager keeps only
1.4 to 3 % of the viability gain at speeds 20 to 30. A draft is attached.

Some of my numbers differ from yours. For example, my forager threshold is 11 % below Eq. (4) at R = 4, and my shift
of the critical coupling is about twice yours. I do not think that your numbers are wrong. I think that my open choices
are different from yours. Could you tell me what you used for these six details?

1. The wall rule. The text says x → L − x. I used the reflection x → 2L − x.
2. A cap on the stored fuel. Without a cap, most fast foragers lived past 10^4 time units. I used s → min(s + ε, 1).
3. The integration scheme of the Kuramoto model (I used RK4, with the kicks between the steps).
4. The jump rule of the agent in one time step (I used a Poisson number with mean βNΔt).
5. The degree law of the scale-free graph (I used P(k) ∝ k^−2.5 with 2 ≤ k ≤ 100).
6. The target lock of the forager. I draw the sensor noise once per detection, and the agent keeps its heading
   until a harvest (as in your Fig. 1). Is this what you did?

If your code is available, I would be glad to run my controls on it. I plan to post the draft on arXiv in about three
weeks. I will correct it with your answers, and I will gladly add your comments.

Best regards,
[name]

---

## Email 4. A Mattingly, Machta ed Emonet (inglese)

**Subject:** Semantic information of the E. coli kinase: with causal interventions, every bit counts

Dear Dr. Mattingly, Prof. Machta and Prof. Emonet,

I used the model and the parameters of your Nature Physics paper (2021) to compute the semantic information of
Kolchinsky and Wolpert for the chemotaxis kinase. The intervention garbles the signal before the pathway and keeps the
law of the signal. The viability is the covariance of the kinase output and the velocity.

The answer depends on the class of interventions. If the garbling may use the future of the signal, the kinase needs
only 44 % or 9 % of its information. But with causal garblings, I prove that it needs all of it. The reason is simple:
the velocity has one decay rate λ, so the covariance depends on a causal filter only through its Laplace transform at
λ, and the maximum modulus principle then forbids any loss of information without a loss of drift. This holds for all
parameter values, and with any further causal stage that has a positive response. For an allowed loss δ of the drift,
the best causal garbling is within 2.5 % of a plain gain reduction. A short draft is attached.

Two questions, if you have time:
1. Is the covariance of the kinase output and the velocity a fair proxy for the drift speed in the linear regime?
2. Do you see a link between this result and your "relevant bits", the information about the present signal?

Best regards,
[name]

---

## Email 5. A Bartlett e Sowinski, su CLD (inglese)

**Subject:** A map of 240 choices of Causal Leverage Density on a negative control

Dear Dr. Bartlett and Dr. Sowinski,

Your ALIFE 2025 paper says that the functional of CLD is not the only choice and that other choices need a test. I
tested 240 choices (functional, histogram, sample size, time of the measure, bias correction) on a negative control:
passive bistable units against driven oscillators of the same lifetime. The time of the measure matters most. No
choice with a bias correction rates the driven oscillators higher. The only 4 choices that do use an uncorrected
estimator. The draft is attached.

I would welcome your comments, in particular on the choice of the scrambled bit and of the time of the measure.

Best regards,
[name]
