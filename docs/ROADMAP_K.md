# Roadmap K: scoperte su dati aperti

Scritta il 2026-12-10. Nessun calcolo è partito. Ogni passo scrive le sue regole in `docs/K.md` prima dei calcoli,
come per i passi precedenti.

## L'idea in una frase

Chi cerca pianeti nani passa al setaccio cataloghi aperti del cielo con un criterio preciso. Noi facciamo lo stesso con
cataloghi aperti di biologia, e il nostro criterio è un teorema che abbiamo dimostrato.

## Lo strumento che abbiamo già

Il Teorema 1 del paper E dà un test semplice per ogni via di segnale lineare:
- **Caso A.** Il segnale "dimentica" il passato senza oscillare (autocovarianza completamente monotona), e la risposta
  ha una trasformata di Laplace positiva. Allora nessun intervento causale può togliere un bit senza un danno. Ogni bit
  conta.
- **Caso B.** Il segnale oscilla, oppure la risposta cambia segno nel tempo. Allora possono esistere bit che la cellula
  riceve ma non usa. Il Teorema 2 dà il calcolo esatto con una perdita δ, per un segnale con un solo ritmo. Per il caso B serve un calcolo
  nuovo.

Il caso B è il "pianeta nano": un sistema vivo vero che riceve informazione inutile, dimostrato con interventi causali.
Nessuno lo ha ancora mostrato su dati misurati, per quanto sappiamo. Abbiamo anche U_C con il suo prezzo (paper J),
F_free (paper D) e i controlli negativi.

## I sei progetti

| # | Progetto | La frase per tutti | Dati aperti | Calcolo | Rischio principale |
|---|---|---|---|---|---|
| K1 | **Il setaccio di BioModels** | "Abbiamo controllato 1000 modelli pubblicati di vie cellulari. Ecco quelle che ricevono bit inutili, e quanto costa ogni bit usato" | BioModels: circa 1100 modelli curati, in SBML | PC di casa, poi forse il cluster | Molti modelli non hanno un ingresso e un'uscita chiari. Servono regole fisse per sceglierli |
| K2 | **Il test cellula per cellula** | "In ogni singola cellula di E. coli misurata, il teorema prevede quanto bene nuota. Lo verifichiamo" | Dataset Dryad di Moore, Kamino, Shimizu ed Emonet: serie temporali FRET di singole cellule | PC di casa | Il dataset misura la chinasi, non il nuoto della stessa cellula. Il test può restare a metà |
| K3 | **I batteri che vanno avanti e indietro** | "E. coli deve usare ogni bit. Un batterio che nuota avanti e indietro, invece, può buttarne una parte" | Parametri pubblicati del moto di P. putida e V. alginolyticus. La loro velocità ha una correlazione negativa | PC di casa, minuti | I dati grezzi forse non sono aperti. Si parte dai parametri dei paper |
| K4 | **I segnali che pulsano nelle nostre cellule** | "Il segnale ERK delle cellule umane pulsa. Ecco quanta informazione la cellula riceve ma non usa" | ERK: HMS LINCS (cellule MCF 10A), Dryad (cellule staminali di topo), Zenodo (ERK optogenetico) | PC di casa | Serve una "sopravvivenza" per queste cellule. La sua scelta va fissata prima, ed è discutibile |
| K5 | **Il teorema per il paper J** | "Spieghiamo perché, nel 99 % dei sistemi, l'unico filtro causale possibile è non toccare niente" | Nessuno: matematica | Carta e controlli numerici | Il caso con la varianza è più difficile del caso con la covarianza |
| K6 | **Animali veri e informazione** | "Quanto del successo di un albatro che cerca cibo viene dal caso?" | Movebank (tracce GPS di animali) | PC di casa | Serve una mappa del cibo. Senza di essa F_free non si calcola. Lo metto da parte |

## Cosa può uscire di davvero interessante

1. **Il primo sistema vivo con bit inutili dimostrati (K3 o K4).** Il teorema dice dove guardare: segnali che oscillano o
   tornano indietro. Se lo troviamo, è un risultato nuovo e facile da spiegare.
2. **Una legge o un'eccezione (K1).** Se quasi tutte le vie di BioModels cadono nel caso A, abbiamo una legge: "le
   cellule usano tutto quello che sentono". Se alcune cadono nel caso B, sono le eccezioni da studiare. Tutti e due gli
   esiti sono pubblicabili.
3. **Un test su cellule vere (K2).** Una previsione del teorema verificata su dati di altri, senza laboratorio.

## L'ordine che propongo

**Scelta del 2026-12-10:** K1 e K5 per primi. Le regole sono in `docs/K.md`. Con il Teorema 4 il criterio diventa
"se e solo se", e K1 e K5 usano lo stesso teorema.

| Fase | Passi | Perché |
|---|---|---|
| 1 | K3 e K5 | K3 è il più veloce e dà il messaggio più chiaro. K5 è solo matematica e rafforza il paper J |
| 2 | K1 | È il "setaccio": il progetto più grande. Usa il codice LNA del paper J |
| 3 | K4 e K2 | Hanno bisogno di scegliere come scaricare e leggere dati grandi (fino a 31 GB) |

**Prima di tutto questo:** i quattro paper vanno su arXiv. Restano il controllo delle dimostrazioni (email 1) e le
risposte dei gruppi di Rochester (email 3).

## Regole di lavoro (le stesse di prima)

- Le regole di ogni passo vanno in `docs/K.md` con un commit, prima dei calcoli.
- Ogni controllo dopo i dati porta l'etichetta "post-hoc".
- Ogni download ha un checksum controllato. Prima di un download grande ti chiedo l'OK.
- Prima di un calcolo pesante sul PC di casa ti chiedo l'OK.
- I dati di altri si citano con il loro DOI. Si rispettano le loro licenze (per esempio, il dataset LINCS ha termini
  d'uso da controllare).

## Fonti dei dati (controllate il 2026-12-10)

- BioModels: https://www.ebi.ac.uk/biomodels/ (circa 1100 modelli curati, Smith et al., PLoS Comput. Biol. 2025).
- FRET di singole cellule di E. coli: https://datadryad.org/dataset/doi:10.5061/dryad.nvx0k6dzz
- Correlazione negativa della velocità in P. putida: https://pmc.ncbi.nlm.nih.gov/articles/PMC3797586
- ERK in MCF 10A: https://lincs.hms.harvard.edu/db/datasets/20300/main
- ERK in cellule staminali di topo: https://datadryad.org/dataset/doi:10.5061/dryad.66t1g1k3q
- ERK optogenetico: https://zenodo.org/records/7808385
