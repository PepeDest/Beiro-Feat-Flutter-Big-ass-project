# Roadmap grande: i prossimi passi (dal 2026-12-11)

Scritta il 2026-12-10, dopo i risultati di K1, K1n e K5 e dopo una ricerca con quattro sub agenti:
- i punti aperti del progetto,
- i dati aperti di singole cellule,
- gli archivi di modelli e di parametri,
- gli articoli recenti vicini al nostro lavoro.

Ho aperto e controllato di persona ogni articolo e ogni dataset dei punti principali (titolo, licenza, dimensione). I
rapporti completi dei sub agenti sono in `docs/roadmap_sources/`.

Nessun calcolo nuovo è partito. Ogni passo nuovo scrive le sue regole nel suo file `docs/*.md` prima dei calcoli, come
sempre.

## Dove siamo, in cinque righe

1. Quattro paper sono pronti come bozze compilate: D, E, F, J. Nessuno è su arXiv.
2. Il ramo `niche-k` ha tutto il lavoro dopo il 9 dicembre. Il ramo `main` su GitHub non ha ancora i paper corretti.
3. K1 (il setaccio di BioModels): circa un segnale su quattro (26 %, in 53 modelli su 87) può avere bit inutili. Il
   numero regge a tutti i controlli. Tre regole scritte prima sono fallite, per motivi numerici, e lo diciamo.
4. K5: nel 99 % dei sistemi del paper J nessun filtro causale, di nessuna classe, toglie bit senza danno.
5. La letteratura recente non anticipa i nostri risultati principali, ma due filoni sono vicini (vedi la fase 2).

## Cosa manca (controllo del 2026-12-16, dopo J13)

Ho controllato di nuovo ogni passo delle fasi 0-6. Le fasi 2-7 sono finite (KP è alla bozza 5, D2 è fatto dal 2026-12-19). Delle
fasi 0 e 1 restano solo i passi che aspettano te o altre persone.

**Passi aperti:**

| Passo | Fase | Stato | Da cosa dipende |
|---|---|---|---|
| D2 | 5 | **Fatto 2026-12-19** (`docs/D2open.md`): i controlli a informazione zero restano uguali in 14 varianti. L'integratore di Euler spiega l'efficacia del modello di Kuramoto. La soglia del forager resta non spiegata | — |
| KP | 4 | **Bozza 5** (`paper_k/`, 2026-12-23): ha tutti i risultati di K, la risposta a un gradino (SR), il controllo dello schema (SG) e i controlli sull'incertezza dei parametri (PE, PEz, PEm) | Una lettura di un'altra persona, poi le decisioni A e D |
| 0.1 | 0 | La PR di `niche-k` verso `main` | Decisione A |
| 0.7 | 0 | L'archivio Zenodo | Decisione E |
| Email 1 e 3 | 1 | Bozze in `docs/EMAIL_BOZZE.md` | Decisione C |
| Garante arXiv | 1 | Nessuno | Decisione D |

**Fase 7 (nuova):** quattro passi per cercare una scoperta nei dati (S1 retina, S2 lievito, S3 E. coli, S4
cervello). S1 è fatto due volte (2026-12-17, `docs/S1R.md` e `docs/S1N.md`): nessuna scoperta. S2 è fatto (2026-12-17, `docs/S2Y.md`): nessuna scoperta, un candidato (Sfp1 con H₂O₂). S3 è fatto (2026-12-17, `docs/S3E.md`): conferma del paper E, nessuna scoperta. S4 è fatto (2026-12-19, `docs/S4C.md`): nessuna scoperta. La fase 7 è finita. Vedi la sezione "Fase 7".

**Le decisioni che aspettano te:** A (la PR), C (le email 1 e 3), D (il garante), E (Zenodo). B è fatta (le
licenze, passo 0.3). F vale caso per caso.

**I paper:**

| Paper | Stato | Cosa manca prima di arXiv |
|---|---|---|
| F | Pronto, con il test di F1bias-g | La decisione A |
| D | Pronto, con D8 in quattro modelli | La risposta di Rochester (email 3), oppure 3 settimane di attesa |
| J | Pronto, con T4, il prezzo in ATP, J8 e J13 | Il controllo delle dimostrazioni (email 1) |
| E | Pronto, con la sezione 5 (E6, E6b, E7, E8) | Il controllo dei due teoremi (email 1 o 2) |
| KP | Bozza 5, con tutti i risultati di K, SR, SG e PE/PEz/PEm | Una lettura di un'altra persona, poi le decisioni A e D |

**Fase 8 (nuova, 2026-12-22):** le idee delle due ricerche con agenti, tutte in `docs/IDEE_2026-12-22.md`. 7 idee
hanno il controllo di un critico (I1-I7), le altre no. Nessun passo è partito. Vedi la sezione "Fase 8".

**Fase 9 (nuova, 2026-12-24):** il terzo giro di agenti, con un brief che chiede un fatto nuovo misurato, non un
errore altrui. 60 proposte in `docs/IDEE_2026-12-24.md`, i rapporti in `docs/idee3/`. 15 critici: 10 idee morte, 5
vive in forma più stretta. Nessun passo è partito. Vedi la sezione "Fase 9".

**Fase 10 (nuova, 2026-12-26):** il quarto giro, 200 agenti che partono dalla NOSTRA base (Teorema 4, paper, dati,
codice). 21 idee tenute, 179 licenziate, 9 critici, 4 idee vive. Prende il posto della fase 9, che l'utente ha
scartato perché non c'entra con il progetto. Nessun passo è partito. Vedi la sezione "Fase 10".

**Fase 11 (nuova, 2026-12-27):** il quinto giro, altri 200 agenti dalla nostra base. 8 idee tenute, 192 licenziate, 5
critici, 3 passi nuovi. Cambia anche i passi B1, B2 e B3. L'ordine di lavoro da seguire è quello della fase 11.
Nessun passo è partito. Vedi la sezione "Fase 11".

**Fase 12 (nuova, 2026-12-30):** il sesto giro, 100 agenti. 12 idee tenute, 87 licenziate, 1 senza rapporto, 5 critici. Un passo
nuovo (C6), e il passo C1 cambia: la forma generale era già nota. L'ordine di lavoro da seguire è quello della fase 12.
Vedi la sezione "Fase 12".

**Idee fuori dalla roadmap (nessun passo, solo se vuoi):** la sezione "Archivi" cita dati che nessun passo usa.
Per esempio PEtab (35 modelli con parametri stimati e la loro incertezza: quanto cambia "calm B" dentro
l'incertezza), SABIO-RK e BRENDA (costanti vere per le reti del paper J), e il calore misurato di cellule intere
(un tetto ai bit che una cellula può pagare). I dati dei vermi di K7 non hanno licenza.

**Passi fatti fuori dalla roadmap (2026-12-19 / 2026-12-22):**

| Passo | Documento | Risultato |
|---|---|---|
| SR | `docs/SR.md` | La regola dalla risposta a un gradino. Va d'accordo con i dati in ogni caso che copre, ma è teoria del controllo classica |
| SG | `docs/SG.md` | La regola dallo schema dei collegamenti. 4 violazioni (SG-1) e 5 (SG-3), tutte da errori di arrotondamento di K1. Lo schema decide solo l'1-6 % dei percorsi |
| PE | `docs/PE.md` | PEtab, 25 modelli con dati misurati. PE-1: **sì**. 2816 percorsi restano "calm B" in almeno il 95 % dei parametri permessi dai dati, in 3 modelli (quasi tutti in SalazarCavazos). Solo 6 modelli su 25 contano: 9 non passano la regola di stabilità di K1 |
| PEz | `docs/PEz.md` | I 9 modelli esclusi da PE, con una regola che toglie prima le direzioni ferme (autovalori a 0). La regola tiene 1810 percorsi, ma il campionamento fallisce in 7 modelli su 9. PEz-1: **no** (2 modelli contano, nessun "calm B"). Raia ha 5 percorsi "calm B" stabili, ma il suo simulatore non è controllabile |
| PEm | `docs/PEm.md` | Una catena MCMC per i 10 modelli con troppo pochi campioni. PEm-1: **no**, ma debole. Conta solo Schwen, che non ha percorsi "calm B". 8 catene su 10 non passano la regola di convergenza. Alkan (52) e Lucarelli (21) hanno percorsi "calm B" stabili nella parte visitata, ma la catena è troppo corta per dirlo |

## Fase 7. Cercare una scoperta nei dati (nuova, 2026-12-17)

**Perché.** Fino a oggi abbiamo soprattutto controllato teorie e modelli. I test su dati veri (K2, K4, K7, K8) erano
deboli: finestre corte, fit lineari che falliscono, cellule rumorose. Una scoperta è un fatto nuovo e misurato, che
altre persone possono controllare con gli stessi dati aperti. Il Teorema 4 dà un test sì/no per ogni cellula, ma solo
se conosciamo il nucleo a tutte le velocità. Un ingresso a rumore bianco dà proprio questo. La discussione di KP dice
già che questo è il test che manca. La fase 7 cerca questi dati e fa il test su migliaia di cellule.

| # | Passo | Dati aperti (controllati il 2026-12-17) | La domanda nuova | Dimensione |
|---|---|---|---|---|
| S1 | **Le cellule della retina sprecano bit?** (regole in `docs/S1R.md`) | Karamanlis e Gollisch 2023, G-Node, DOI 10.12751/g-node.ejk8kx, licenza CC BY-SA 4.0. Cellule gangliari di topo e di marmoset (18 registrazioni, 7,8 GB), con rumore bianco e con film naturali per le stesse cellule. Gli autori chiedono di avvisarli se usiamo i dati in un paper. Seconda fonte: Ruda et al. 2020 (ratto, G-Node "RGC-population-failure", licenza CC0 in alcune versioni e CC BY-NC-ND in una: da controllare) | Per ogni cellula: il nucleo temporale dal rumore bianco, lo spettro dei film naturali, poi Φ(t) del Teorema 4. Quante cellule, e di quale tipo (ON, OFF, transitorie, sostenute), lasciano bit inutili con un segnale naturale? I filtri bifasici sono la previsione classica della "codifica efficiente". Il legame tra codifica efficiente e bit inutili è nuovo | giorni, PC |
| S2 | **Quale via di segnale del lievito cambia segno?** | Granados et al. 2018 (PNAS), Edinburgh DataShare, DOI 10.7488/ds/2214, licenza CC BY 4.0, circa 100 MB. 10 fattori di trascrizione (Msn2, Msn4, Dot6, Tod6, Sfp1, Maf1, Mig1, Mig2, Hog1, Yap1), 3 stress, più livelli, singole cellule | Il test di K4 (segno di R̂(λ)) su 10 vie e 3 stress. Il primo "calm B" misurato in una via di segnale vera, oppure 30 risposte "calm A" con finestre lunghe. Il confronto con i modelli di queste vie in BioModels (K1) | ore o giorni, PC |
| S3 | **E. coli con una finestra lunga** | Keegstra et al. 2017 (eLife 6:e27455), i file "source data" .mat della figura 1 (gradini e adattamento in singole cellule). Licenza dei file da controllare (eLife usa CC BY 4.0) | Il punto debole di K2 era la finestra di 4 s. Con l'adattamento completo il test dice sì o no per ogni cellula. È il test diretto della frase centrale del paper E | giorni, PC |
| S4 | **Dove nel cervello crescono i bit inutili?** | Allen OpenScope "Barcoding", DANDI 000563, licenza CC BY 4.0, 186 GiB (14 topi, Neuropixels). Flicker su tutto lo schermo (non è rumore bianco: i fotogrammi vicini hanno correlazione 0,49, vedi `docs/S4C.md`), neuroni in molte aree visive. Bastano i 14 file di sessione, 39,7 GiB | I nuclei temporali di migliaia di neuroni. La frazione con bit inutili cresce dalla retina al talamo alla corteccia? | settimane, sopra 1 GB: serve l'OK |

**Stato di S1 (2026-12-17).** Fatto. 1352 cellule con un film naturale, 190 risolte, 56 "sprecano bit" (29,5 %). Sprecano bit le cellule transitorie (topo) e parasol (marmoset), non le sostenute. Il guadagno è piccolo (mediana 0,15 %) e la causa è nota: queste cellule tolgono la media del segnale. Le regole S1R-t, S1R-s e S1R-c falliscono, quindi non c'è una scoperta.

**Stato di S1N (2026-12-17).** Fatto (docs/S1N.md). Nuovo bersaglio: seguire il cambiamento in 50 ms. Con questo bersaglio quasi tutte le cellule sprecano bit (1082 su 1084 risolte), transitorie e sostenute. La regola principale S1N-2 dà "nessuna differenza", quindi non c'è una doppia dissociazione e non c'è una scoperta. Un controllo a posteriori mostra che il risultato dipende dalla velocità dei filtri rispetto a 50 ms.

**Stato di S2 (2026-12-17).** Fatto. 30 condizioni (10 fattori × 3 stress): 13 "calm A", 5 "calm B", 12 non risolte. Anche il controllo senza stress dà un "calm B" (Hog1), quindi le regole non permettono una scoperta. Un candidato resta dopo i controlli: Sfp1 con 0,5 mM di H₂O₂ entra nel nucleo per circa 8 minuti e poi esce. Vale in 2 esperimenti indipendenti su 3.

**Stato di S3 (2026-12-17).** Fatto. 54 cellule di E. coli, 15 minuti dopo il gradino, con l'adattamento completo. La risposta media è "calm A", come dice il paper E: 49 cellule "calm A", 0 "calm B", 5 non risolte. Anche le 8 cellule che superano la linea di base durante l'adattamento restano "calm A" o non risolte. È una conferma, non una scoperta.

**Stato di S4 (2026-12-19).** Fatto (`docs/S4C.md`). 14 topi, 646 neuroni con un nucleo chiaro. Con un segnale calmo vicino a 1/f, circa il 3 % dei neuroni risolti spreca bit, sia nel talamo (LGd) sia in VISp sia nelle aree visive alte. La regola principale S4C-1 dà "nessun andamento", quindi non c'è una scoperta. Un controllo a posteriori: i neuroni che tolgono la media della luce (V(1) vicino a 0, etichetta "unusable") crescono da LGd (17 %) alle aree alte (32 %). Non era una regola.

**Ordine proposto:** S1 e S2 per primi (dati piccoli e aperti, il test è diretto), poi S3, poi S4.

**Regole, le stesse di sempre.** Ogni passo scrive le sue regole prima dei calcoli. Prima di guardare i dati scriviamo
anche quale risultato sarebbe una scoperta e quale no. Un risultato nullo, con un test forte, resta un risultato.

**Un limite onesto.** Il teorema è lineare. Un neurone ha una parte non lineare (la soglia degli spike). S1 e S4
testano la parte lineare (il nucleo del modello lineare-non lineare), e lo devono dire.

## Fase 8. Idee da fuori del progetto (nuova, 2026-12-22)

**Perché.** Le fasi 2-7 chiudono i conti con il nostro lavoro. La fase 8 apre un elenco di domande nuove, su dati
aperti, trovate con due ricerche a molti agenti. Il documento con tutte le proposte, i punteggi e i primi passi è
`docs/IDEE_2026-12-22.md`. Nessun passo è partito. Nessun agente ha potuto provare che un'idea è nuova: ogni primo
passo comincia con una ricerca completa in letteratura.

**Come sono state scelte.** Ogni agente ha letto un campo, ha cercato in rete e ha dato una probabilità onesta di
arrivare a un risultato pubblicabile. Poi altri agenti ("critici") hanno attaccato le idee migliori. Round 1: 62
agenti, 19 tenute, 8 critici, 4 superstiti. Round 2: 60 agenti, 43 tenute, 10 critici, 3 superstiti.

### I sette passi con un controllo del critico

| # | Passo | Dati aperti | Probabilità | Primo passo (1 giorno) |
|---|---|---|---|---|
| I1 | **Gli stock ittici "sovrasfruttati" sono scelti male** (R2-157). Un articolo su Science 2024 sceglie gli stock con l'ultima valutazione, poi confronta le valutazioni vecchie contro quella. La selezione da sola può dare il risultato | doi:10.5281/zenodo.12043237, CC BY 4.0 | **60 %** | Dividere le 756 coppie per stato vecchio e rifare il conto. Fermarsi se il divario è almeno +0,10, o il conto è almeno 19 |
| I2 | **I record dei test clinici cambiano dopo i risultati** (R2-132). Una parte dei test di ClinicalTrials.gov cambia esito primario, N, p o morti dopo la pubblicazione, a volte attraverso p = 0,05 | aact.ctti-clinicaltrials.org | **40 %** | Confrontare una vecchia istantanea AACT con l'ultima. Contare i numeri cambiati, controllarne 30 a mano. Fermarsi sotto il 2 % |
| I3 | **I confini di Markov non diventano quasi certi** (R1-037). La dimostrazione pubblicata divide per il caso peggiore | nessuno | 40 % | Scrivere l'insieme casuale esatto del Teorema 3 e ricavare il rapporto a legame debole |
| I4 | **I pannelli delle figure cambiano in silenzio** (R2-110) tra preprint e rivista | pmc.ncbi.nlm.nih.gov/tools/pmcaws/ | 35 % | Confrontare a occhio 30 coppie a caso, versione 1 contro rivista |
| I5 | **I numeri impossibili di PubMed non si correggono** (R1-027) | github.com/agbarnett/intervals | 35 % | Controllare a mano 50 PMID con E-utilities. Fermarsi sotto l'80 % di precisione |
| I6 | **L'entropia dei globuli rossi** (R1-008). Il fit di Science 2024 può avere un gemello passivo a entropia zero. La forma più forte della stessa idea (R2-108) è stata uccisa dal suo critico, e lo stesso attacco può valere qui | doi:10.5061/dryad.h44j0zpsw, CC0, 985 MB | 30 % | Calcolare i tre pesi passivi dalle tabelle pubblicate |
| I7 | **BatteryLife misura le condizioni di ciclo** (R1-039), non la vita della batteria | zenodo.org/records/19688272, CC BY 4.0, 30,9 GB | 25 % | Una soglia fissa, poi la mediana per dataset e un kNN sulle condizioni |

### Le idee tenute senza un controllo del critico

Nessun critico le ha attaccate. La probabilità è quella dell'agente che le ha trovate, quindi è
probabilmente troppo alta: nel round 2 i critici hanno abbassato 9 stime su 10. Il
documento `docs/IDEE_2026-12-22.md` dà per ognuna il dato, il lavoro più vicino e i punteggi.

| Probabilità | Idee |
|---|---|
| 50-55 % | il lento scivolamento di Cascadia: impulsi casuali imitano il "caos prevedibile" (R2-153, 55 %), l'intensificazione rapida degli uragani con dati in tempo reale (R2-128, 55 % per una rivista di settore, 15 % per un pubblico largo), la compressione dei punteggi FIDE del 2024 (R2-160, 50 %) |
| 45 % | il declino degli uccelli senza controllo sull'osservatore (R2-149), orologi dell'invecchiamento senza controllo (R2-134), il "68 % di acqua persa è falda" è contabilità di modello (R2-126), matrici di covarianza non valide in HEPData (R2-117), GH Archive perde eventi da maggio 2025 (R2-158), la perdita di carbonio del suolo può essere deriva di modello (R2-154) |
| 40 % | le celle perovskite "campione" stanno più in alto sopra la loro media (R2-103), i brillamenti solari (quale regione, non quando) (R2-111), le reti PM2.5 perdono più ore quando i vicini leggono alto (R2-148), il beacon NIST rompe le sue promesse di formato (R2-159) |
| 35 % | "AI batte DFT" senza un controllo giusto (R2-101), le sorgenti di neutrini si spostano con la rielaborazione (R2-118), i punteggi PGS riusano la loro coorte (R2-133), la previsione cervello-cognizione perde pendenza tra fratelli (R2-141), internet in ritardo sul ripristino della corrente (R2-145), lo strato "acqua liquida" su Marte non è richiesto dai dati (R2-152) |
| 30 % | le energie di adsorbimento spostano i vincitori del vulcano (R2-102), dopo una ritrattazione calano più le citazioni dirette (R2-119), i livelli di rischio dei coralli NOAA senza validazione (R2-123), un limite di Fisher sulle firme mutazionali separabili (R2-135), GIFT-Eval ha i valori nella sua stessa storia (R2-144), la legge d'impatto a radice quadrata (R1-031), il nucleo del recupero del sonno nella mosca (R1-038) |
| 25 % | la classifica del trasporto termico non separa i suoi modelli (R2-105), gli standard TAI non concordano (R2-120), la deformazione dei vulcani non aggiunge tempistica (R2-130), gli allarmi sepsi MIMIC usano esami futuri (R2-138), parte del punteggio ISIC viene dall'ospedale (R2-139), la biomassa forestale cambia segno tra versioni (R2-155), più 5 idee del round 1 (R1-010, R1-014, R1-015, R1-026, R1-060) |
| 15-20 % | prezzi negativi sotto la soglia del sussidio (R2-147), gli andamenti OMS senza controllo sul volume dei test (R2-131), la data dell'mpox (R2-137), più 4 idee del round 1 (R1-007, R1-034, R1-062, R1-041 al 10 %) |

### Le idee uccise

Round 1: TESS (R1-001), transizione di fase LLM (R1-021), acque reflue (R1-033), domanda di rete (R1-050). Round 2:
ritardi Gaia DR4 (R2-116), tabella dei transiti (R2-113), geni di resistenza nei MAG (R2-136), indice acustico
(R2-150), piene fluviali (R2-125), entropia dei globuli rossi come progetto (R2-108), la percentuale degli incendi
(R2-127). Il motivo di ogni uccisione è in `docs/IDEE_2026-12-22.md`.

### Che rapporto hanno con il nostro lavoro

Nessuna di queste idee usa il Teorema 4. Sono controlli su lavori altrui, su dati aperti, e usano le stesse forze del
progetto: risposta lineare e nuclei, metodi in frequenza, programmi semidefiniti, controlli a informazione zero,
regole scritte prima. I3 non richiede dati. I dati di I1 sono piccoli (419 KB). Per I2, I4 e I5 la dimensione dei download non è
controllata, e I2 richiede un account gratuito che apri tu.

**Regole, le stesse di sempre.** Ogni passo scrive le sue regole in un file `docs/*.md`, con un commit, prima dei
calcoli. Prima di guardare i dati scriviamo quale risultato è una scoperta e quale no.

## Fase 9. Idee da fuori del progetto, terzo giro (2026-12-24, scartata)

**Scartata dall'utente il 2026-12-26:** queste idee non c'entrano con il progetto. Il testo resta solo come archivio.

**Perché.** Le fasi 8 e 9 vengono dalle ricerche con molti agenti. Il terzo giro ha chiesto una cosa diversa: non
un errore altrui da correggere, ma un fatto nuovo che i dati aperti possono misurare per la prima volta. Il documento
con tutte le 60 proposte, i punteggi e i primi passi è `docs/IDEE_2026-12-24.md`. I rapporti degli agenti sono in
`docs/idee3/`. Nessun passo è partito.

**Come è andata.** 60 agenti, 60 rapporti, 1 solo FIRE. Poi 15 critici hanno attaccato le idee migliori: 10 sono
morte, 5 restano in forma più stretta. Il giro 1 aveva 41 FIRE su 60, quindi con questo brief gli agenti si
uccidono molto meno da soli. Il lavoro dei critici conta di più.

### Le cinque idee che hanno superato un critico

| # | Passo | Dati aperti | Probabilità (critico) | Primo passo (2 giorni) |
|---|---|---|---|---|
| N1 | **Quali prove di Lean si rompono a un aggiornamento** (259). Lo stile della prova cambia la probabilità di doverla riparare | github.com/leanprover-community/mathlib4 | **35 %** | Leggere 8 commit di aggiornamento e 60 eventi a mano. Fermarsi sotto 500 eventi o sotto il 70 % di vere riparazioni |
| N2 | **Chi legge una pagina di Wikipedia la ripara** (242). Il rischio di annullamento cresce con le visite umane, non con i bot | dumps.wikimedia.org | **30 %** | 5000 modifiche annullate del 2019, viste giornaliere, modello dentro la stessa pagina. Fermarsi se l'intervallo contiene 0 |
| N3 | **La pausa del cuore dopo una fibrillazione** (227) cresce con la durata della fibrillazione | physionet.org/content/icentia11k-continuous-ecg | **25 %** | Cercare le terminazioni spontanee in 50 pazienti. L'effetto noto è di circa 16 ms, quindi serve un margine più stretto |
| N4 | **Quanto il caldo accelera il canto** (234) di grilli e rane, dalle registrazioni dei cittadini | github.com/visipedia/inat_sounds | **25 %** | Solo la forma stretta: ritrovare le pendenze note da laboratorio per 3 specie notturne |
| N5 | **Un fulmine ne provoca un altro a distanza?** (211) Oppure dare il limite superiore | registry.opendata.aws/noaa-goes | **12 %** | Contare le coppie a 100-500 km contro un conteggio casuale che conserva il tasso |

### Le dieci idee uccise dai critici

Satelliti GNSS (212), scosse di laboratorio sul campo magnetico (218), impulsi dei fiumi (220), stati delle proteine
(221), mappe cryo-EM (222), etichette dei farmaci (237), pacchetti Rust (241), scacchi online (244), orario di arXiv
(249), vento solare (204). Il motivo di ognuna è in `docs/IDEE_2026-12-24.md`.

### Le altre 44 idee

Nessun critico le ha guardate, quindi la loro probabilità è quella dell'agente che le ha proposte. I critici hanno
abbassato tutte e 15 le stime che hanno controllato, quindi quei numeri sono troppo alti. La tabella completa, con
il dato aperto di ognuna, è nel documento.

### Un limite che vale per tutte

Nessun agente può dimostrare che un'idea è nuova. Ognuno ha fatto al massimo 3 ricerche in rete. Il primo passo
vero di ogni idea è una ricerca completa in letteratura. Nessun agente ha controllato le licenze.

## Fase 10. Idee che nascono dalla nostra base (nuova, 2026-12-26)

**Perché.** La fase 9 cercava fuori dal progetto. L'utente l'ha scartata: vuole passi coerenti con il lavoro già
fatto. Nel quarto giro ogni agente è partito dalla nostra base. Se l'idea stava in piedi anche senza il nostro
teorema, i nostri dati o il nostro codice, l'agente la licenziava. Tutte le 200 proposte sono in
`docs/IDEE_2026-12-26.md`. I rapporti sono in `docs/idee4/`.

| # | Passo | Cosa possiamo scoprire | Probabilità | Primo passo e regola di stop |
|---|---|---|---|---|
| B1 | **Correggere i nostri paper** (vedi sotto) | Niente di nuovo, ma un revisore può trovare questi errori prima di noi | non serve | Un problema alla volta, con una nota datata. I verdetti scritti prima non cambiano |
| B2 | **Il Teorema 4 per ogni canale** (313 e 309) | Con un segnale gaussiano, nessun canale causale fa meglio di un filtro lineare, nemmeno uno non lineare. Una regola simile vale per una via che cambia nel tempo. Toglie un limite scritto nelle note del paper E (`docs/E2.md`) | **35 %** (critico) | Scrivere le due dimostrazioni con tutte le ipotesi e cercare il risultato nei testi classici. Stop se esiste già: allora basta una citazione |
| B3 | **I segnali lisci** (361) | Un segnale liscio non è mai "calmo". Quante delle 4778 vie di K1 cambiano etichetta? | **35 %** (critico) | Dimostrare la regola con due condizioni, scrivere le regole, poi contare. Stop sotto il 5 % di vie cambiate o con un guadagno mediano sotto l'1 % |
| B4 | **Una cellula vera vicino alla linea** (396) | *V. alginolyticus* spreca bit? La sua risposta misurata esiste (Xie et al. 2015) | **15 %** (agente, nessun critico) | Leggere la curva nell'articolo. Stop se ha meno di un punto ogni 0,05 s, o se l'intervallo della differenza contiene 0 |
| B5 | **Perché il metabolismo è "calm B"** (323 e 336) | Quanto contano i cofattori (ATP, NAD) e quanto la saturazione degli enzimi, in 13-14 modelli | **15 %** (critico) | Tenere fermo un metabolita alla volta. Stop se i cofattori tolgono meno del 30 % dei "calm B" |
| B6 | **Quattro note brevi** | Due note per K (un limite ai bit utili, il test del ritardo), una per E (lo scarto del 2,5 %), una per J (cosa misura il learning rate) | troppo semplici da sole | Mezza pagina per nota |

**Ordine proposto:** B1, B2, B3, B6, B4, B5. (Dal 2026-12-27 vale l'ordine della fase 11.)

### I dettagli dei passi B2-B6 (aggiunti il 2026-12-27)

**B2. Il Teorema 4 per ogni canale.** Due enunciati, con le dimostrazioni rifatte a mano:
- *A.* Se il miglior predittore del segnale è lineare (vale per ogni segnale gaussiano), nessun canale causale supera un
  filtro lineare con |H| <= 1. Serve un segnale senza parte deterministica. Il canale deve dare in uscita la stessa legge
  del segnale. Prova numerica: 8 canali non lineari, nessuna violazione.
- *B.* In tempo discreto, con un orizzonte finito e una via che cambia nel tempo: ogni bit conta se e solo se la matrice
  simmetrica M è semidefinita positiva e la sua diagonale è positiva. Prova numerica: 124 matrici, nessuna violazione.
- Senza la predizione lineare, l'enunciato A è falso: due segnali acceso/spento danno un guadagno del 42 %.
- Rapporti: `docs/idee4/critics/C2.md` e `C6.md`. Posto: una sezione breve in E o K.

**B3. I segnali lisci.** Il segnale passa due stadi con velocità a < g. Ogni bit conta se e solo se valgono due condizioni:
K(g) <= K(a), e K(g)/g² <= K(a)/a². K non è zero in entrambi i punti. L'agente aveva scritto solo la prima. Prima
di contare, fissare a e g dai tempi di ogni modello e controllare la regola con il SDP di `experiments/e47` in 4 casi.
Il caso con più di due stadi non ha una dimostrazione. Rapporto: `docs/idee4/critics/C4.md`.

**B4. *V. alginolyticus*.** I bit sono sprecati se e solo se il ritardo medio della risposta supera il limite
t(1+4D_r t)/(1+2D_r t), con t = durata media di una corsa e D_r = diffusione rotazionale. Con τ₁ = 0,05 s il ritardo è
0,303 s, con 0,22 s è 0,380 s. Il limite è 0,332 s. Serve la curva misurata di Xie et al. (doi
10.1016/j.bpj.2014.11.3479). Finora ho letto solo l'abstract.

**B5. Il metabolismo.** Prima la forma più semplice (323): tenere fermo un metabolita alla volta, poi i cofattori
insieme, in 13 modelli. Aggiungere il fosfato alla lista di Teusink prima del calcolo. Stop anche se in più di 3
modelli un metabolita normale toglie più "calm B" del miglior cofattore. Poi la saturazione (336). Rapporto: `docs/idee4/critics/C7.md`.

**B6. Le quattro note.**

| Paper | Nota | Idee |
|---|---|---|
| K | La parte utile dei bit è al massimo (V1/M)², per ogni rumore del sensore | 304, 307, 308, 378 |
| K | Con un solo cambio di segno, positivo sul lato lento: i bit sono sprecati se e solo se un piccolo ritardo alza V | 316 |
| E | exp(-D)(1-δ)² <= e_C(δ) <= (1-δ)², con D = 0,043 per *E. coli*. Spiega lo scarto del 2,5 % | 380, 381 |
| J | Un filtro passa-tutto può portare a zero il learning rate senza perdere bit | 387 |

### B1. I problemi trovati nei nostri paper

| Paper | Problema | Stato del controllo |
|---|---|---|
| K e `docs/K3.md` | L'etichetta di *V. alginolyticus* dipende da τ₁. Con 0,05 s "usa ogni bit", con 0,22 s "spreca" | confermato |
| `docs/K3.md` | "Nessun nucleo è pubblicato" è falso: Xie, Lu e Wu, Biophys. J. 2015 | confermato dall'abstract |
| J (J4) | I 20 000 agenti finali hanno tutti k_T al limite numerico del codice, e il paper non lo dice | confermato |
| J (J4) | La relazione negativa tra U_C e la fitness in ambienti nuovi viene dal calore. Senza il calore il segno si inverte | solo il critico, su 5000 linee. Da rifare su tutte, con le regole prima |
| K (PE) | 2768 vie "robuste" vengono da un modello con solo 6 parametri stimati | confermati i 6 parametri |
| D | Lo scarto dell'11 % nella soglia è forse un effetto del fit | da controllare |
| D | I bit misurati con il rumore uniforme sono solo un limite superiore ai bit necessari | da controllare |

## Fase 11. Oltre la teoria lineare (nuova, 2026-12-27)

**Perché.** L'utente ha chiesto un altro giro uguale al quarto. Questa volta ogni agente ha ricevuto anche i motivi per cui le
vecchie idee sono morte. Tutte le 200 proposte sono in `docs/IDEE_2026-12-27.md`, i rapporti in `docs/idee5/`.

| # | Passo | Cosa possiamo dire di nuovo | Probabilità | Primo passo e regola di stop |
|---|---|---|---|---|
| C1 | **La regola esatta per i segnali accesi/spenti** (722, 701, 710; cambiato il 2026-12-30, prima era 531 e 533) | Nessuna ricodifica causale fa meglio della copia, se e solo se, dopo ogni passato, la media pesata di "tenuto acceso" meno "tenuto spento" non è negativa. Vale anche per vie non lineari. I dettagli sono nella fase 12 | **30-35 %** (due critici). La forma generale era già nota: 10 % | Vedi la fase 12 |
| C2 | **La scala dei segnali** (571 e 572, contiene B3) | Una sola funzione, K(√x), dice quali segnali una via usa del tutto. Una via con risposta sempre positiva non spreca bit di nessun segnale liscio comune, anche se è lunga | **30 %** (critico) | Scrivere le tre regole con le dimostrazioni. Poi il conteggio di B3, con le regole scritte prima |
| C3 | **Il filtro causale migliore con legge fissa** (514) | Il nostro teorema dice quando il filtro di un articolo del 2023 è ottimo, e quando un passa-tutto lo batte. Riguarda i segnali, non gli esseri viventi | **25 %** (critico) | Controllo con il SDP di `experiments/e47` in 3 casi. Stop se la differenza supera l'1 % |
| C4 | **Rifare J4 con agenti che usano davvero il sensore** | Oggi gli agenti evoluti sono quasi ciechi. Con un limite vero alla rigidità, l'informazione aiuta o no in ambienti nuovi? | non stimata: ripara il paper J | Scrivere le regole. Poi una prova con 100 linee. Stop se l'informazione dà ancora meno del 10 % del guadagno |
| C5 | **Tre note brevi** | 655 per J (un esempio molto migliore), 546 e 550 per K | 8-10 % | Mezza pagina per nota |

**Ordine proposto per le fasi 10 e 11 insieme:** B1, C1, C2 con B3, C4, B2, C3, B6 con C5, B4, B5.
(Dal 2026-12-30 vale l'ordine della fase 12.)

C1 e C2 insieme danno al paper K una sezione nuova: "quando ogni bit conta, oltre il caso lineare e calmo".

### Cosa cambia nella fase 10

- **B2 vale meno.** Freirich, Michaeli e Meir (arXiv 2306.02400) dimostrano già l'enunciato A per i segnali gaussiani con un
  numero finito di stati, in tempo discreto. Va citato. Restano nostri il tempo continuo, i segnali non gaussiani con
  predizione lineare e il controesempio. La stima per A scende dal 35 % al 15 %. L'enunciato B non cambia.
- **B3 entra in C2.** La regola a due stadi è un caso particolare.
- **B1 si allunga** con i problemi qui sotto.

### I nuovi problemi trovati (si aggiungono a B1)

| Dove | Problema | Stato del controllo |
|---|---|---|
| Paper J (J4) | **Gli agenti evoluti sono quasi ciechi.** L'informazione dà lo 0,007 % (mediana) del calo di ln Var(T), e mai più dello 0,53 %. Il resto è rigidità, che non costa quasi niente. Quindi J4 non dice come si comporta un agente informato | confermato su 1000 linee, e da due critici |
| `semcontrols` | Un punteggio sempre uguale supera il controllo `rocks_order` | confermato nel codice |
| `docs/A.md` (A5) | La frase "costa vita solo l'oscillazione tagliata dal bordo" vale solo se il rumore dentro la struttura è uguale in ogni direzione | solo il critico, con un controesempio |
| `docs/S3.md`, `README.md` | "3,5 volte" è il confronto con un sensore mescolato. Senza sensore il fattore è 2,1 | confermato nel testo |
| `docs/S6.md` | "Lo spazio protegge il tipo veloce" è troppo forte: il modello di confronto non è equo | solo il critico |

## Fase 12. La regola esatta per i segnali accesi/spenti (nuova, 2026-12-30)

**Perché.** L'utente ha chiesto un altro giro, con 100 agenti, e di aggiungere qui solo le idee che vincono. Tutte le proposte sono in
`docs/IDEE_2026-12-30.md`, i rapporti in `docs/idee6/`.

| # | Passo | Cosa possiamo dire di nuovo | Probabilità | Primo passo e regola di stop |
|---|---|---|---|---|
| C1 | **La regola esatta per i segnali accesi/spenti** (prende il posto del vecchio C1) | Per un segnale acceso/spento e una via qualsiasi, anche non lineare, una sola media decide se una ricodifica può aiutare. In più, la perdita di ogni ricodifica è la somma di questa media sui suoi scambi sbagliati | **30-35 %** (due critici) | Leggere Battaglini (2005) e Battaglini e Coate (2008), che trattano due tipi. Stop se la regola è già lì: allora basta una citazione e un paragrafo |
| C6 | **Il sensore acceso/spento con rumore** (704) | Se il segnale cambia con probabilità f e il sensore sbaglia con probabilità q, sopra la linea f = q(1 - q) nessuna ricodifica aiuta. Sotto la linea può aiutare | **30 %** (critico) | Un giorno per scrivere un esempio esplicito sotto la linea. Stop se non si trova: resta solo la prima metà |
| C7 | **Le note per il paper K** | Vedi l'elenco qui sotto | meno del 10 % ognuna | Una o tre righe per nota |

**Ordine proposto per le fasi 10, 11 e 12 insieme:** B1, C1, C2 con B3, C4, C6, B2, C3, B6 con C5 e C7, B4, B5.

### I dettagli di C1

- **La formula.** D(h) = integrale di exp(-(a+b)τ) per [risposta con segnale tenuto acceso - risposta con segnale tenuto spento],
  dopo il passato h. I tassi del segnale sono a e b. La copia è la migliore se e solo se D(h) ≥ 0 per quasi ogni passato.
- **Controlli già fatti (prima del passo, quindi di prova).** La dimostrazione rifatta a mano. 8610 casi esatti su 8610 in tempo discreto. 4 casi su 4 in
  tempo continuo con una via non lineare che si adatta. Gli script sono in `docs/idee6/own_checks/`.
- **Limiti.** Solo due livelli. In tempo discreto con a + b > 1 la regola è diversa. "Ogni passato" deve diventare "quasi ogni passato".
- **Cosa citare.** Pavan, Segal e Toikka (*Econometrica* 2014) e Battaglini e Lamba (*Theoretical Economics* 2019, Proposizione 2):
  contengono già il caso generale, in economia.

### Le note di C7

- **La sopravvivenza resta fuori** (703). La regola vale per la covarianza. In un esempio con due bit la copia dà il 25 % di
  sopravvivenza, una ricodifica il 50 %. Il paper K lo deve dire.
- **Una sola via** (717). Un gruppo di cellule con un'uscita comune può guadagnare da ricodifiche diverse.
- **Non serve un segnale di Markov** (706), se un "acceso" più recente conta sempre più di tutti quelli vecchi.
- **Anello chiuso** (718). La regola vale per la ricompensa, non per la covarianza.
- **Cancellare parte del segnale** (800). Un sensore vero perde segnale, non lo riscrive. Se la via non satura, nessuna cancellazione
  aumenta la covarianza. Se satura, può aiutare.

### Un problema nuovo (si aggiunge a B1)

- `docs/idee5/critics/D2.md` esclude l'adattamento nella chemiotassi. È giusto per una concentrazione con tre o più livelli, è
  sbagliato se l'ingresso è la velocità (rapporto 715, confermato dal critico E4).

## Le decisioni che servono da te

| # | Decisione | Perché serve | Blocca |
|---|---|---|---|
| A | Aprire la PR di `niche-k` e unirla a `main` | I paper citano GitHub. Oggi un lettore non trova i file citati | tutti e quattro i paper |
| B | Scegliere una licenza per il codice (proposta: MIT per il codice, CC BY 4.0 per i testi e i dati) | Senza licenza nessuno può riusare il codice in modo legale | niente, ma serve prima di arXiv |
| C | Mandare le email 1 e 3 (`docs/EMAIL_BOZZE.md`) | Sono il "cancello" che ci siamo dati per i paper J, E e D | J, E, D |
| D | Trovare chi fa da garante su arXiv (endorsement) | arXiv lo può chiedere al primo caricamento | il primo paper |
| E | Aprire un account Zenodo (gratuito) | Dà un DOI fisso al codice e ai dati. Tutti e tre i referee lo hanno chiesto | le riviste, non arXiv |
| F | Dare l'OK ai download grandi (sopra 1 GB) e ai calcoli lunghi | Regola del progetto | le fasi 3 e 4 |

## Fase 0. Mettere in ordine il progetto (ore, solo qui sul PC)

**Stato al 2026-12-11:** fatti 0.2, 0.3 (MIT per il codice, CC BY 4.0 per testi e dati), 0.4, 0.5 e 0.6. 0.1 e 0.7
aspettano le decisioni A ed E.

| # | Passo | Dimensione | Da cosa dipende |
|---|---|---|---|
| 0.1 | PR di `niche-k` su GitHub, con il browser | ore | decisione A |
| 0.2 | Fissare le versioni esatte dei pacchetti (`requirements-lock.txt` con Python 3.14.3, numpy 2.5.3, scipy 1.18.1, libroadrunner 2.12.0 e gli altri) | ore | niente |
| 0.3 | Aggiungere `LICENSE` | minuti | decisione B |
| 0.4 | Togliere dai `main.tex` il commento "DRAFT, not compiled" e correggere l'inizio di `ARXIV_GUIDA.md` | minuti | niente |
| 0.5 | Rifare gli zip per Overleaf/arXiv dei quattro paper (lo zip di J è vecchio: non ha la nota su U_C) | minuti | niente |
| 0.6 | Test automatici per il codice di K (e41, e42, e43) e per la formula dei residui di K5 | giorni | niente |
| 0.7 | Archivio Zenodo: il codice (una versione con DOI), i 1075 file di BioModels, `cluster_out_j` (1,3 GB) e `cluster_out_k` (circa 1 GB) | giorni | decisione E |

## Fase 1. I quattro paper su arXiv (settimane, quasi tutto attesa)

Ordine: F, poi D, poi J, poi E. È lo stesso ordine di `ARXIV_GUIDA.md`.

### Correzioni piccole che servono a tutti (ore)

**Stato al 2026-12-11:** fatte tutte le correzioni di questa sezione, e `PROOFS.md` del paper J (con la
Proposizione 2 e uno script che la controlla). Restano le email 1 e 3, il garante di arXiv e la PR.

- **Citazioni nuove.** La ricerca ha trovato lavori che un referee citerà di sicuro. Li ho controllati su Crossref o arXiv:
  - Tanaka, Esfahani e Mitter, IEEE TAC 2018, doi:10.1109/TAC.2017.2709618 (controllo LQG con la minima informazione
    diretta). Va nei paper E e J, con un paragrafo che dice cosa è nuovo da noi.
  - Kostina e Hassibi, IEEE TAC 2019 (lo stesso tema). Paper E e J.
  - Das e ten Wolde, arXiv:2607.26798 (2026): in E. coli il moto dipende dall'informazione nei due sensi tra sensore e
    motore. Paper E.
  - Chen, Leighton, Clark ed Emonet, arXiv:2607.26295 (2026): i flussi di informazione prevedono la navigazione di
    batteri, vermi e mosche. La produzione di entropia la prevede male, come nel paper J. Paper E e J.
  - Brand et al., GLOBECOM 2024, doi:10.1109/GLOBECOM52923.2024.10901664: la prima informazione semantica per la
    chemiotassi. Paper E e D.
  - Tjalma et al., PNAS 2023, doi:10.1073/pnas.2303078120: "i bit più informativi costano di più". Il paper E deve dire
    perché questo non è in contrasto con "ogni bit conta".
  - Il paper J cita Matsumoto, Sasa e Dechant solo come arXiv. Ora è J. Stat. Mech. 2025, 093202,
    doi:10.1088/1742-5468/adf4be.
- **Frasi vecchie dopo K5.** Paper E, righe 256-260, e paper J, righe 434-438: K5 ora risponde alla domanda che il testo
  lascia aperta. Da aggiornare con l'etichetta "post hoc".
- **Nota su U_C nel paper J.** Aggiungere "un controllo dopo i dati" e i 3 casi con r = 0.
- **Paper E.** Il numero "2,5 % per δ ≤ 0,5" non è in nessun file di risultati. Va aggiunto al file `e40`.
- **Paper E.** Una frase nella discussione: la condizione del teorema non vale sempre. In BioModels fallisce in circa un
  segnale su quattro (K1).

### Per ogni paper

| Paper | Cosa manca prima di arXiv | Dimensione |
|---|---|---|
| F | Niente di suo. Le correzioni comuni e la decisione A | ore |
| D | La risposta del gruppo di Rochester (email 3), oppure 3 settimane di attesa | attesa |
| J | **(fatto: `paper_j/proofs/PROOFS.md` ha la Proposizione 2 e la numerazione del paper)** Il controllo delle dimostrazioni (email 1) | attesa |
| E | Il controllo dei due teoremi (email 1 o 2) | attesa |

## Fase 2. Teoria (giorni o settimane)

**Stato al 2026-12-11:** T1 fatto (`docs/proofs_k/`: la dimostrazione completa, il caso al bordo chiuso, 11
controlli che passano). T2 fatto come controllo dopo i dati: le etichette esatte, senza griglia, coincidono con quelle
della griglia in tutti i 1388 sistemi di J1 e nei 4000 di J3 provati. T2 non toglie gli errori di K5f: quelli vengono
dalla tolleranza di `used_flow` (passo J4). J4 fatto il 2026-12-11 (`docs/J.md`, J3-tol): nessun verdetto cambia.
T3 fatto il 2026-12-12 (`docs/T3.md`): il programma SDP ritrova l'ottimo esatto del paper E entro l'1,7 % e il
margine del Corollario 4.2. Sopra il margine misura quanti bit sono sprecati (22 % a 1,2 volte il margine). Per le
oscillazioni veloci serve un passo fine: con Δ = 1/6 s e Δ = 0,1 s lo spreco a Ω/λ = 10 è 90 % e 91 % (T3e, N = 200).
T4 e T5 sono fatti (2026-12-14).

**Fase 3, stato al 2026-12-12:** K4a (ERK) e K4b (Msn2) fatti (`docs/K4.md`). In tutti e due il controllo sintetico
passa e il controllo del fit lineare fallisce. ERK: il nucleo medio non ha zeri reali ("calm A") in 5 file su 6.
Msn2: i nuclei hanno artefatti, quindi K4b non dice nulla sul teorema. Dryad ora chiede un login per scaricare i file.
K4c (NF-κB dopo TNF, ridotto) fatto (`docs/K4c.md`): la risposta media è "calm A" in tutte le fasi del ciclo, e solo
1 cellula su 99 è "calm B". Il controllo sintetico fallisce di una cellula (3 % contro 2 %). La durata del ciclo di
ogni cellula non è nei dati aperti, quindi il confronto con il ciclo è solo per gruppi.
K3 (batteri che invertono, solo modello) fatto (`docs/K3.md`): con il nucleo di E. coli, *V. alginolyticus* usa
ogni bit, ma con un margine piccolo. Con un nucleo 1,84 volte più lento spreca bit (18 % a 3 volte, 80 % a 10 volte).
Il controllo K3a fallisce per la griglia dell'integrale, non per le etichette.
K3p (*P. putida*, parametri da Theves et al., EPL 2015) fatto: un'inversione da sola non spreca bit. Con tempi di
corsa a picco (k = 3) e cellule nel canale, il teorema dice "wasted" anche con il nucleo di E. coli, ma lo spreco è
minimo e l'SDP con 6 s non lo vede (K3p-2 "do not agree"). Con 12 s di memoria l'SDP trova il 4,7 % (post hoc).
K8 (E. coli e ampicillina, Dryad rr4xgxdbj) fatto (`docs/K8.md`): la crescita di una cellula ogni 4 min è troppo rumorosa,
il 79 % delle cellule resta "unresolved". Le cellule risolte sono quasi tutte calm A (377 contro 8). Il legame con la
sopravvivenza non è testabile (solo 8 cellule calm B). Il controllo K8-s fallisce di poco (2,07 % contro 2 %).
(Per K3p: con un nucleo 3 volte più lento lo spreco è del 19,5 %.)
K1-m fatto (`docs/K1m.md`): il 99,8 % delle vie "calm B" risolte viene da due percorsi di segno opposto (anticipo
in avanti incoerente, in senso largo). La retroazione negativa da sola non dà mai "calm B": lo dice un lemma, e i
dati non hanno eccezioni. Ma l'incoerenza non basta: solo il 28 % delle vie incoerenti è "calm B". L'82 % delle vie
"calm B" è in 14 modelli del metabolismo. K1m-a e K1m-4 falliscono per motivi numerici (vedi i controlli post hoc).
K4d (NF-κB nei macrofagi, Dryad 8cz8w9h3d) fatto (`docs/K4d.md`): 14 gruppi su 19 hanno la risposta media "calm A".
Nessun gruppo scende sotto l'inizio dopo il picco. L'unico gruppo "calm B" è Pam3CSK4 alla dose più bassa: un piccolo calo
all'inizio, poi una salita lenta. K4d-2 è "unclear": TNF, LPS, Pam3CSK4 e CpG "calm A", poly(I:C) "unresolved".
K1-r fatto (`docs/K1r.md`): K1r-a e K1r-d passano (il teorema vale su 1484 punti nuovi). K1r-b fallisce (91 % contro
95 %): il Jacobiano di K1 sbaglia dove una specie ha concentrazione quasi zero (passo 10⁻¹⁵). Con il Jacobiano esatto
cambiano 11 etichette su 4778, e "calm B" va da 1290 a 1293. K1r-c fallisce per 16 punti, 3 in un modello quasi instabile.
K2 (chinasi di E. coli, Dryad nvx0k6dzz) fatto (`docs/K2.md`): nei 4 s dopo un gradino di attrattore, tutti i 710
gruppi risolti sono "calm A", nessuno "calm B". Solo lo 0,52 % delle cellule risolte è "calm B". Il test è debole: la
finestra di 4 s non vede l'adattamento lento. Post hoc: nei file 240202 il primo valore di `s` è sbagliato, quindi K2-0
non è un vero controllo. Un falso gradino prima del gradino vero dà 0 gruppi "calm B" su 479.
K7 (mosche nel fumo, Dryad 4j0zpc87z) fatto (`docs/K7.md`): la velocità controvento, quella trasversale e l'odore
hanno un'autocovarianza positiva che scende con il ritardo (0,2-10 s). Quindi sono "calm-compatible", e K7-1 è
"calm", contro la nostra previsione. Post hoc: anche le singole mosche non nascondono un'oscillazione. I dati dei
vermi (figshare 21737303) non hanno licenza, e K7 non li usa.

| # | Passo | Perché | Dimensione |
|---|---|---|---|
| T1 | **(fatto, `docs/proofs_k/`: dimostrazione completa, 11 controlli passano)** Scrivere il Teorema 4 come `PROOFS.md` con uno script di controllo. Chiudere il caso al bordo (min Φ = 0 o Ψ = 0) | Il paper E, il paper J e tutto K ne dipendono | giorni |
| T2 | **(fatto come controllo dopo i dati: etichette esatte uguali a quelle della griglia)** **Test esatto con la matrice di Pick** al posto della griglia in K1 e K5 | Toglie gli errori di tolleranza di K5f e dà un certificato esatto per ogni via | giorni |
| T3 | **(fatto, `docs/T3.md`: l'SDP ritrova l'ottimo del paper E entro l'1,7 %)** Scrivere il problema causale del paper E come il problema SDP di Tanaka, con la sopravvivenza come costo | È la risposta più forte al rischio di "già fatto" (vedi sotto). Dà risultati esatti per sistemi con più variabili | settimane |
| T4 | **(fatto, `docs/T4.md`: verdetto "invalid" per 11 reti rigide; il prezzo scende di 4-5 volte in J1, di 1,7 in J3)** Un prezzo più stretto per U_C (con la disuguaglianza di Matsumoto, Sasa e Dechant) | Oggi U_C è lo 0,2-3 % del calore: il limite è largo | settimane |
| T5 | **(fatto, `docs/T5.md`: è falso in generale, 65 controesempi su 2000 reti in equilibrio)** Dimostrare U_C ≤ σ_chem (vale in 381 778 reti su 381 778, ma non è dimostrato) | Rafforza il paper J | settimane |

**Il rischio di "già fatto".** Il lavoro più vicino è la teoria del controllo "rate-cost" (Tanaka 2018, Kostina 2019).
Un referee può dire che il nostro ottimo con perdita δ è un caso speciale. Le nostre differenze: un canale fisso, un tasso
di apprendimento con un prezzo in calore, e il teorema "a perdita zero". T3 trasforma il rischio in un risultato.

## Fase 3. Esperimenti su dati aperti (il cuore della roadmap)

Il teorema dice dove cercare bit inutili: segnali che oscillano, o risposte che cambiano segno. Questi sono i dati
aperti migliori che abbiamo trovato. Ho controllato titolo, licenza e dimensione di ognuno il 2026-12-10.

| # | Passo | Dati aperti | Licenza, dimensione | Cosa possiamo calcolare | Valore |
|---|---|---|---|---|---|
| K4a | **(fatto, `docs/K4.md`: il controllo del fit fallisce, quindi le etichette valgono solo per la parte lineare)** **ERK con luce a caso** | Zenodo 7808385: impulsi di luce a tempi casuali su optoFGFR, risposta ERK in singole cellule | CC BY 4.0, 724 MB | Il nucleo K(t) di ogni cellula da un ingresso noto e casuale. Poi il test del Teorema 4 cellula per cellula | il più alto |
| K4b | **(fatto, `docs/K4.md`: il controllo del fit fallisce in 6 promotori su 9)** **Msn2 nel lievito** | Dryad 97vt8: impulsi di Msn2 con frequenza e ampiezza fissate, e l'espressione dei geni bersaglio. Più Zenodo 2755026 (ogni 2,5 minuti) | CC0, 37 MB, più CC BY 4.0, 311 MB | Ingresso controllato che pulsa: il caso B del teorema, su dati veri | alto |
| K4c | **(fatto, `docs/K4c.md`: il controllo K4c-s fallisce; la risposta media è "calm A", 1 sola cellula "calm B")** **NF-κB e ciclo cellulare** | Dryad th18q: NF-κB ed E2F dopo TNF, con la durata del ciclo delle stesse cellule | CC0, 19 MB | Un esito della stessa cellula (quando si divide). È la cosa più vicina a una "sopravvivenza" | alto |
| K4d | **(fatto)** **NF-κB nei macrofagi** | Dryad 8cz8w9h3d: 5 segnali a 3 dosi, ogni 5 minuti | CC0. Tutto è 11 GB, ma i file utili sono sotto 60 MB | Il confronto tra segnali diversi nella stessa via | medio |
| K3 | **(fatto, `docs/K3.md`: "ogni bit conta" a f = 1; bit sprecati solo a f ≥ 3)** **Batteri che vanno avanti e indietro** | Dryad 6t1g1jxfj: *Vibrio anguillarum* con impulsi di nutrienti ogni 3, 10, 33 o 100 s, e il nutriente che ogni cellula incontra | CC0, 426 MB | La previsione "E. coli usa ogni bit, un batterio che inverte può sprecarne". Le tracce sono corte (1,25 s): il test resta parziale | medio |
| K2 | **(fatto)** **E. coli, chinasi** | Dryad nvx0k6dzz: FRET della chinasi in singole cellule dopo gradini noti | CC0, 251 MB | Il nucleo K̂(s) di ogni cellula. Non esistono dati aperti con chinasi e nuoto della stessa cellula: il test resta a metà | medio |
| K7 | **(fatto, solo mosche)** **Vermi e mosche (nuovo)** | I dati di Chen et al. 2026 (oltre 600 ore di vermi, 13 ore di mosche). Il loro GitHub (emonetlab/navigation-info-loop) dava 404 il 2026-12-13. I dati vengono da due paper: mosche, Demir et al. eLife 2020, Dryad 4j0zpc87z. Vermi, Chen et al. eLife 2023, figshare 21737303 | Controllato il 2026-12-13. Mosche: CC0, il file utile `ComplexPlumeNavigationPaperData.mat` è 1,75 GB (tutto il dataset 30,5 GB, quasi tutto video). Vermi: 1,29 GB (`Chen_flow_2022.zip`), e il record figshare non ha una licenza. Tutti e due sopra 1 GB: serve l'OK | La previsione: i batteri non sprecano bit, vermi e mosche possono. I loro segnali oscillano | alto, se i dati sono aperti |
| K8 | **(fatto, `docs/K8.md`: il controllo K8-s fallisce; solo 8 cellule "calm B", troppo poche per il test)** **E. coli e antibiotico (nuovo)** | Dryad rr4xgxdbj: madre-macchina con ampicillina ripetuta e sopravvivenza di ogni cellula | CC0, 33 MB | Una sopravvivenza vera, misurata, per ogni cellula | medio |

Dati che NON usiamo, o non ancora:
- HMS LINCS 20300 (ERK in MCF 10A): il 2026-12-10 il server dava errore (HTTP 500), e i termini d'uso non sono una
  licenza CC.
- Dryad 66t1g1k3q (ERK in cellule staminali di topo): 31 GB di immagini, senza tracce. Serve segmentare le cellule.
- Zenodo 824793 (operone lac): 39 GB in tutto.
- Zenodo 10894034 (P. putida): licenza CC BY-NC-ND, che non permette lavori derivati.

**Il problema comune a K2, K3 e K4.** Le cellule non hanno una "sopravvivenza" misurata. Per ogni passo bisogna fissare
prima dei calcoli quale grandezza fa da sopravvivenza (per esempio, la durata del ciclo in K4c). Questa scelta è il
punto debole, e va scritta nelle regole.

**Ordine proposto:** K4a e K4b per primi (dati piccoli o medi, ingresso controllato, licenza aperta), poi K4c e K3,
poi K7 se i dati sono aperti.

## Fase 4. Allargare il setaccio K1

| # | Passo | Dimensione |
|---|---|---|
| K1-m | **(fatto)** **Guardare le 1290 vie "calm B" della famiglia I.** Quali circuiti sono? Anticipo in avanti incoerente, adattamento, retroazione negativa? È il contenuto biologico di K1, e nessuno lo ha ancora guardato | giorni |
| K1-r | **(fatto)** Rifare K1b, K1c e K1d come regole scritte prima, con i metodi migliori dei controlli post hoc (un Jacobiano esatto dall'SBML, l'integrale in scala logaritmica, la griglia fine) | giorni |
| K1-v | **(fatto, `docs/K1v.md`: con una spinta, 91 % "calm B")** Una seconda sopravvivenza (una varianza, come nel paper J) | giorni |
| K1-x | **(fatto, `docs/K1x.md`: 166 modelli entrano, 37 % "calm B" contro il 26 %, verdetto "higher")** Più modelli: i 1474 non curati di BioModels in SBML (vedi la sezione "Archivi di modelli") | giorni |
| K1-e | **(fatto, `docs/K1e.md`: 75 modelli entrano, solo 12 con segnali; il controllo K1e-c fallisce, quindi i verdetti non valgono)** Recuperare circa 100 dei modelli esclusi per eventi o regole di velocità, come famiglia nuova | giorni |
| K1-o | **(fatto, `docs/K1o.md`: 67 dei 185 modelli instabili sono cicli limite, 23 % "calm B" nella famiglia I, nessuna differenza)** Un setaccio per i modelli che oscillano (ritmo circadiano, ciclo cellulare, calcio) | settimane |
| K1-p | **(fatto, `docs/K1p.md`: 198 reazioni con un prezzo in 29 modelli, 1 ATP = 27 bit; il confronto calm B / calm A non è possibile con 9 modelli)** **Il prezzo di un bit in ATP.** Con le energie libere di reazione di eQuilibrator, dare un costo in calore alle vie di K1 | settimane |
| KP | **(bozza 3, `paper_k/`, 2026-12-16)** **Un paper breve su K:** "una legge o un'eccezione". Teorema 4, K1n, K5, e le regole fallite dette chiaramente | settimane |

## Fase 5. Continuare i paper J, D ed F

| # | Passo | Dimensione | Dove gira |
|---|---|---|---|
| J4 | **(fatto, `docs/J.md`, J3-tol: nessun verdetto cambia)** Rendere relativa la tolleranza di `used_flow`, ricalcolare le 104 reti e le statistiche di J3. Poi controllare J4 e J4c | ore o giorni | PC |
| J7 | **(fatto, `docs/J7.md`: con il 99 % del guadagno il rapporto resta 406, quindi il risultato non dipende dal vincolo esatto)** L'esempio "S_Z/q_X = 500" con una tolleranza (tenere il 99 % del guadagno). Lo ha chiesto il referee | ore | PC |
| J8 | **(fatto, `docs/J8.md`: q_X sbaglia di più dell'1 % in 1 rete su un milione; con le coordinate scalate è esatto e nessun risultato di J3 cambia)** Il numero di condizione di S su tutte le reti di J3 (il referee: q_X può sbagliare del 15 %) | giorni | PC |
| J13 | **(fatto 2026-12-16, `docs/J13.md`: J13-a fallisce, J13-1 sì ma debole, J13-3 non deciso)** Un nuovo disegno per J4c (oggi non conclusivo) | settimane | cluster |
| D3 | **(fatto, `docs/D3dt.md`: con Δt = 0,005 la soglia non sale, quindi il passo di tempo non è la causa)** Un calcolo mirato con v = 30 e Δt = 0,005, per provare la causa di D1c | ore | PC |
| D2 | **(fatto 2026-12-19 sul PC, `docs/D2open.md`: i controlli restano uguali; Euler spiega l'efficacia di Kuramoto; la soglia del forager no)** La variazione delle scelte aperte del modello di Rochester | settimane | cluster |
| D8 | **(fatto, `docs/D8.md`: Brand, Ruzzante, Piñero, Exo-Daisy)** Controlli a informazione zero per altri lavori di informazione semantica (Brand 2024 e altri) | settimane | PC |
| F1 | **(fatto, `docs/F1bias.md`: con la stessa griglia la copia è esatta e la spiegazione del paper F passa tutti e tre i test)** Il controllo dell'errore sistematico di CLD contro il numero di celle piene (i dati ci sono già) | ore | PC |

## Fase 6. Esperimenti di teoria su modelli (settimane)

- **(fatto, `docs/E6.md`: con un segnale gaussiano ogni bit conta anche per un recettore non lineare, Proposizione 5; il controllo E6-s fallisce per uno stimatore distorto, il controllo post hoc passa; E6b con PWS: i bit calano come il moto, 0,42 del lineare a 8 mm⁻¹)** **Ogni bit conta, oltre il caso lineare.** Il modello dettagliato del recettore di E. coli, con il metodo esatto PWS
  (path weight sampling). Un filtro causale tiene il moto con meno informazione quando la non linearità conta?
- **(fatto, `docs/E7.md`: CheY-P passa il 95 % dei bit della chinasi, un motore il 42 %; nessuno stadio spreca i suoi bit, ma ogni stadio arriva a circa 0,5 del limite, dopo la correzione del limite)** **Dove si perde l'informazione "sprecata".** Applicare il teorema a ogni stadio: recettore, chinasi, CheY-P, motore.
  Risponde al dibattito "E. coli è bravo nella chemiotassi?" (Mattingly 2026, Endres 2026).
- **(fatto, `docs/E8.md`: con prezzi diversi il filtro più economico risparmia fino al 56 % più di un guadagno semplice; con un prezzo piatto ogni bit vale circa lo stesso)** **Bit con prezzi diversi.** Ripetere l'ottimo con perdita δ, dove ogni bit costa la sua potenza chimica (come in
  Tjalma 2023).

## Archivi di modelli e di parametri

Il quarto sub agente ha controllato ogni archivio il 2026-12-10. Io ho controllato di nuovo il numero dei modelli non
curati di BioModels (1717, di cui 1474 in SBML).

| Archivio | Cosa contiene | Licenza | A cosa ci serve | Valore |
|---|---|---|---|---|
| **BioModels, modelli non curati** (biomodels.org) | 1717 modelli, 1474 in SBML, 676 con l'etichetta "ODE" | CC0 | **K1-x:** circa 600-700 modelli in più, con lo stesso codice e la stessa regola SHA-256. Sono di qualità più bassa | il più alto |
| **eQuilibrator** (equilibrator-api, Python) | Le energie libere ΔG di circa 500 000 composti, con le correzioni per pH e forza ionica | MIT | **K1-p e paper J:** il calore di una via di K1 nel suo stato stazionario, quindi un prezzo per bit. 1 ATP vale circa 28 k_B T ln 2. La prima installazione scarica circa 1,5 GB | il più alto |
| **Dissipazione di Gibbs di cellule intere** (Nature Metabolism 2019, doi:10.1038/s42255-018-0006-7) | Il calore misurato di lievito ed E. coli, con un tetto uguale nei due organismi | dati del giornale | **Paper J:** un tetto misurato al calore di una cellula, quindi un tetto ai bit che una cellula può pagare | alto |
| **ODEbase** (odebase.org) | 662 modelli di BioModels con le equazioni in forma simbolica | non dichiarata | **K1-r:** un Jacobiano esatto per i 29 modelli in cui roadrunner falliva (K1b) | alto |
| **Raccolta PEtab** (GitHub, Benchmark-Models-PEtab) | 35 modelli con dati misurati e parametri stimati, con la loro incertezza | BSD-3 | Quanto cambia l'etichetta "calm B" dentro l'incertezza dei parametri | alto |
| **SABIO-RK** e **BRENDA** | Leggi cinetiche e costanti misurate (kcat, Km) | SABIO-RK: solo uso accademico. BRENDA: CC BY 4.0 | **Reti casuali del paper J:** costanti prese da dati veri, non da una scelta nostra | medio |
| **Rhea**, **Reactome**, **SIGNOR** | Reazioni bilanciate, vie, grafi causali con segno | CC BY 4.0 o CC0 | Le topologie vere e i segni, per i circuiti di K1-m | medio |
| **JWS Online**, **CellML/PMR** | 826 e 1108 modelli, molti oscillatori del calcio e del ciclo cellulare | JWS: non dichiarata. PMR: per lo più CC BY 3.0 | Un secondo controllo dei modelli di K1, e oscillatori. PMR richiede una conversione di formato | medio |
| KEGG, MetaCyc | Vie e reazioni | **Non aperte** (KEGG: solo uso accademico, i dati in blocco sono a pagamento. MetaCyc: abbonamento) | Da non usare per dati che pubblichiamo | basso |

**Modelli oscillanti.** BioModels ha 75 modelli sul ritmo circadiano, 199 sul ciclo cellulare e 126 sul calcio. Con
una lista di ricerca fissata prima, i 185 modelli "instabili" di K1 si possono dividere in cicli limite e altre
instabilità. È un K1 per i segnali che oscillano.

**I modelli esclusi per eventi o regole di velocità.** Il sub agente ne conta 287 tra i modelli curati: 136 con soli
eventi, 119 con sole regole di velocità, 32 con tutte e due. (K1 ne esclude 283 per questo motivo, perché 4 modelli
cadono prima per un'altra regola.) Una prova rapida, NON con il codice di K1 e con versioni approssimate delle regole
1-4, dà questi numeri:
- senza gli eventi, 60 modelli su 136 entrano;
- con le regole di velocità come variabili di stato, 39 su 119 entrano. Altri 37 non sono provati, per un errore dello
  script e non dei modelli.

In tutto circa 100 modelli in più, forse fino a 115. Attenzione: un modello senza i suoi eventi è un modello diverso.
Per questo la regola deve togliere solo gli eventi legati al tempo (per esempio uno stimolo che parte a t = 100), e i
modelli recuperati vanno in una famiglia nuova, con regole scritte prima (passo K1-e della fase 4). Gli script della
prova non sono nel repository.

## Calcolo: cosa gira dove

| Lavoro | PC di casa (4 core) | Cluster |
|---|---|---|
| Fase 0, fase 1, T1, T2 | sì | no |
| K4a, K4b, K4c, K3, K2, K8 | sì (dati sotto 1 GB) | no |
| K1-r, K1-x, K1-m | sì (K1 intero dura circa 2,4 ore) | se i modelli diventano molti di più |
| J8 | sì (fatto sul PC, 2,8 ore su 4 core) | no |
| J13, D2 | no | sì (J13 fatto, 8 lavori da 72 core) |

## Regole di lavoro (le stesse di prima)

- Le regole di ogni passo vanno nel suo file `docs/*.md` con un commit, prima dei calcoli.
- Ogni controllo dopo i dati porta l'etichetta "post hoc". I verdetti scritti prima non cambiano.
- Ogni download ha un checksum controllato. Prima di un download sopra 1 GB chiedo l'OK.
- Prima di un calcolo pesante sul PC di casa chiedo l'OK.
- I dati di altri si citano con il loro DOI, e si rispettano le loro licenze.
- Si lavora su un ramo, con una PR. L'utente unisce a `main`.
