# Guida: i quattro paper su arXiv

Scritta il 2026-12-09, aggiornata dopo le review e il 2026-12-11. I paper sono bozze. Ogni cartella ha il suo
`main.pdf`, compilato con Tectonic su questo PC (vedi la sezione 0). Gli zip per Overleaf e arXiv sono del 2026-12-11.
I passi che restano prima di arXiv sono anche in `docs/ROADMAP_NEXT.md` (fase 1).

## I quattro paper

Dopo le review, il vecchio `paper_df` è diviso in due: `paper_d` e `paper_f`.

| Cartella | Titolo breve | Zip per Overleaf | Prima di arXiv serve |
|---|---|---|---|
| `paper_f/` | The free choices of Causal Leverage Density | `paper_f/paper_f_overleaf.zip` | niente. Facoltativo: un parere di Bartlett e Sowinski (email 5) |
| `paper_d/` | How much viability needs no information? | `paper_d/paper_d_overleaf.zip` | la risposta di Sowinski, Frank e Ghoshal (email 3), oppure 3 settimane di attesa |
| `paper_j/` | Used information with a thermodynamic price | `paper_j/paper_j_overleaf.zip` | il controllo delle dimostrazioni (email 1) |
| `paper_e/` | Under causal interventions, every bit counts | `paper_e/paper_e_overleaf.zip` | il controllo dei due teoremi nuovi (email 1 o 2) |

Ordine consigliato: prima `paper_f` (non ha dimostrazioni e non aspetta nessuno), poi `paper_d`, poi `paper_j` e
`paper_e` dopo il controllo delle dimostrazioni.

## 0. I PDF sono già pronti

Dal 2026-12-09 questo PC ha Tectonic, un compilatore LaTeX senza interfaccia grafica
(`C:\Users\Pietro Colombo\tools\tectonic\tectonic.exe`, versione 0.17.0, checksum controllato). Ogni cartella ha il suo
`main.pdf`. Per compilare di nuovo un paper, dalla sua cartella:

```powershell
& "C:\Users\Pietro Colombo\tools\tectonic\tectonic.exe" main.tex
```

Overleaf serve solo se vuoi modificare il testo nel browser.

## 1. Compila su Overleaf

1. Vai su overleaf.com. Fai clic su "New Project", poi "Upload Project".
2. Carica lo zip del paper (per esempio `paper_e_overleaf.zip`).
3. Apri il menu, poi metti "Compiler" su "pdfLaTeX". Fai clic su "Recompile".
4. Controlla il PDF: le figure, la bibliografia, e che non ci siano "??" nel testo.
5. Se Overleaf mostra un errore, copiami il messaggio. Lo correggo io.
6. Conta le pagine. Il numero serve al punto 6 della sezione 2.

## 2. Carica su arXiv

1. Accedi ad arxiv.org. Fai clic su "Start New Submission".
2. Licenza: "CC BY 4.0" va bene (è la più usata).
3. Carica lo stesso zip che hai usato su Overleaf.
4. Titolo: copialo da `main.tex`. Autore: `Alexander Beiro`.
5. Abstract: copia il file `abstract_arxiv.txt` del paper. Non scrivere la parola "Abstract".
6. Commenti: il testo che trovi nel `README.md` del paper. Metti il numero di pagine al posto di N.
7. Categorie: quelle scritte nel `README.md` del paper.
8. Controlla l'anteprima del PDF di arXiv. Poi invia.

**Endorsement.** La prima volta che pubblichi in una categoria (per esempio `physics.bio-ph`), arXiv può chiedere un
"endorsement". È la conferma di un autore che ha già pubblicato in quella categoria. arXiv ti dà un codice. Mandalo
a un ricercatore che conosci, oppure a uno degli esperti delle email qui sotto.

## 3. I numeri arXiv dei paper vecchi

I paper citano i due paper vecchi (`paper/` e `paper_bc/`) come `Beiro26a` e `Beiro26b`. I paper nuovi si
citano tra loro come `Beiro26c` (J), `Beiro26d` (D) e `Beiro26f` (F). Ora le citazioni hanno solo il link a GitHub.

- Se `paper/` e `paper_bc/` sono già su arXiv, dammi i numeri (per esempio 2612.01234). Li metto nelle citazioni.
- Se non ci sono, va bene lo stesso. Il link a GitHub basta.

## 4. Il repository è pubblico

Tutti i paper danno il link al repository GitHub. Il repository è pubblico (controllato il 2026-12-09), quindi il
link funziona.

**Una richiesta delle review.** I revisori chiedono un nome serio per il repository e un DOI permanente. Il modo più
semplice è Zenodo:
1. Crea un repository nuovo su GitHub con un nome semplice, per esempio `semantic-information-tests`.
2. Copia lì il codice, le regole e i risultati.
3. Collega GitHub a zenodo.org e crea una "release". Zenodo ti dà un DOI.
4. Dammi il DOI. Lo metto nei paper.

Questo serve prima di mandare i paper a una rivista. Per arXiv il link attuale basta.

## 5. Le email

Le bozze sono in `docs/EMAIL_BOZZE.md`. Le mandi tu, dal tuo indirizzo. Io non mando nulla.
