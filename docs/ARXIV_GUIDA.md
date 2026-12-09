# Guida: i tre paper su arXiv

Scritta il 2026-12-09. I paper sono bozze. Su questo PC non c'è TeX, quindi nessun paper è stato compilato. Compila
ognuno su Overleaf prima di caricarlo.

## I tre paper

| Cartella | Titolo breve | Zip per Overleaf | Prima di arXiv serve |
|---|---|---|---|
| `paper_j/` | Used information with a thermodynamic price | `paper_j/paper_j_overleaf.zip` | il controllo delle dimostrazioni (email 1) |
| `paper_df/` | How much viability needs no information? | `paper_df/paper_df_overleaf.zip` | la risposta di Sowinski, Frank e Ghoshal (email 2), oppure 3 settimane di attesa |
| `paper_e/` | E. coli chemotaxis needs 44 % of its bits | `paper_e/paper_e_overleaf.zip` | facoltativo: un parere del gruppo di Emonet (email 4) |

Ordine consigliato: prima `paper_e` (corto, non ha dimostrazioni), poi `paper_j`, poi `paper_df`.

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

I tre paper citano i due paper vecchi (`paper/` e `paper_bc/`) come `Beiro26a` e `Beiro26b`. I paper nuovi si
citano tra loro come `Beiro26c`. Ora le citazioni hanno solo il link a GitHub.

- Se `paper/` e `paper_bc/` sono già su arXiv, dammi i numeri (per esempio 2612.01234). Li metto nelle citazioni.
- Se non ci sono, va bene lo stesso. Il link a GitHub basta.

## 4. Il repository è pubblico

Tutti i paper danno il link al repository GitHub. Il repository è pubblico (controllato il 2026-12-09), quindi il
link funziona.

## 5. Le email

Le bozze sono in `docs/EMAIL_BOZZE.md`. Le mandi tu, dal tuo indirizzo. Io non mando nulla.
