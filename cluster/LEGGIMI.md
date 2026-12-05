# Calcoli lunghi della nicchia J (J3, J4 e J4c): cosa fare sulle 2 macchine

Lo zip contiene tutto il codice. Il programma usa tutti i core della macchina. Ogni compito finito viene salvato
subito. Se la macchina si spegne, fai ripartire lo stesso comando: il programma salta i compiti già fatti.

(La guida dei calcoli delle nicchie D, F e G è nella storia di GitHub. Quei calcoli sono finiti.)

## Cosa serve
- Python 3.11 o più recente (su Linux di solito c'è già).
- La connessione a internet solo all'inizio, per scaricare numpy, scipy e numba.
- Circa 5 GB di spazio libero.

## Cosa fare (2 macchine Linux)

Su tutte e 2 le macchine:
1. Copia lo zip sulla macchina ed estrailo in una cartella nuova.
2. Apri un terminale in quella cartella (la cartella che contiene `cluster`, `experiments` e `semcontrols`).

Poi scrivi un comando diverso su ogni macchina e premi Invio:
- Macchina 1: `nohup bash cluster/run_linux.sh --part 1/2 > run.log 2>&1 &`
- Macchina 2: `nohup bash cluster/run_linux.sh --part 2/2 > run.log 2>&1 &`

Puoi chiudere il terminale. Il calcolo continua da solo. Le macchine si dividono i compiti senza parlarsi.

Per vedere a che punto è, scrivi: `tail cluster_out_j/progress.log`

## Cosa succede, in ordine
1. Installa le librerie (pochi minuti).
2. Fa un test breve (circa 1 minuto). Se il test dà un errore, si ferma.
3. Fa il calcolo vero. All'inizio scrive una stima delle ore. La stima è fatta sul PC di casa.
4. Alla fine crea il file `results_cluster_out_j_NOMEMACCHINA.zip` nella cartella principale.

## Quanto dura
Il lavoro totale è circa 1800 ore di un core del PC di casa:

| Lavoro | Compiti | Ore di un core |
|---|---|---|
| j3n: 1 000 000 reti chimiche | 2000 | circa 290 |
| j3s: la sopravvivenza di 500 000 reti | 25 000 | circa 830 |
| j4: 20 000 linee evolutive (agenti lineari) | 2000 | circa 150 |
| j4c: 10 000 linee evolutive (reti chimiche) | 2000 | circa 550 |

Con 2 macchine da 8 core sono circa 5-6 giorni, se un core della macchina è veloce come un core del PC di casa. Se i
core sono più lenti, può servire fino a circa 9 giorni. Le 2 settimane bastano. La stima nel file `progress.log` si
aggiorna durante il calcolo.

## Cosa mi devi rimandare
Solo il file `results_cluster_out_j_NOMEMACCHINA.zip` di ogni macchina. Lo metti nella cartella
`Desktop\frazbaro\variational_life` del PC di casa e mi dici "fatto".

Come deve essere il risultato:
- Dentro lo zip c'è la cartella `cluster_out_j` con le sottocartelle `j3n`, `j3s`, `j4` e `j4c`.
- Con le 2 macchine insieme: 2000 file in `j3n`, 25 000 in `j3s`, 2000 in `j4` e 2000 in `j4c`.
- Nel file `progress.log` l'ultima riga dice `finished: ... tasks done, 0 errors`.

## Se qualcosa va storto
- **La macchina si spegne o il calcolo si ferma:** fai ripartire lo stesso comando. Riparte da dove era.
- **L'ultima riga di `progress.log` dice "errors" con un numero più grande di 0:** mandami il file
  `cluster_out_j/progress.log`.
- **Il comando non parte:** mandami una foto della finestra o il file `run.log`.
