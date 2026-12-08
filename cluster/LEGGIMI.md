# Calcoli lunghi della nicchia J (J3, J4 e J4c): cosa fare sul cluster PBS

Lo zip contiene tutto il codice. Il calcolo usa 8 lavori PBS. Ogni lavoro usa 1 nodo intero da 72 core. Ogni compito
finito viene salvato subito. Se un lavoro si ferma, fai ripartire lo stesso comando: il programma salta i compiti già
fatti.

(La guida dei calcoli delle nicchie D, F e G è nella storia di GitHub. Quei calcoli sono finiti.)

## Cosa serve
- Python 3.11 o più recente sul nodo di login. Se il cluster dà Python come modulo (`module load python`), carica il
  modulo prima del passo 3. Poi togli il `#` davanti alla riga `module load python` nel file `cluster/pbs_job.sh`.
- La connessione a internet sul nodo di login, solo per il passo 3 (scarica numpy, scipy e numba).
- Circa 5 GB di spazio libero su un disco che vedono tutti i nodi (di solito la cartella home).

## Cosa fare (cluster PBS, 8 lavori da 72 core)

Tutti i comandi vanno scritti sul nodo di login, nella stessa cartella.

1. Copia lo zip sul cluster ed estrailo in una cartella nuova.
2. Entra nella cartella che contiene `cluster`, `experiments` e `semcontrols`.
3. Prepara Python e fai il test breve (pochi minuti, usa solo 2 core):
   `bash cluster/run_linux.sh --setup`
4. Manda gli 8 lavori:
   ```
   qsub -v PART=1/8 cluster/pbs_job.sh
   qsub -v PART=2/8 cluster/pbs_job.sh
   qsub -v PART=3/8 cluster/pbs_job.sh
   qsub -v PART=4/8 cluster/pbs_job.sh
   qsub -v PART=5/8 cluster/pbs_job.sh
   qsub -v PART=6/8 cluster/pbs_job.sh
   qsub -v PART=7/8 cluster/pbs_job.sh
   qsub -v PART=8/8 cluster/pbs_job.sh
   ```
   Se ci sono meno di 8 nodi liberi, PBS fa partire gli altri lavori quando un nodo si libera.
5. Quando gli 8 lavori sono finiti (il comando `qstat -u $USER` non li mostra più), crea lo zip dei risultati:
   `.venv/bin/python cluster/run_cluster.py --pack`

Per vedere a che punto è, scrivi: `tail cluster_out_j/progress.log`

## Il file `cluster/pbs_job.sh`
È il modello PBS più semplice. Ogni lavoro chiede 1 nodo intero, 72 core e al massimo 24 ore:
```
#PBS -N niche_j
#PBS -l select=1:ncpus=72
#PBS -l walltime=24:00:00
#PBS -j oe
```
- Se il cluster usa Torque e non PBS Pro, la riga `select` diventa `#PBS -l nodes=1:ppn=72`.
- Se il cluster vuole il nome di una coda, aggiungi la riga `#PBS -q NOMECODA`.
- Se la coda permette meno di 24 ore, metti il massimo della coda. Se un lavoro finisce il tempo, manda di nuovo la
  stessa riga `qsub`. Il lavoro riparte da dove era.

## Quanto dura
Il lavoro totale è circa 1800 ore di un core del PC di casa (circa 2100 con il margine):

| Lavoro | Compiti | Ore di un core |
|---|---|---|
| j3n: 1 000 000 reti chimiche | 2000 | circa 290 |
| j3s: la sopravvivenza di 500 000 reti | 25 000 | circa 830 |
| j4: 20 000 linee evolutive (agenti lineari) | 2000 | circa 150 |
| j4c: 10 000 linee evolutive (reti chimiche) | 2000 | circa 550 |

Ogni lavoro fa un ottavo dei compiti, circa 265 ore di un core. Con 72 core sono circa 4 ore, se un core del nodo è
veloce come un core del PC di casa. Se i core sono più lenti, può servire fino a circa 6 ore. Con 8 nodi liberi
insieme, tutto il calcolo dura circa 4 ore. Con 4 nodi liberi, circa 8 ore.

## Cosa mi devi rimandare
Solo il file `results_cluster_out_j_NOMEMACCHINA.zip` del passo 5. Lo metti nella cartella
`Desktop\frazbaro\variational_life` del PC di casa e mi dici "fatto".

Come deve essere il risultato:
- Dentro lo zip c'è la cartella `cluster_out_j` con le sottocartelle `j3n`, `j3s`, `j4` e `j4c`.
- In tutto: 2000 file in `j3n`, 25 000 in `j3s`, 2000 in `j4` e 2000 in `j4c`.
- Nel file `progress.log` ci sono 8 righe `finished: ... tasks done, 0 errors`, una per ogni lavoro.

## Se qualcosa va storto
- **Un lavoro si ferma:** manda di nuovo la sua riga `qsub`. Riparte da dove era.
- **Una riga di `progress.log` dice "errors" con un numero più grande di 0:** mandami il file
  `cluster_out_j/progress.log`.
- **Il passo 3 o un lavoro non parte:** mandami il messaggio di errore. Il messaggio di un lavoro è nel file
  `niche_j.o` seguito da un numero, nella stessa cartella.

## Senza PBS (2 macchine Linux normali)
Se il cluster non si può usare, il calcolo va anche su 2 macchine da 8 core, in circa 5-6 giorni. Su ogni macchina:
estrai lo zip, entra nella cartella e scrivi un comando diverso.
- Macchina 1: `nohup bash cluster/run_linux.sh --part 1/2 > run.log 2>&1 &`
- Macchina 2: `nohup bash cluster/run_linux.sh --part 2/2 > run.log 2>&1 &`

Alla fine ogni macchina crea il suo file `results_cluster_out_j_NOMEMACCHINA.zip`. Rimandami tutti e 2 i file.
