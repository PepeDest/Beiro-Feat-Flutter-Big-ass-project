# Calcolo SG, fase 2: cosa fare

Lo zip contiene il codice e i dati (le matrici di 21 modelli e la lista dei compiti, con il loro SHA-256). Non serve
scaricare dati. Serve solo numpy e networkx. Ogni compito finito viene salvato subito. Se il calcolo si ferma, fai
ripartire lo stesso comando: il programma salta i compiti già fatti.

Le regole sono in `docs/SG.md` (le sezioni "Change of the run plan" e "Error in the time limit").

## Cosa serve
- Python 3.11 o più recente. Se il cluster dà Python come modulo (`module load python`), carica il modulo prima del
  passo 3. Poi togli il `#` davanti alla riga `module load python` nel file `cluster/pbs_job_sg.sh`.
- La connessione a internet sul nodo di login, solo per il passo 3 (scarica numpy e networkx).
- Circa 200 MB di spazio libero su un disco che vedono tutti i nodi.

## Cosa fare su un cluster PBS (1 lavoro da 72 core)

Tutti i comandi vanno scritti sul nodo di login, nella stessa cartella.

1. Copia lo zip sul cluster ed estrailo in una cartella nuova.
2. Entra nella cartella che contiene `cluster`, `experiments` e `docs`.
3. Prepara Python, controlla i dati e fai il test breve (pochi secondi):
   `bash cluster/run_linux_sg.sh --setup`
4. Manda il lavoro:
   `qsub -v PART=1/1 cluster/pbs_job_sg.sh`
5. Quando il lavoro è finito (il comando `qstat -u $USER` non lo mostra più), crea lo zip dei risultati:
   `.venv/bin/python cluster/run_cluster.py --out cluster_out_k/sg2 --pack`
6. Manda indietro il file `results_sg2_<nome della macchina>.zip`.

Per vedere a che punto è, scrivi: `tail cluster_out_k/sg2/progress.log`

## Cosa fare su un solo PC Linux
```
nohup bash cluster/run_linux_sg.sh > run.log 2>&1 &
```
Il comando prepara Python, controlla i dati, fa tutti i calcoli e crea lo zip dei risultati.

## Il file `cluster/pbs_job_sg.sh`
Il lavoro chiede 1 nodo intero, 72 core e al massimo 2 ore:
```
#PBS -N sg_stage2
#PBS -l select=1:ncpus=72
#PBS -l walltime=02:00:00
#PBS -j oe
```
- Se il cluster usa Torque e non PBS Pro, la riga `select` diventa `#PBS -l nodes=1:ppn=72`.
- Se il cluster vuole il nome di una coda, aggiungi la riga `#PBS -q NOMECODA`.
- Se il lavoro finisce il tempo, manda di nuovo la stessa riga `qsub`. Il lavoro riparte da dove era.

## Quanto dura
90 compiti, 744 vie. Ogni via usa al massimo 30 secondi, quindi ogni compito usa al massimo 5 minuti. In tutto al
massimo circa 6 ore di un core. Con 72 core: circa 10 minuti.
