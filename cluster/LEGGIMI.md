# Calcoli della nicchia K (K1 e K5): cosa fare

Lo zip contiene tutto il codice. I dati di K1 non sono nello zip: il passo 3 li scarica e controlla il loro SHA-256.
Ogni compito finito viene salvato subito. Se il calcolo si ferma, fai ripartire lo stesso comando: il programma salta
i compiti già fatti.

(Le guide dei calcoli delle nicchie D, F, G e J sono nella storia di GitHub. Quei calcoli sono finiti.)

## I dati di K1 (da controllare)
- Link: https://ftp.ebi.ac.uk/pub/databases/biomodels/releases/2017-06-26/BioModels_Database-r31_pub-sbml_files.tar.bz2
- Dimensione: 192 581 610 byte (circa 184 MB)
- SHA-256: `b6fba03e9441157196cf566b493b64f3e2d08a07294786c672c9518a4c110532`

Il programma `cluster/fetch_biomodels.py` scarica il file, controlla la dimensione e lo SHA-256, e si ferma con un
errore se non sono uguali. Per un controllo a mano su Linux:
```
sha256sum BioModels_Database-r31_pub-sbml_files.tar.bz2
```
Su Windows (PowerShell):
```
Get-FileHash BioModels_Database-r31_pub-sbml_files.tar.bz2 -Algorithm SHA256
```

## Cosa serve
- Python 3.11 o più recente. Se il cluster dà Python come modulo (`module load python`), carica il modulo prima del
  passo 3. Poi togli il `#` davanti alla riga `module load python` nel file `cluster/pbs_job.sh`.
- La connessione a internet sul nodo di login, solo per il passo 3 (scarica numpy, scipy, numba, libroadrunner e i
  dati).
- Circa 2 GB di spazio libero su un disco che vedono tutti i nodi (di solito la cartella home).

## Cosa fare su un cluster PBS (1 lavoro da 72 core)

Tutti i comandi vanno scritti sul nodo di login, nella stessa cartella.

1. Copia lo zip sul cluster ed estrailo in una cartella nuova.
2. Entra nella cartella che contiene `cluster`, `experiments` e `semcontrols`.
3. Prepara Python, scarica e controlla i dati, e fai il test breve (pochi minuti, usa solo 2 core):
   `bash cluster/run_linux.sh --setup`
4. Manda il lavoro:
   `qsub -v PART=1/1 cluster/pbs_job.sh`
5. Quando il lavoro è finito (il comando `qstat -u $USER` non lo mostra più), crea lo zip dei risultati:
   `.venv/bin/python cluster/run_cluster.py --pack`
6. Manda indietro il file `results_cluster_out_k_<nome della macchina>.zip`.

Per vedere a che punto è, scrivi: `tail cluster_out_k/progress.log`

## Cosa fare su un solo PC Linux
```
nohup bash cluster/run_linux.sh > run.log 2>&1 &
```
Il comando prepara Python, scarica e controlla i dati, fa il test breve, fa tutti i calcoli e crea lo zip dei
risultati.

## Il file `cluster/pbs_job.sh`
Il lavoro chiede 1 nodo intero, 72 core e al massimo 4 ore:
```
#PBS -N niche_k
#PBS -l select=1:ncpus=72
#PBS -l walltime=04:00:00
#PBS -j oe
```
- Se il cluster usa Torque e non PBS Pro, la riga `select` diventa `#PBS -l nodes=1:ppn=72`.
- Se il cluster vuole il nome di una coda, aggiungi la riga `#PBS -q NOMECODA`.
- Se un lavoro finisce il tempo, manda di nuovo la stessa riga `qsub`. Il lavoro riparte da dove era.

## Quanto dura
Il lavoro totale è circa 16 ore di un core del PC di casa:

| Lavoro | Compiti | Ore di un core |
|---|---|---|
| k1: 640 modelli di BioModels | 641 | circa 2 |
| k5j1: 2400 sistemi lineari di J1 | 48 | meno di 1 |
| k5j3: 1 000 000 reti chimiche di J3 | 2000 | circa 14 |

Con 72 core: meno di 1 ora. La stima vale per un core veloce come quello del PC di casa.

## Se qualcosa va storto
- "the file ... is not the expected file": il download è rotto. Cancella il file in `cluster/data/biomodels_r31/` e
  rifai il passo 3.
- "no models in ...": il passo 3 non è finito. Rifallo.
- Un errore di `pip install libroadrunner`: scrivi la versione di Python (`python3 --version`) e manda il messaggio.
