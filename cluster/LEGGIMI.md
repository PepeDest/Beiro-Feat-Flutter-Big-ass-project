# Calcoli della nicchia K (K1, K1n e K5): cosa fare

Lo zip contiene tutto il codice. I dati di K1 non sono nello zip: il passo 3 li scarica e controlla lo SHA-256 di
ogni file. Ogni compito finito viene salvato subito. Se il calcolo si ferma, fai ripartire lo stesso comando: il
programma salta i compiti già fatti.

(Le guide dei calcoli delle nicchie D, F, G e J sono nella storia di GitHub. Quei calcoli sono finiti.)

## I dati di K1 (da controllare)
- La fonte: i modelli curati di BioModels, https://biomodels.org. Per ogni modello si usa una versione fissa.
- La lista dei file è nello zip: `cluster/data/biomodels_curated_manifest.tsv` (1075 modelli). Per ogni modello ha
  il numero di versione, il nome del file, la dimensione e lo SHA-256 dato da BioModels.
- SHA-256 della lista: `46b52036c6b8765abfbca6c2fe1c0f68cc28c1fcc9c1dfbada6097959d102a22`

Il programma `cluster/fetch_biomodels.py` fa tre controlli:
1. Controlla lo SHA-256 della lista.
2. Scarica ogni modello da `https://biomodels.org/model/download/<id>.<versione>?filename=<file>`.
3. Controlla la dimensione e lo SHA-256 di ogni file. Se un file non passa il controllo, il programma non lo salva,
   passa al file dopo e alla fine si ferma con un errore.

Per controllare a mano lo SHA-256 della lista su Linux:
```
sha256sum cluster/data/biomodels_curated_manifest.tsv
```
Su Windows (PowerShell):
```
Get-FileHash cluster/data/biomodels_curated_manifest.tsv -Algorithm SHA256
```

## Cosa serve
- Python 3.11 o più recente. Se il cluster dà Python come modulo (`module load python`), carica il modulo prima del
  passo 3. Poi togli il `#` davanti alla riga `module load python` nel file `cluster/pbs_job.sh`.
- La connessione a internet sul nodo di login, solo per il passo 3 (scarica numpy, scipy, numba, libroadrunner e i
  dati, circa 190 MB in 1075 file).
  Alcuni modelli sono grandi (reti metaboliche di un intero genoma): K1 li esclude se hanno più di 300 specie.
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
Il lavoro totale è circa 10 ore di un core del PC di casa (misurate nel calcolo del 10 dicembre 2026):

| Lavoro | Compiti | Ore di un core |
|---|---|---|
| k1: 1075 modelli di BioModels | 1076 | circa 1,9 (il compito più lungo: 44 minuti) |
| k5j1: 2400 sistemi lineari di J1 | 48 | circa 0,1 |
| k5j3: 1 000 000 reti chimiche di J3 | 2000 | circa 7,4 |
| k1n: il test calmo di K1 con il limite di rumore | 1076 | circa 0,5 |

Con 72 core: meno di 1 ora (il compito più lungo dura circa 44 minuti). La stima vale per un core veloce come quello
del PC di casa.

## Se qualcosa va storto
- "models failed the check": alcuni download sono rotti. Rifai il passo 3: il programma scarica di nuovo solo i file
  che non passano il controllo.
- "the list ... has sha256 ...": la lista non è quella dello zip. Estrai di nuovo lo zip.
- "no models in ...": il passo 3 non è finito. Rifallo.
- Un errore di `pip install libroadrunner`: scrivi la versione di Python (`python3 --version`) e manda il messaggio.
