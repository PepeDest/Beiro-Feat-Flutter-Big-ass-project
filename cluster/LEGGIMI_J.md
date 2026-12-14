# Calcoli J8 e J13: cosa fare

Lo zip contiene tutto il codice e i dati (il file `cluster/data/j4c_genomes.json`, 11 MB, con il suo SHA-256).
Non serve scaricare dati. Ogni compito finito viene salvato subito. Se il calcolo si ferma, fai ripartire lo stesso
comando: il programma salta i compiti già fatti.

## Cosa serve
- Python 3.11 o più recente. Se il cluster dà Python come modulo (`module load python`), carica il modulo prima del
  passo 3. Poi togli il `#` davanti alla riga `module load python` nel file `cluster/pbs_job_j.sh`.
- La connessione a internet sul nodo di login, solo per il passo 3 (scarica numpy, scipy e numba).
- Circa 3 GB di spazio libero su un disco che vedono tutti i nodi.

## Cosa fare su un cluster PBS (8 lavori da 72 core)

Tutti i comandi vanno scritti sul nodo di login, nella stessa cartella.

1. Copia lo zip sul cluster ed estrailo in una cartella nuova.
2. Entra nella cartella che contiene `cluster`, `experiments` e `semcontrols`.
3. Prepara Python, controlla i dati e fai il test breve (pochi minuti, usa solo 2 core):
   `bash cluster/run_linux_j.sh --setup`
4. Manda gli 8 lavori (uno per ogni fetta):
   `for k in 1 2 3 4 5 6 7 8; do qsub -v PART=$k/8 cluster/pbs_job_j.sh; done`
5. Quando i lavori sono finiti (il comando `qstat -u $USER` non li mostra più), crea lo zip dei risultati:
   `.venv/bin/python cluster/run_cluster.py --out cluster_out_j13 --pack`
6. Manda indietro il file `results_cluster_out_j13_<nome della macchina>.zip`.

Per vedere a che punto è, scrivi: `tail cluster_out_j13/progress.log`

## Quanto dura
Circa 470 ore di un core del PC di casa:

| Lavoro | Compiti | Ore di un core |
|---|---|---|
| j8: 1 000 000 reti chimiche di J3 | 2000 | circa 7 |
| j13a: 10 000 reti evolute, simulate di nuovo | 2000 | circa 420 (un compito: circa 15 minuti) |
| j13b: 2000 evoluzioni con un limite di velocità più alto | 400 | circa 42 |

Con 8 lavori da 72 core: circa 1 ora. Se un lavoro finisce il tempo (4 ore), rimandalo con la stessa riga `qsub`.

## Su un solo PC Linux
```
nohup bash cluster/run_linux_j.sh > run.log 2>&1 &
```

## Se qualcosa va storto
- "FAILED" dopo `sha256sum`: il file dei genomi è rotto. Estrai di nuovo lo zip.
- Un errore in `progress.log`: manda il file `cluster_out_j13/progress.log`.
