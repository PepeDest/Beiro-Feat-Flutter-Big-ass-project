"""D8, part 1 (docs/D8.md): a rebuild of the lattice chemotaxis agent of Brand et al. 2024 (arXiv:2402.18465) and
the zero-information controls of niche D.

    python experiments/e66_d8_brand.py --smoke    # a short run, for the code only
    python experiments/e66_d8_brand.py            # the run, then the verdicts
"""
import argparse
import json
import pathlib
import sys
import time
from multiprocessing import Pool

import numpy as np
from numba import njit

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
N_LAT, K_DEG, P_VANISH = 10, 10, 0.1
W0, W_COST, W_FOOD = 20, 1, 4               # the weight in units of 0.05: 1.0, 0.05 and 0.2
K_START, K_END = 25, 200
REGIMES = {"gradual": (3, 5), "jumping": (8, 25)}
INTERV = list(range(10)) + ["f", "replay"]   # CB_n (cap n), fixed, and the replayed switching of an independent CB_9
E_RUNS = 20000
WORKERS = 2
SEED = 20261214


@njit(cache=True)
def clamp(a):
    return min(max(a, 0), N_LAT - 1)


@njit(cache=True)
def run_one(seed, k_ns, d_max, m_src, mode, cap, replay):
    """One life. mode 0: CB_cap from k = 25. mode 1: fixed from k = 25. mode 2: from k = 25 the run/tumble decisions
    come from the array replay (0 run, 1 tumble, -1 no data: tumble). Returns (alive at each k = 0..K_END,
    decisions of this life as 0/1)."""
    np.random.seed(seed)
    alive = np.zeros(K_END + 1, np.bool_)
    dec = np.full(K_END + 1, -1, np.int64)
    # nutrients: age, x, y
    cap_n = 4096
    nx = np.empty(cap_n, np.int64); ny = np.empty(cap_n, np.int64); na = np.empty(cap_n, np.int64)
    nn = 0
    x = np.random.randint(N_LAT); y = np.random.randint(N_LAT)
    sx = np.random.randint(N_LAT); sy = np.random.randint(N_LAT)
    px, py = x, y                                     # previous position (the first move is a tumble)
    w = W0
    n_prev = 0
    for k in range(K_END + 1):
        alive[k] = w > 0
        if w <= 0:
            break
        if k == K_END:
            break
        # sensing: the number of occupied cells in the 3 x 3 neighbourhood
        occ = 0
        for dx in range(-1, 2):
            for dy in range(-1, 2):
                cx, cy = x + dx, y + dy
                if 0 <= cx < N_LAT and 0 <= cy < N_LAT:
                    for j in range(nn):
                        if nx[j] == cx and ny[j] == cy:
                            occ += 1
                            break
        c = occ if (mode != 0 or k < K_START) else min(occ, cap)
        if mode == 0 or k < K_START:
            tumble = (c < n_prev) or (c == 0) or k == 0
        elif mode == 2:
            r = replay[k]
            tumble = r != 0
        else:
            tumble = False
        dec[k] = 1 if tumble else 0
        n_prev = c
        # move
        if k >= K_START and mode == 1:
            qx, qy = x, y
        elif tumble:
            while True:
                dx = np.random.randint(-1, 2); dy = np.random.randint(-1, 2)
                if (dx != 0 or dy != 0) and 0 <= x + dx < N_LAT and 0 <= y + dy < N_LAT:
                    break
            qx, qy = x + dx, y + dy
        else:
            qx, qy = clamp(x + (x - px)), clamp(y + (y - py))
            if qx == x and qy == y:
                while True:
                    dx = np.random.randint(-1, 2); dy = np.random.randint(-1, 2)
                    if 0 <= x + dx < N_LAT and 0 <= y + dy < N_LAT:
                        break
                qx, qy = x + dx, y + dy
        px, py = x, y
        x, y = qx, qy
        # weight: the cost, then one nutrient on the cell is eaten
        w -= W_COST
        for j in range(nn):
            if nx[j] == x and ny[j] == y:
                w = min(w + W_FOOD, W0)
                nn -= 1
                nx[j] = nx[nn]; ny[j] = ny[nn]; na[j] = na[nn]
                break
        # environment: ageing and vanishing, new nutrients, the source move
        j = 0
        while j < nn:
            na[j] += 1
            if na[j] > K_DEG and np.random.random() < P_VANISH:
                nn -= 1
                nx[j] = nx[nn]; ny[j] = ny[nn]; na[j] = na[nn]
            else:
                j += 1
        for _ in range(k_ns):
            while True:
                dx = np.random.randint(-1, 2); dy = np.random.randint(-1, 2)
                if (dx != 0 or dy != 0) and 0 <= sx + dx < N_LAT and 0 <= sy + dy < N_LAT:
                    break
            if nn < cap_n:
                nx[nn] = sx + dx; ny[nn] = sy + dy; na[nn] = 0; nn += 1
        if (k + 1) % m_src == 0:
            # the distance d_max, or the largest distance inside the lattice if d_max cannot be reached (our choice)
            reach = max(sx, N_LAT - 1 - sx, sy, N_LAT - 1 - sy)
            dd = min(d_max, reach)
            while True:
                tx = np.random.randint(N_LAT); ty = np.random.randint(N_LAT)
                if max(abs(tx - sx), abs(ty - sy)) == dd:
                    break
            sx, sy = tx, ty
    return alive, dec


@njit(cache=True)
def batch(seeds, k_ns, d_max, m_src, mode, cap, replay_seeds):
    n = seeds.size
    A = np.zeros((n, K_END + 1), np.bool_)
    empty = np.full(K_END + 1, -1, np.int64)
    for i in range(n):
        rep = empty
        if mode == 2:
            _, rep = run_one(replay_seeds[i], k_ns, d_max, m_src, 0, 9, empty)
        A[i], _ = run_one(seeds[i], k_ns, d_max, m_src, mode, cap, rep)
    return A


def task(job):
    regime, k_ns, iv, E = job
    d_max, m_src = REGIMES[regime]
    ss = np.random.SeedSequence([SEED, k_ns, list(REGIMES).index(regime)])
    seeds = ss.generate_state(E).astype(np.int64)              # the same seeds for each intervention
    rep = np.random.SeedSequence([SEED, k_ns, list(REGIMES).index(regime), 7]).generate_state(E).astype(np.int64)
    if iv == "f":
        A = batch(seeds, k_ns, d_max, m_src, 1, 9, rep)
    elif iv == "replay":
        A = batch(seeds, k_ns, d_max, m_src, 2, 9, rep)
    else:
        A = batch(seeds, k_ns, d_max, m_src, 0, int(iv), rep)
    return job[:3], A.mean(axis=0), A[:, [100, 200]]


def analyze(res, E):
    rng = np.random.default_rng(SEED)
    out, checks = {}, {}
    for regime in REGIMES:
        for k_ns in (1, 2, 3):
            key = f"{regime}_k{k_ns}"
            d = {str(iv): res[(regime, k_ns, iv)] for iv in INTERV}
            row = {}
            for j, kk in enumerate((100, 200)):
                V = {iv: float(d[str(iv)][1][:, j].mean()) for iv in INTERV}
                # the smallest n with V_n >= 0.9 V_9 (the "receptors" of the paper)
                n_min = min(n for n in range(10) if V[n] >= 0.9 * V[9])   # n = 9 always qualifies
                boot = []
                for _ in range(2000):
                    idx = rng.integers(0, E, E)
                    v9, vf, v0, vr = (d[str(iv)][1][idx, j].mean() for iv in (9, "f", 0, "replay"))
                    boot.append(((v0 - vf) / (v9 - vf) if v9 > vf else np.nan, (vr - vf) / (v9 - vf) if v9 > vf else np.nan))
                boot = np.array(boot)
                gain = V[9] - V["f"]
                ff = lambda v: (v - V["f"]) / gain if gain > 0 else float("nan")   # no gain: F_free is not defined
                pct = lambda col: (np.nanpercentile(boot[:, col], [2.5, 97.5]).tolist() if np.isfinite(boot[:, col]).any()
                                   else [float("nan")] * 2)
                row[f"k{kk}"] = dict(V={str(a): b for a, b in V.items()}, n_min=n_min, gain=gain,
                                     F_free_rw=[ff(V[0])] + pct(0),
                                     F_free_replay=[ff(V["replay"])] + pct(1),
                                     V9_largest=bool(all(V[9] + 2 * np.sqrt(V[9] * (1 - V[9]) / E) >= V[n] for n in range(9))),
                                     Vf_smallest=bool(all(V["f"] <= V[n] for n in range(10))))
            out[key] = row
    paper = {1: 3, 2: 4, 3: 4}
    agree = all(out[f"gradual_k{k}"]["k200"]["n_min"] == paper[k] for k in (1, 2, 3))
    checks["D8_s"] = dict(n_min_gradual_k200={k: out[f"gradual_k{k}"]["k200"]["n_min"] for k in (1, 2, 3)}, paper=paper,
                          V9_largest=all(out[f"gradual_k{k}"][kk]["V9_largest"] for k in (1, 2, 3) for kk in ("k100", "k200")),
                          Vf_smallest=all(out[f"gradual_k{k}"][kk]["Vf_smallest"] for k in (1, 2, 3) for kk in ("k100", "k200")),
                          verdict="agrees" if agree else "disagrees")
    return dict(checks=checks, sets=out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    E = 200 if a.smoke else E_RUNS
    jobs = [(r, k, iv, E) for r in REGIMES for k in (1, 2, 3) for iv in INTERV]
    t0 = time.time()
    res = {}
    with Pool(WORKERS) as p:
        for job, curve, A in p.imap_unordered(task, jobs):
            res[job] = (curve, A)
            print(job, f"V100 {curve[100]:.3f} V200 {curve[200]:.3f}" if not a.smoke else "", f"{time.time() - t0:.0f}s",
                  flush=True)
    if not a.smoke:                                                  # the raw curves first, then the analysis
        (OUT / "e66_d8_brand_curves.json").write_text(json.dumps(
            {f"{r}_k{k}_{iv}": res[(r, k, iv)][0].tolist() for r, k, iv, _ in jobs}))
    out = analyze(res, E)
    out["curves"] = {f"{r}_k{k}_{iv}": res[(r, k, iv)][0].tolist() for r, k, iv, _ in jobs}
    out["seconds"] = time.time() - t0
    if not a.smoke:
        (OUT / "e66_d8_brand.json").write_text(json.dumps(out, indent=1))
        print(json.dumps(dict(checks=out["checks"], sets=out["sets"]), indent=1))
    else:
        print("smoke ok", out["seconds"])


if __name__ == "__main__":
    main()
