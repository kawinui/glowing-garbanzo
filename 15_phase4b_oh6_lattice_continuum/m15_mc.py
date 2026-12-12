"""m15_mc.py -- resumable Monte Carlo job runner for M15 (Part 3).

A job is one (beta_G, L, x, y, z, u1, start, seed) Markov chain: n_therm compound updates are
discarded, then n_meas compound updates (1 heatbath + n_or overrelaxation sweeps each) are
measured after every update. A scan is a sequential list of y values on one lattice (each y starts
from the previous final configuration) used for pilots.

Outputs (results/raw/, not committed; sha256 of every file is recorded in the job json):
  <id>.npz   series (n_meas, 6) of lattice sums, therm series, final state
  <id>.json  spec, kernel parameters, timing, acceptance statistics
Usage:  python3 m15_mc.py PLAN.json [--workers 4]
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

import m15_kernel as K
import m15_lattice_map as LM

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "results", "raw")


def job_id(s):
    tag = "u1" if s["u1"] else "su2"
    return "%s_b%g_L%d_x%.5f_z%.5f_y%+.6f_%s_s%d_m%d" % (
        tag, s["bG"], s["L"], s["x"], s["z"] if s["u1"] else 0.0, s["y"], s["start"], s["seed"],
        s["n_meas"])


def scan_id(s):
    tag = "u1" if s["u1"] else "su2"
    return "scan_%s_b%g_L%d_x%.5f_z%.5f_%s_n%d_%s" % (
        tag, s["bG"], s["L"], s["x"], s["z"] if s["u1"] else 0.0, s["start"], len(s["ys"]),
        hashlib.sha256(json.dumps(s["ys"]).encode()).hexdigest()[:8])


def seed_of(ident):
    return int(hashlib.sha256(ident.encode()).hexdigest()[:12], 16)


def _start(lat, s, seed):
    if s["start"] == "cold":
        lat.cold(s.get("phi0", 1.5))
    else:
        lat.hot(seed ^ 0x5DEECE66D, phi_sd=s.get("phi_sd", 0.3), alpha_sd=0.5 if s["u1"] else 0.0)


def run_job(s):
    ident = job_id(s)
    npz = os.path.join(RAW, ident + ".npz")
    js = os.path.join(RAW, ident + ".json")
    if os.path.exists(js) and os.path.exists(npz):
        return ident, "cached"
    t0 = time.time()
    lat = K.Lattice(s["L"], s["seed"], u1=s["u1"])
    _start(lat, s, s["seed"])
    pars = LM.lattice_pars(s["bG"], s["x"], s["y"], s["z"], s["u1"])
    th = lat.run(pars, s["n_therm"], s["n_or"], nthreads=1)
    t1 = time.time()
    ser = lat.run(pars, s["n_meas"], s["n_or"], nthreads=1)
    t2 = time.time()
    st = lat.state()
    np.savez_compressed(npz + ".tmp.npz", series=ser, therm=th, **{"st_" + k: v for k, v in st.items()})
    os.replace(npz + ".tmp.npz", npz)
    meta = dict(spec=s, id=ident, pars=pars, V=lat.V, t_therm=t1 - t0, t_meas=t2 - t1,
                us_per_site_update=(t2 - t1) / (s["n_meas"] * lat.V) * 1e6,
                stats=[int(v) for v in lat.stats], kernel_src_sha256=K.sha256_file(K.SRC),
                npz_sha256=K.sha256_file(npz), obs_names=K.OBS_NAMES)
    with open(js + ".tmp", "w") as f:
        json.dump(meta, f, indent=1)
    os.replace(js + ".tmp", js)
    return ident, "done %.0fs" % (t2 - t0)


def run_scan(s):
    ident = scan_id(s)
    npz = os.path.join(RAW, ident + ".npz")
    js = os.path.join(RAW, ident + ".json")
    if os.path.exists(js) and os.path.exists(npz):
        return ident, "cached"
    t0 = time.time()
    seed = seed_of(ident)
    lat = K.Lattice(s["L"], seed, u1=s["u1"])
    _start(lat, s, seed)
    out = {}
    pars_list = []
    for k, y in enumerate(s["ys"]):
        pars = LM.lattice_pars(s["bG"], s["x"], y, s["z"], s["u1"])
        pars_list.append(pars)
        lat.run(pars, s["n_therm0"] if k == 0 else s["n_therm"], s["n_or"], nthreads=1)
        out["y%d" % k] = lat.run(pars, s["n_meas"], s["n_or"], nthreads=1)
    np.savez_compressed(npz + ".tmp.npz", ys=np.array(s["ys"]), **out)
    os.replace(npz + ".tmp.npz", npz)
    meta = dict(spec=s, id=ident, seed=seed, pars=pars_list, V=lat.V, t=time.time() - t0,
                stats=[int(v) for v in lat.stats], npz_sha256=K.sha256_file(npz),
                kernel_src_sha256=K.sha256_file(K.SRC))
    with open(js + ".tmp", "w") as f:
        json.dump(meta, f, indent=1)
    os.replace(js + ".tmp", js)
    return ident, "done %.0fs" % (time.time() - t0)


def _work(item):
    kind, s = item
    try:
        return (run_scan if kind == "scan" else run_job)(s)
    except Exception as e:  # report, never hide
        return repr(s), "ERROR %r" % (e,)


def cost(item):
    kind, s = item
    n = (len(s["ys"]) * (s["n_meas"] + s["n_therm"]) + s["n_therm0"]) if kind == "scan" else s["n_meas"] + s["n_therm"]
    return n * s["L"] ** 3 * (1.8 if s["u1"] else 1.0)


def run_plan(items, workers=4, log=None):
    import multiprocessing as mp
    os.makedirs(RAW, exist_ok=True)
    K.build_lib()                       # never rebuilt while workers run
    items = sorted(items, key=cost, reverse=True)
    with mp.get_context("fork").Pool(workers) as pool:
        for ident, status in pool.imap_unordered(_work, items):
            line = "%s %s %s" % (time.strftime("%H:%M:%S"), status, ident)
            print(line, flush=True)
            if log:
                with open(log, "a") as f:
                    f.write(line + "\n")


if __name__ == "__main__":
    plan = json.load(open(sys.argv[1]))
    w = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4
    run_plan([tuple(i) for i in plan["items"]], workers=w, log=plan.get("log"))
