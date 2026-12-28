#!/usr/bin/env python3
"""Run independent chains of bpmr_gen and average them.

usage: run_chains.py SPEC BETA [--chains 8] [--jobs 4] [--seed 1] -- [bpmr_gen options]
Prints the energy, the diagonal observables and the average sign with standard errors over the chains.
"""
import argparse, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

EXE = Path(__file__).resolve().parent.parent / "src" / "bpmr_gen"


def chain(spec, beta, seed, options):
    r = subprocess.run([str(EXE), "--spec", str(spec), "--beta", str(beta), "--seed", str(seed), *options],
                       text=True, capture_output=True)
    if r.returncode:
        raise RuntimeError(r.stdout[-500:] + r.stderr[-500:])
    lines = r.stdout.splitlines()
    w = next(l.split() for l in lines if l.startswith("RESULT "))[1:]
    out = {w[i]: float(w[i + 1]) for i in range(0, len(w), 3)}
    out["sign"] = float(next(l.split() for l in lines if l.startswith("PHASE "))[2])
    return out, [l for l in lines if l.startswith("WARNING")]


def average(spec, beta, options, chains=8, jobs=4, seed=1):
    with ThreadPoolExecutor(jobs) as pool:
        res = list(pool.map(lambda s: chain(spec, beta, s, options), range(seed, seed + chains)))
    means = {}
    for k in res[0][0]:
        x = [r[0][k] for r in res]
        m = sum(x) / chains
        means[k] = (m, (sum((v - m) ** 2 for v in x) / (chains - 1) / chains) ** 0.5)
    return means, sorted({w for r in res for w in r[1]})


if __name__ == "__main__":
    argv = sys.argv[1:]
    options = argv[argv.index("--") + 1:] if "--" in argv else []
    argv = argv[:argv.index("--")] if "--" in argv else argv
    p = argparse.ArgumentParser(usage=__doc__)
    p.add_argument("spec"); p.add_argument("beta", type=float)
    p.add_argument("--chains", type=int, default=8); p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args(argv)
    means, warnings = average(a.spec, a.beta, options, a.chains, a.jobs, a.seed)
    for k, (m, e) in means.items():
        print(f"{k:8s} {m:14.6f} +- {e:.6f}")
    for w in warnings:
        print(w)
