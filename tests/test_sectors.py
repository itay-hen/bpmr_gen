"""Compare fixed-sector traces and off-diagonal observables on closed walks with exact diagonalization.

The first three Hamiltonians conserve quantities whose sectors contain states that the Hamiltonian does not
connect; they require exchanges or flips of single modes that are not transitions of the Hamiltonian.
"""
import itertools, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
base = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(base / "tools"))
import spec_ed


def hop(i, j, t=1.0, extra=""):
    k = 2 + len(extra.split()) // 2
    return f"term hop {-t} 0 {k} cd {i} c {j} {extra}\nterm hop {-t} 0 {k} cd {j} c {i} {extra}\n"


def head(n, canonical, root):
    return "comp F\n" * n + f"canonical {canonical}\nroot {root}\n"


isolated = head(3, 1, "1 0 0") + hop(0, 1) + "term n 0.7 0 1 n 2\nobs n 1 1 n 2\n"
# two spin species on three sites, the third site is decoupled; fixed particle number and spin projection
spins = head(6, 1, "1 1 0 0 0 0") + hop(0, 2) + hop(1, 3) + "term u 1.5 0 2 n 0 n 1\nterm e 0.4 0 1 n 4\nterm e -0.3 0 1 n 5\n" \
    + "".join(f"conserve sz {0.5 - i % 2} 1 n {i}\n" for i in range(6)) + "obs n 1 1 n 4\n"
# only the population of modes 0-2 is conserved; mode 3 is created and annihilated by nothing
partial = head(4, 0, "1 0 0 0") + hop(0, 1, 0.8) + "term e 0.5 0 1 n 2\nterm e -0.6 0 2 n 3 n 0\nterm e 0.2 0 1 n 3\n" \
    + "".join(f"conserve m 1 1 n {i}\n" for i in range(3)) + "obs n 1 1 n 3\n"
ring = head(4, 1, "1 1 0 0") + "".join(hop(i, (i + 1) % 4, 0.7 + 0.1 * i) for i in range(4)) + "term v 1.2 0 2 n 0 n 1\nobs n 1 1 n 0\n"
pairing = (base / "examples/pairing_3modes.spec").read_text()
nearest, diagonal = "0.5 0 2 cd 0 c 1\n0.5 0 2 cd 1 c 0\n", "0.5 0.25 2 cd 0 c 2\n0.5 -0.25 2 cd 2 c 0\n"
pair = "0.5 0 2 cd 0 cd 1\n0.5 0 2 c 1 c 0\n"
GENERAL = "--therm 10000 --sweeps 200000 --worm 1 --sub 1 --loop 0"
CLOSED = "--therm 10000 --sweeps 200000 --worm 0 --sub 1 --loop 0"
CASES = [("isolated mode", isolated, 1.0, GENERAL, []),
         ("spin species", spins, 1.0, GENERAL, []),
         ("partial constraint", partial, 1.0, GENERAL, []),
         ("ring", ring, 1.0, GENERAL, [nearest, diagonal]),
         ("ring, closed updates", ring, 1.0, CLOSED, [nearest, diagonal]),
         ("pairing", pairing, 1.0, GENERAL, [pair])]
CHAINS = 16


def exact(path, beta, observables):
    comps, root, canonical, terms, obs, cons = spec_ed.load(path)
    value = lambda s, z: spec_ed.diagval(comps, s, z)
    states = [z for z in itertools.product((0, 1), repeat=len(comps))
              if (not canonical or sum(z) == sum(root)) and all(abs(value(c, z) - value(c, tuple(root))) < 1e-9 for c in cons.values())]
    index = {z: i for i, z in enumerate(states)}

    def matrix(strings):
        a = np.zeros((len(states),) * 2, complex)
        for j, z in enumerate(states):
            for s in strings:
                y, x = spec_ed.act(comps, s, z)
                if y is not None:
                    a[index[y], j] += x
        return a
    w, u = np.linalg.eigh(matrix(terms))
    p = np.exp(-beta * (w - w[0])); rho = (u * (p / p.sum())) @ u.conj().T
    out = {"E": np.trace(rho @ matrix(terms)).real}
    out |= {k: np.trace(rho @ matrix(v)).real for k, v in obs.items()}
    for k, text in enumerate(observables):
        strings = []
        for line in text.splitlines():
            t = line.split()
            strings.append((complex(float(t[0]), float(t[1])), [(t[i], int(t[i + 1])) for i in range(3, len(t), 2)]))
        out[f"A{k}"] = np.trace(rho @ matrix(strings)).real
    return out


def chain(path, beta, seed, options):
    r = subprocess.run([str(base / "src/bpmr_gen"), "--spec", str(path), "--beta", str(beta), "--seed", str(seed), *options],
                       text=True, capture_output=True)
    if r.returncode:
        raise RuntimeError(r.stdout[-500:] + r.stderr[-500:])
    lines = [l.split() for l in r.stdout.splitlines()]
    w = next(l for l in lines if l and l[0] == "RESULT")[1:]
    out = {w[i]: float(w[i + 1]) for i in range(0, len(w), 3)}
    out |= {f"A{k}": float(l[3]) for k, l in enumerate(l for l in lines if l and l[0] == "CLOSED_RESULT")}
    return out


ok = True
with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(4) as pool:
    for n, (name, spec, beta, options, observables) in enumerate(CASES):
        path = Path(folder) / f"{n}.spec"; path.write_text(spec)
        files = []
        for k, text in enumerate(observables):
            files.append(Path(folder) / f"{n}_{k}.op"); files[-1].write_text(text)
        extra = ["--closed_obs", ",".join(map(str, files))] if files else []
        runs = list(pool.map(lambda s: chain(path, beta, s, options.split() + extra), range(1, CHAINS + 1)))
        for k, x in exact(path, beta, observables).items():
            v = np.array([r[k] for r in runs]); e = v.std(ddof=1) / CHAINS ** 0.5; dev = (v.mean() - x) / e
            good = abs(dev) < 4.5
            ok &= good
            print(f"{name:22s} {k:3s} {v.mean():10.5f} +- {e:.5f}  exact {x:10.5f}  {dev:+.2f}  {'ok' if good else 'FAILED'}", flush=True)
    # hopping between modes 0 and 1 is not a product of transitions of the pairing example: must be refused
    path = Path(folder) / "refused.op"; path.write_text(nearest)
    try:
        chain(base / "examples/pairing_3modes.spec", 1.0, 1, ["--sweeps", "100", "--closed_obs", str(path)])
        refused = False
    except RuntimeError as e:
        refused = "not covered" in str(e)
    ok &= refused
    print("uncovered observable refused:", "ok" if refused else "FAILED")
sys.exit(not ok)
