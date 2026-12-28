"""Compare the simulation with dense diagonalization for four Hamiltonians, using one executable."""
import subprocess, sys
from pathlib import Path
base = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(base / "tools"))
from run_chains import average

GENERAL = "--therm 20000 --sweeps 200000 --steps 6 --worm 1 --sub 1 --loop 0".split()
MOLECULAR = "--molecular 1 --kappa 0.35 --therm 10000 --sweeps 100000".split()
CASES = [("inputs/lattice_and_random/hubbard.spec", 1.0, GENERAL),
         ("inputs/lattice_and_random/pairing.spec", 1.0, GENERAL),
         ("inputs/lattice_and_random/mixed3.spec", 1.0, GENERAL),
         ("tests/H4.spec", 1.5, MOLECULAR)]
ok = True
for spec, beta, options in CASES:
    r = subprocess.run([sys.executable, str(base / "tools/spec_ed.py"), str(base / spec), "--betas", str(beta),
                        "--full", "--sign"], text=True, capture_output=True, check=True)
    w = next(l for l in r.stdout.splitlines() if l.startswith("EXACT")).replace("=", " ").split()[1:]
    exact = {w[i]: float(w[i + 1]) for i in range(0, len(w), 2)}
    exact["sign"] = exact["avg_sign"]
    means, _ = average(base / spec, beta, options)
    for k in ("E", "sign"):
        m, e = means[k]; dev = (m - exact[k]) / e
        good = abs(dev) < 4.5
        ok &= good
        print(f"{spec:42s} {k:5s} {m:11.5f} +- {e:.5f}  exact {exact[k]:11.5f}  {dev:+.2f}  {'ok' if good else 'FAILED'}")
sys.exit(not ok)
