"""log_edd (src/edd.h) against a 140-bit mpmath reference (tests/ref_mp.py): q 0..2000,
beta*spread 1e-8..1000; families uniform / heavy repetition / near-coincident / low and high outliers.

usage (from the repository root; needs mpmath):  python3 tests/kernel_test.py tests/kernel_driver
"""
import os, sys, random, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_mp import log_edd_mp
from multiprocessing import Pool
rng = random.Random(11); cases = []
for L in [0,1,2,5,20,60,150,300,450,550,650,1000,2000]:
    for bs in [1e-8,1e-3,1,10,50,150,300,400,700,1000]:
        if L >= 650 and bs > 150: continue        # keep the mp reference affordable
        for fam in ['uniform','repeat','near','lowout','highout']:
            n = L + 1
            if fam == 'uniform': E = [bs*rng.random() for _ in range(n)]
            elif fam == 'repeat': lv = [0, bs, bs*rng.random()]; E = [rng.choice(lv) for _ in range(n)]
            elif fam == 'near': c = bs*rng.random(); E = [c + 1e-13*rng.random() for _ in range(n)]; E[0] = 0; E[-1] = bs
            elif fam == 'lowout': E = [bs]*n; E[0] = 0
            else: E = [0.0]*n; E[0] = bs
            rng.shuffle(E); cases.append((L, bs, fam, E))
inp = ''.join("1.0 %d " % len(E) + ' '.join(repr(e) for e in E) + '\n' for (_,_,_,E) in cases)
out = subprocess.run([sys.argv[1]], input=inp, capture_output=True, text=True)
vals = out.stdout.split()
def work(i): return float(log_edd_mp(cases[i][3], 1.0, False))
if __name__ == '__main__':
    assert len(vals) == len(cases), (len(vals), len(cases), out.stderr[-300:])
    with Pool(8) as p: refs = p.map(work, range(len(cases)), chunksize=1)
    worst = 0; bad = []
    for c, v, r in zip(cases, vals, refs):
        e = abs(float(v) - r) / max(1.0, abs(r)); worst = max(worst, e)
        if not e < 1e-11: bad.append((c[0], c[1], c[2], e))
    print(f"cases {len(cases)}  max scaled log error {worst:.2e}  failures(>1e-11) {len(bad)}", bad[:8])
    if bad: sys.exit(1)
