#!/usr/bin/env python3
"""Exact thermal averages for a bpmr_gen / upmr_gen spec file, by full diagonalization.

Uses the same operator conventions as the sampler (operators act right to left, Jordan--Wigner
signs from the fermion components preceding the acted-on mode, spin values v = 0..2S with
S^z = v - S, bosons truncated at nmax) and the same sector: if the spec is canonical, the fermion
number of the root is fixed, and every `conserve` quantity is fixed at its root value.

The trace runs over all states with these values, as in the sampler. --connected restricts it to the
states that the off-diagonal displacements connect to the root, as in the sampler with
--root_exchange 0.

Usage: python3 spec_ed.py SPEC --betas 1,2,4 [--maxdim 20000] [--connected]
Prints the traced space (root_coset or full_sector, with the sector dimension), then for each
beta: E, the off-diagonal energy of each term tag (H_tag), <q> = -beta <H_offdiag>, and each
diagonal observable.
"""
import argparse, itertools, math, sys
import numpy as np

OPS = {"cd", "c", "n", "Sp", "Sm", "Sz", "bd", "b", "nb"}


def load(fn):
    comps, root, canonical, terms, obs, cons = [], [], False, [], {}, {}
    for line in open(fn):
        w = line.split()
        if not w:
            continue
        if w[0] == "comp":
            if w[1] == "F":
                comps.append(("F", 2, 0, 0.5))
            elif w[1] == "S":
                d = int(w[2]); comps.append(("S", d, 0, (d - 1) / 2))
            elif w[1] == "B":
                comps.append(("B", 0, int(w[2]), 0))
        elif w[0] == "canonical":
            canonical = bool(int(w[1]))
        elif w[0] == "root":
            root = [int(x) for x in w[1:]]
        elif w[0] in ("term", "obs", "conserve"):
            tag = w[1]; re_ = float(w[2]); i = 3; im = 0.0
            if w[0] == "term":
                im = float(w[3]); i = 4
            k = int(w[i]); i += 1
            ops = [(w[i + 2 * j], int(w[i + 2 * j + 1])) for j in range(k)]
            s = (complex(re_, im), ops)
            if w[0] == "term":
                terms.append(s + (tag,))
            elif w[0] == "obs":
                obs.setdefault(tag, []).append(s)
            else:
                cons.setdefault(tag, []).append(s)
    return comps, root, canonical, terms, obs, cons


def act(comps, s, z):
    coef, ops = s[0], s[1]
    z = list(z); a = coef
    for op, c in reversed(ops):
        kind, d, nmax, S = comps[c]; v = z[c]
        par = sum(z[j] for j in range(c) if comps[j][0] == "F") % 2
        if op == "cd":
            if v == 1: return None, 0
            if par: a = -a
            z[c] = 1
        elif op == "c":
            if v == 0: return None, 0
            if par: a = -a
            z[c] = 0
        elif op == "n":
            if v == 0: return None, 0
        elif op == "Sp":
            if v == d - 1: return None, 0
            m = v - S; a *= math.sqrt(S * (S + 1) - m * (m + 1)); z[c] = v + 1
        elif op == "Sm":
            if v == 0: return None, 0
            m = v - S; a *= math.sqrt(S * (S + 1) - m * (m - 1)); z[c] = v - 1
        elif op == "Sz":
            a *= (v - S)
        elif op == "bd":
            if v >= nmax: return None, 0
            a *= math.sqrt(v + 1); z[c] = v + 1
        elif op == "b":
            if v <= 0: return None, 0
            a *= math.sqrt(v); z[c] = v - 1
        elif op == "nb":
            a *= v
        if a == 0:
            return None, 0
    return tuple(z), a


def diagval(comps, strs, z):
    tot = 0.0
    for s in strs:
        z2, a = act(comps, s, z)
        if z2 is not None:
            if tuple(z2) != tuple(z):
                sys.exit("obs/conserve string is off-diagonal; only diagonal strings are supported")
            tot += a.real
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spec"); ap.add_argument("--betas", default="1")
    ap.add_argument("--maxdim", type=int, default=20000)
    ap.add_argument("--connected", action="store_true")
    ap.add_argument("--full", action="store_true", help="the default; accepted for compatibility")
    ap.add_argument("--sign", action="store_true",
                    help="also print the average sign Z/Z_stoq, Z_stoq the partition function of the stoquasticized "
                         "Hamiltonian (same diagonal, off-diagonal -|H_xy|), which is what PMR sampling of |W| sees")
    a = ap.parse_args()
    comps, root, canonical, terms, obs, cons = load(a.spec)
    ranges = [range(2) if k == "F" else range(d) if k == "S" else range(nmax + 1) for k, d, nmax, _ in comps]
    nf_root = sum(root[c] for c, K in enumerate(comps) if K[0] == "F")
    cons_root = {k: diagval(comps, v, tuple(root)) for k, v in cons.items()}
    basis = []
    for z in itertools.product(*ranges):
        if canonical and sum(z[c] for c, K in enumerate(comps) if K[0] == "F") != nf_root:
            continue
        if any(abs(diagval(comps, v, z) - cons_root[k]) > 1e-9 for k, v in cons.items()):
            continue
        basis.append(z)
        if len(basis) > a.maxdim:
            sys.exit("sector dimension exceeds --maxdim")
    nsector = len(basis)
    # displacement of each off-diagonal string (mod 2 for F, mod d for S, integer for B)
    def disp(ops):
        dd = {}
        for op, c in ops:
            sh = 1 if op in ("cd", "Sp", "bd") else -1 if op in ("c", "Sm", "b") else 0
            dd[c] = dd.get(c, 0) + sh
        out = []
        for c, x in dd.items():
            k, d, nmax, _ = comps[c]
            x = x % 2 if k == "F" else x % d if k == "S" else x
            if x: out.append((c, x))
        return tuple(sorted(out))
    # label tags as in the sampler: off-diagonal strings are grouped by displacement; a label keeps
    # its strings' tag when they agree and is tagged "mixed" otherwise
    ltag = {}
    for st_ in terms:
        dv = disp(st_[1])
        if dv:
            ltag[dv] = st_[2] if ltag.get(dv, st_[2]) == st_[2] else "mixed"
    if a.connected and not a.full and (canonical or cons):
        disps = sorted({disp(s[1]) for s in terms} - {()})
        inbasis = set(basis); reach = {tuple(root)}; stack = [tuple(root)]
        while stack:
            z = stack.pop()
            for dv in disps:
                z2 = list(z)
                for c, x in dv:
                    k, d, nmax, _ = comps[c]
                    z2[c] = (z2[c] + x) % 2 if k == "F" else (z2[c] + x) % d if k == "S" else z2[c] + x
                z2 = tuple(z2)
                if z2 in inbasis and z2 not in reach:
                    reach.add(z2); stack.append(z2)
        basis = [z for z in basis if z in reach]
    idx = {z: i for i, z in enumerate(basis)}
    D = len(basis)
    H = np.zeros((D, D), complex); Hoff = {}
    for j, z in enumerate(basis):
        for s in terms:
            z2, amp = act(comps, s, z)
            if z2 is None:
                continue
            if z2 not in idx:
                sys.exit("Hamiltonian leaves the traced space: check canonical/conserve lines")
            H[idx[z2], j] += amp
            if z2 != z:                       # off-diagonal part, resolved by term tag
                Hoff.setdefault(ltag[disp(s[1])], np.zeros((D, D), complex))[idx[z2], j] += amp
    if np.abs(H - H.conj().T).max() > 1e-10:
        sys.exit("H is not Hermitian")
    ev, U = np.linalg.eigh(H)
    if a.sign:
        Hs = -np.abs(H); np.fill_diagonal(Hs, np.real(np.diag(H)))
        evs = np.linalg.eigvalsh(Hs)
    O = {k: np.array([diagval(comps, v, z) for z in basis]) for k, v in obs.items()}
    trace = "full_sector" if (a.full or not a.connected or not (canonical or cons)) else "root_coset"
    print(f"spec={a.spec} dim={D} trace={trace} sector_dim={nsector}")
    for beta in [float(x) for x in a.betas.split(",")]:
        w = np.exp(-beta * (ev - ev.min())); Z = w.sum()
        P = (np.abs(U) ** 2) @ (w / Z)          # thermal diagonal populations in the basis
        line = f"EXACT beta={beta:g} E {float((ev * w).sum() / Z):.16g}"
        if a.sign:
            line += f" avg_sign {float(Z / np.exp(-beta * (evs - ev.min())).sum()):.16g}"
        rho = (U * (w / Z)) @ U.conj().T
        qq = 0.0
        for tag in sorted(Hoff):
            val = float(np.real(np.trace(rho @ Hoff[tag]))); qq -= beta * val
            line += f" H_{tag} {val:.16g}"
        line += f" q {qq:.16g}"   # <q> = -beta <H_offdiag> in PMR
        for k, v in O.items():
            line += f" {k} {float(P @ v):.16g}"
        print(line)


if __name__ == "__main__":
    main()
