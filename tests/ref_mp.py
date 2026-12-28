"""140-bit reference for log|f[E]|, f = exp(-beta x), by dd-state node additions (book ch. 9,
Prop. aexp-update); independent of the Opitz recurrence in src/edd.h."""
import math, mpmath as mp
mp.mp.prec = 140
def log_g_mp(a):
    """log exp[a_0..a_q] for a_j >= 0 (mp), via dd-state additions (book Prop. aexp-update), sigma=0."""
    q = len(a)-1
    amax = max(a)
    M = int(math.e*amax + 80 + 0.5)
    A = [mp.mpf(x) for x in a]
    w = [mp.mpf(0)]*(M+1)
    # first node
    y = A[0]; w[0] = mp.mpf(1)
    for m in range(1, M+1): w[m] = y*w[m-1]/m
    for n in range(1, q+1):        # order after adding = n
        y = A[n]; prev = mp.mpf(0)
        for m in range(M+1):
            prev = (n*w[m] + y*prev)/(m+n)
            w[m] = prev
    S = mp.fsum(w)
    return mp.log(S) - mp.loggamma(q+1)
def log_edd_mp(E, beta, exact=True):
    """log|f[E]| for f=exp(-beta x). exact=True: nodes beta*E exact in mp. else: mimic code's double a_i."""
    L = len(E)-1
    if exact:
        bE = [mp.mpf(beta)*mp.mpf(e) for e in E]
        ym = max(bE); a = [ym - b for b in bE]
    else:
        ymd = max(beta*e for e in E); a = [ymd - beta*e for e in E]; ym = mp.mpf(ymd)
    if L == 0: return -ym
    return L*mp.log(mp.mpf(beta)) - ym + log_g_mp(a)
