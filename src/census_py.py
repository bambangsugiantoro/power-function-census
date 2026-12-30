"""Census of differential spectra of power functions x^d over GF(p^n), up to Frobenius.
Usage: python census_py.py P N  (feasible for p**n up to ~60000)"""
import sys, itertools, math
from collections import Counter
import numpy as np

def prim_poly_field(p, n):
    q = p**n; pw = p**np.arange(n)
    for coeffs in itertools.product(range(p), repeat=n):
        if coeffs[0] == 0: continue
        c = np.array(coeffs); cur = np.zeros(n, dtype=np.int64); cur[0] = 1
        seen = np.zeros(q, dtype=bool); digs = np.zeros((q-1, n), dtype=np.int64); ok = True
        for k in range(q-1):
            v = int(cur @ pw)
            if seen[v]: ok = False; break
            seen[v] = True; digs[k] = cur
            top = cur[-1]; cur = np.roll(cur, 1); cur[0] = 0; cur = (cur - top*c) % p
        if ok and int(cur @ pw) == 1 and seen.sum() == q-1: return digs, pw
    raise RuntimeError("no primitive polynomial found")

def census(p, n):
    q = p**n; m = q-1
    digs, pw = prim_poly_field(p, n)
    logt = np.full(q, -1, dtype=np.int64); logt[digs @ pw] = np.arange(m)
    plus1 = digs.copy(); plus1[:, 0] = (plus1[:, 0]+1) % p
    lp1 = logt[plus1 @ pw]; ks = np.arange(m); valid = (lp1 >= 0)[:, None]
    seen = np.zeros(m, dtype=bool); rows = []
    for d in range(1, m):
        if seen[d]: continue
        e = d; cos = []
        while True:
            cos.append(e); seen[e] = True; e = e*p % m
            if e == d: break
        Ad = digs[np.maximum((lp1*d) % m, 0)] * valid
        Bd = digs[(ks*d) % m]
        arr = np.bincount(((Ad-Bd) % p) @ pw, minlength=q); arr[1] += 1   # x=0 gives b=1
        rows.append((p, n, min(cos), len(cos), math.gcd(d, m), int(arr.max()), dict(sorted(Counter(arr.tolist()).items()))))
    return rows

if __name__ == "__main__":
    p, n = int(sys.argv[1]), int(sys.argv[2])
    for r in census(p, n):
        if r[5] <= 2: print(r)
