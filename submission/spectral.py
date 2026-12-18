"""Finite diagnostics, not used as estimates in the proof. Python, NumPy, SciPy."""
from math import log, log2
import numpy as np
from scipy.integrate import quad

rng = np.random.default_rng(942867)
tol = 2e-10


def state(d, rank):
    a = rng.normal(size=(d, rank)) + 1j*rng.normal(size=(d, rank))
    a = a @ a.conj().T
    return a/a.trace().real


def h(p):
    if p == 0 or p == 1:
        return 0.
    return -p*log2(p)-(1-p)*log2(1-p)


def ell(p):
    if p == 0:
        return 0.
    if abs(1-2*p) < 1.e-7:
        return 0.5/log(2)
    return p*(1-p)*log2((1-p)/p)/(1-2*p)


def entropy(a):
    v = np.linalg.eigvalsh(a)
    assert min(v) > -1.e-12 and abs(sum(v)-1) < 1.e-12
    v = v[v > 0]
    return -v @ np.log2(v)


def information(pair):
    return entropy((pair[0]+pair[1])/2)-sum(map(entropy, pair))/2


def parity(p, q):
    return [(np.kron(p[0], q[t]) + np.kron(p[1], q[1-t]))/2 for t in (0, 1)]


def profile(pair):
    a, d = (pair[0]+pair[1])/2, (pair[0]-pair[1])/2
    e, v = np.linalg.eigh(a)
    # Only deliberately padded examples and lower-rank products have a nullspace.
    v, e = v[:, e > 1.e-13], e[e > 1.e-13]
    c = (v.conj().T @ d @ v)/np.sqrt(np.outer(e, e))
    assert max(abs(np.linalg.eigvalsh(c))) < 1+tol
    law = []
    for i, x in enumerate(e):
        for j, y in enumerate(e):
            law.append((min(x, y)/(x+y), abs(c[i, j])**2*(x+y)/2))
    assert sum(t for u, t in law) <= 1+tol
    lo, hi = (sum(f(u)*t for u, t in law) for f in (ell, h))
    value = information(pair)
    assert lo <= value+tol and value <= hi+tol
    return law, e, c, value, lo, hi


def integral(e, c):
    def integrand(s):
        g = np.sqrt(e/(e+s))
        z = np.linalg.eigvalsh(c*np.outer(g, g))
        return -np.log1p(-z*z).sum()/(2*log(2))
    return quad(integrand, 0., np.inf, epsabs=2.e-11, epsrel=2.e-11, limit=180)[0]


def check_blocks(e, c):
    # Check the moment comparisons before integration on several moving cuts.
    for s in (1.e-7, .0003, .017, .1, 1., 40.):
        m = e/(s+e)
        z = c*np.sqrt(np.outer(m, m))
        l = np.linalg.eigvalsh(z)
        for k in (1, 2, 3, 6, 11):
            full = sum(l**(2*k))
            majorant = (m**k) @ (abs(c)**2) @ (m**k)
            assert full <= majorant + tol
            for r in (.25, .004, 1.e-5):
                high = e > s/np.sqrt(r)
                off = z[high, :][:, ~high]
                row = (abs(off)**2).sum(axis=1)
                assert 2*sum(row**k) <= full+tol


def pure(p):
    return [np.array([[1-p, b*np.sqrt(p*(1-p))],
                      [b*np.sqrt(p*(1-p)), p]]) for b in (-1., 1.)]


def run():
    tests = []
    for d, b in ((2, 2), (2, 3), (3, 3), (3, 4), (4, 5)):
        for i in range(10):
            p = [state(d, d), state(d, 1+i % d)]
            q = [state(b, 1 if i % 3 else b), state(b, b if i % 2 else 1)]
            tests.append((p, q))
    tests += [(pure(.008), pure(.12)),
              ([np.pad(s, ((0, 1), (0, 1))) for s in pure(.03)], pure(.031)),
              ([np.diag([.7, .3]), np.diag([.3, .7])], pure(.2)),
              ([np.eye(3)/3]*2, pure(.5))]
    integral_error = pairing_error = 0.
    noncommuting = 0
    for i, (p, q) in enumerate(tests):
        a, b = profile(p), profile(q)
        law, e, c, value, lo, hi = profile(parity(p, q))
        noncommuting += int(all(np.linalg.norm(u@v-v@u) > 1.e-9 for u, v in (p, q)))
        via_inputs = sum(w*z*(h(s)+h(t)-h(s+t-2*s*t))
                         for s, w in a[0] for t, z in b[0])
        assert value <= via_inputs+tol
        pairing_error = max(pairing_error, abs(via_inputs-hi))
        check_blocks(e, c)
        if i % 10 == 1 or i >= 50:
            integral_error = max(integral_error, abs(integral(e, c)-value))
    assert integral_error < tol and pairing_error < tol
    print("pairs", len(tests), "both noncommuting", noncommuting)
    print("max determinant-integral error", format(integral_error, ".3e"))
    print("max spectral reweighting error", format(pairing_error, ".3e"))
    case = profile([np.diag([.75, .25]), np.diag([.25, .75])])
    assert case[5] > case[3]+.06
    print("inexact substitution control: envelope %.6f vs actual %.6f" %
          (case[5], case[3]))


if __name__ == "__main__":
    run()
