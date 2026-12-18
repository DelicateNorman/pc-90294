"""High-precision diagnostics for the scale limits; requires mpmath."""
from mpmath import mp

mp.dps = 170
ln = mp.log
log2 = lambda z: ln(z)/mp.ln2


def h(u):
    if not u or u == 1:
        return mp.zero
    return -(u*ln(u)+(1-u)*mp.log1p(-u))/mp.ln2


def inv(x):
    # Newton corrections from below on the increasing half.
    p = x/(2*log2(1/x)+4)
    for _ in range(14):
        p += (x-h(p))/log2((1-p)/p)
    assert abs(h(p)/x-1) < mp.mpf("1e-145")
    return p


def G(x, y):
    u, v = inv(x), inv(y)
    w = u+v-2*u*v
    diff = x+y-h(w)
    direct = w*h(u*(1-v)/w)+(1-w)*h(u*v/(1-w))
    assert abs(diff/direct-1) < mp.mpf("1e-80")
    return direct


def phi(q):
    return -mp.log1p(-q)-q


def test():
    print("b  L=ln(1/r)  L*(G/r-Psi)  predicted  L^2*residual")
    for b in (mp.mpf(1)/4, mp.mpf(3)):
        psi = (1+b)*h(1/(1+b))
        target = b*ln(b)*log2((1+b)/b)
        for length in (12, 40, 120, 240):
            r = mp.exp(-length)
            x = h(r)
            delta = length*(G(x, b*x)/r-psi)
            print(*(mp.nstr(v, 10) for v in
                    (b, length, delta, target, length*(delta-target))))
        assert abs(delta-target) < mp.mpf(".02")
    print("imbalance: ratio x/y and G(x,y)/x")
    for dx, dy in ((80, 8), (100, 50), (120, 119)):
        x, y = mp.mpf(10)**-dx, mp.mpf(10)**-dy
        print(mp.nstr(x/y, 6), mp.nstr(G(x, y)/x, 15))

    print("pure qubit: L, (entropy-first term) in nats / r, moving cut / r")
    # For eigenvalues 1-r,r the only oriented row is the larger one.
    # Integrate in log z so both moving endpoints are resolved.
    with mp.workdps(65):
        for length in (12, 40, 120, 240):
            r = mp.exp(-length)
            ell_nats = r*(1-r)*ln((1-r)/r)/(1-2*r)
            exact = (h(r)*mp.ln2-ell_nats)/r
            t = 1/(1-r)
            def shifted(v):
                z = mp.exp(v)
                return (1-r)*phi(t/(z+t)/(1+r*z))*z
            a = mp.mpf(length)/4
            inside = mp.quad(shifted, [-a, 0, a])
            assert 0 < inside < exact < 1
            print(length, mp.nstr(exact, 14), mp.nstr(inside, 14))
        assert 1-inside < mp.mpf("1e-22")


if __name__ == "__main__":
    test()
