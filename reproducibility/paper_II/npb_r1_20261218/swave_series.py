"""Massless s wave in the Schwarzschild interior (2M = 1): horizon-Jost solution
connected to the singularity by Frobenius series, with no ODE integrator.

g = sqrt(2K) exp(-i pi/4) psi_J / r  solves  r (1-r)^2 g'' + (1-r)(1-2r) g' + K^2 r^3 g = 0,
with g ~ exp(-i K eta) at the horizon (eta = -r - ln(1-r)) and g = a_K + b_K ln r + o(1)
at the singularity.  The two series (about r = 1 and about r = 0) both have radius of
convergence one and are matched at r = 1/2.  The endpoint-Hankel coefficients follow from
    alpha_H - beta_H = Q (i pi / 4) b_K,     alpha_H + beta_H = Q (a_K - d_K b_K / 2),
    Q = 2 exp(i pi/4) / sqrt(pi K),          d_K = ln(K/4) + Euler's constant.
A negative argument K = -omega gives the mode exp(-i omega r_*) used for the packets.
"""
import mpmath as mp


def _horizon(K, x, N):
    s = 1j*K
    g = [mp.e**(1j*K)]
    for m in range(N):
        gm1 = g[m-1] if m >= 1 else 0
        gm2 = g[m-2] if m >= 2 else 0
        num = (m*(m-1) + (2*s+2)*m + 2*K*K + s)*g[m] - 3*K*K*gm1 + K*K*gm2
        g.append(num/((m+1)*(m+1+2*s)))
    G = sum(c*x**n for n, c in enumerate(g))
    dG = sum(n*c*x**(n-1) for n, c in enumerate(g) if n)
    return x**s*G, -x**s*(s/x*G + dG)            # g and dg/dr at r = 1 - x


def _origin(K, r, N):
    c = [mp.mpf(1)]
    for m in range(N):
        cm1 = c[m-1] if m >= 1 else 0
        cm3 = c[m-3] if m >= 3 else 0
        c.append((m*(2*m+1)*c[m] - m*(m-1)*cm1 - K*K*cm3)/(m+1)**2)
    cc = lambda n: c[n] if 0 <= n < len(c) else 0
    dc = lambda n: (n+1)*cc(n+1) if n >= 0 else 0          # coefficients of y1'
    rhs = lambda m: -2*(dc(m) - 2*dc(m-1) + dc(m-2)) + cc(m) - cc(m-1)
    d = [mp.mpf(0)]                                         # y2 = y1 ln r + sum d_n r^n
    for m in range(N-1):
        dm1 = d[m-1] if m >= 1 else 0
        dm3 = d[m-3] if m >= 3 else 0
        d.append((rhs(m) + m*(2*m+1)*d[m] - m*(m-1)*dm1 - K*K*dm3)/(m+1)**2)
    y1 = sum(a*r**n for n, a in enumerate(c))
    y1p = sum(n*a*r**(n-1) for n, a in enumerate(c) if n)
    D = sum(a*r**n for n, a in enumerate(d))
    Dp = sum(n*a*r**(n-1) for n, a in enumerate(d) if n)
    return y1, y1p, y1*mp.log(r) + D, y1p*mp.log(r) + y1/r + Dp


def connection(K):
    """Return (a_K, b_K) at working precision adapted to |K|."""
    size = abs(float(K))
    mp.mp.dps = int(60 + 1.3*size)
    N = int(400 + 9*size)
    K = mp.mpf(K)
    r = mp.mpf(1)/2
    g, gp = _horizon(K, 1-r, N)
    y1, y1p, y2, y2p = _origin(K, r, N)
    det = y1*y2p - y2*y1p
    return (g*y2p - gp*y2)/det, (gp*y1 - g*y1p)/det


def endpoint_hankel(K):
    """Return (alpha_H, beta_H) of the phase-fixed horizon-Jost mode, K > 0."""
    a, b = connection(K)
    K = mp.mpf(K)
    Q = 2*mp.e**(1j*mp.pi/4)/mp.sqrt(mp.pi*K)
    d = mp.log(K/4) + mp.euler
    dif, tot = Q*1j*mp.pi/4*b, Q*(a - d*b/2)
    return (tot + dif)/2, (tot - dif)/2


A_S = lambda: mp.pi**3*mp.gamma(mp.mpf(1)/4)**2/(288*mp.gamma(mp.mpf(3)/4)**6)


if __name__ == "__main__":
    print("   K            K|beta_H|^2        1/pi - K/2        |alpha|^2-|beta|^2-1")
    for K in ("1e-6", "1e-4", "1e-2", "2", "8", "32", "128"):
        al, be = endpoint_hankel(K)
        k = mp.mpf(K)
        print(f"{K:>6}   {mp.nstr(k*abs(be)**2, 13):>16}   {mp.nstr(1/mp.pi - k/2, 13):>16}   "
              f"{mp.nstr(abs(al)**2 - abs(be)**2 - 1, 3)}")
    print("A_s =", mp.nstr(A_S(), 15))
