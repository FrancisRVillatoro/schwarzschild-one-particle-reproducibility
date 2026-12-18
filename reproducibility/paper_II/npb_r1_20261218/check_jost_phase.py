"""Phase difference delta_l(K) between the two interior time variables, Eq. (C.1), and
its law at large K,  delta_l(K) ~ Gamma(1/3) Gamma(1/6) / (4 sqrt(pi)) [l(l+1)]^(2/3) K^(-1/3).
Units 2M = 1."""
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma

PREFACTOR = gamma(1/3)*gamma(1/6)/(4*np.sqrt(np.pi))


def delta(l, K):
    L2 = l*(l + 1)
    # With sqrt(K^2 + U) - K = U/(sqrt(K^2 + U) + K) and r = s^2 the integrand of Eq. (C.1)
    # becomes 2 L^2 / [sqrt(K^2 s^6 + L^2 (1 - s^2)) + K s^3], which is smooth on [0, 1].
    f = lambda s: 2*L2/(np.sqrt(K*K*s**6 + L2*(1 - s*s)) + K*s**3)
    s_c = min(0.5, (L2/K**2)**(1/6))          # scale of the transition, r = (L/K)^(2/3)
    return quad(f, 0, 1, points=[s_c], limit=400, epsabs=1e-12, epsrel=1e-12)[0]


if __name__ == "__main__":
    print("prefactor = %.6f" % PREFACTOR)
    print(" l        K      delta_l(K)     asymptotic law    ratio")
    for l in (1, 2):
        for K in (1e2, 1e4, 1e6):
            d = delta(l, K)
            a = PREFACTOR*(l*(l + 1))**(2/3)*K**(-1/3)
            print(f"{l:2d}  {K:8.0e}   {d:.8f}     {a:.8f}     {d/a:.6f}")
