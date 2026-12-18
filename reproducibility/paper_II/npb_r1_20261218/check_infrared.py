"""Small-frequency Jost/Hankel matching in the massless s wave (2M=1).

Run with Python 3, NumPy and SciPy. Prints JSON to standard output.
s = ln[r/(1-r)].  g = sqrt(2K) exp(-i pi/4) psi_J / r.
h = g_s/(-iK). Propagation in (g,h) keeps both components order one.
"""
import json
import platform
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.special import expit


def evaluate(k, extent, tol):
    def rhs(s, y):
        g, h = y
        return -1j * k * np.array([h, expit(s)**4 * g])

    g0 = np.exp(1j*k*(1-extent))
    sol = solve_ivp(rhs, (extent, -extent), [g0, g0], method='DOP853',
                    rtol=tol, atol=tol*0.01, max_step=0.25)
    if not sol.success:
        raise RuntimeError(sol.message)
    g, h = sol.y[:, -1]
    b = -1j*k*h
    a = g + extent*b
    Q = 2*np.exp(1j*np.pi/4)/np.sqrt(np.pi*k)
    diff = Q*1j*np.pi*b/4
    total = Q*(a - (np.log(k/4)+np.euler_gamma)*b/2)
    alpha, beta = (total+diff)/2, (total-diff)/2
    kn = k*abs(beta)**2
    return dict(K=k, K_n=kn, first_order=1/np.pi-k/2,
                scaled_residual=(kn-1/np.pi+k/2)/(k*np.log(k))**2,
                scaled_lambda=np.pi*k/4*(abs(alpha)+abs(beta))**2,
                alpha_minus_beta_abs=abs(diff),
                wronskian_error=abs((g*h.conjugate()).real-1))


if __name__ == '__main__':
    runs = [dict(extent=s, tolerance=t, rows=[evaluate(k, s, t) for k in
            (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)])
            for s,t in [(26.,1e-10), (40.,5e-14)]]
    maximum_change = max(abs(a['K_n'] - b['K_n'])
                         for a,b in zip(runs[0]['rows'], runs[1]['rows']))
    if maximum_change > 1e-10 or abs(runs[1]['rows'][-1]['K_n']-1/np.pi+5e-7)>1e-9:
        raise ArithmeticError('Infrared refinement or asymptotic test failed')
    print(json.dumps(dict(python=platform.python_version(), numpy=np.__version__,
                          scipy=scipy.__version__, runs=runs,
                          maximum_change_K_n=maximum_change), indent=2))
