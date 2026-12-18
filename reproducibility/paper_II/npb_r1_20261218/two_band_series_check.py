"""Independent evaluation of the two-band example of Figure 3 (units 2M = 1).

Interior: logarithmic coefficient of the mode exp(-i omega r_*) from the Frobenius
series of swave_series.py, with no ODE integrator.
Exterior: integration in the tortoise coordinate x = r_* (two_band.py integrates in r),
matched at large radius to the ingoing wave with its 1/r corrections; tau_in = 1/A_in.
Prints the ratio d = B_1/B_2, the transmitted fraction P_H and the coefficient C_+(0),
to be compared with the values of two_band.py quoted in the supplementary notes.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw, roots_legendre
from swave_series import connection

BANDS = ((0.30, 0.10), (0.85, 0.15))


def ingoing_at_infinity(w, r, order=14):
    lam = 2j*w
    a = [1.0 + 0j, 0.0j]
    for n in range(1, order):
        a.append((n*n*a[n-1] - n*(n+1)*a[n])/(lam*(n+1)))
    h = sum(c*r**(-n) for n, c in enumerate(a))
    dh = sum(-n*c*r**(-n-1) for n, c in enumerate(a))
    return h, dh


def tau_in(w, x0=-34.0, R=260.0, tol=1e-12):
    def rhs(x, y):
        r = 1.0 + np.real(lambertw(np.exp(x - 1.0)))
        return [y[1], ((r - 1.0)/r**4 - w*w)*y[0]]
    xR = R + np.log(R - 1.0)
    start = np.exp(-1j*w*x0)
    sol = solve_ivp(rhs, (x0, xR), [start, -1j*w*start], method="DOP853", rtol=tol, atol=tol*1e-3)
    psi, dpsi = sol.y[:, -1]
    h, dh = ingoing_at_infinity(w, R)
    e = np.exp(-1j*w*xR)
    a, da = e*h, e*((R - 1)/R*dh - 1j*w*h)
    b, db = np.conj(a), np.conj(da)
    det = a*db - b*da
    a_in, a_out = (psi*db - b*dpsi)/det, (a*dpsi - psi*da)/det
    return 1.0/a_in, a_out/a_in


def frak_b(w):
    _, b = connection(-float(w))
    return np.sqrt(2.0/3.0)*complex(b)/np.sqrt(4*np.pi*w)


def evaluate(n):
    u, wt = roots_legendre(n)
    bump = np.exp(-1.0/(1.0 - u*u))
    amp, norm, trans = [], [], []
    for c, h in BANDS:
        w, dw = c + h*u, h*wt
        tau = np.array([tau_in(x)[0] for x in w])
        B = np.array([frak_b(x) for x in w])
        amp.append(np.sum(dw*bump*tau*B)/np.sqrt(4*np.pi))
        norm.append(np.sum(dw*bump**2))
        trans.append(np.sum(dw*bump**2*abs(tau)**2))
    d = amp[0]/amp[1]
    n2 = norm[0] + abs(d)**2*norm[1]
    return d, (trans[0] + abs(d)**2*trans[1])/n2, 6*abs(amp[0])**2/n2


if __name__ == "__main__":
    for w in (0.2, 0.3, 0.85, 1.0):
        t, rho = tau_in(w)
        print(f"omega={w:4.2f}  tau_in={t:.10f}  flux defect={abs(t)**2 + abs(rho)**2 - 1:+.1e}  B={frak_b(w):.10f}")
    for n in (24, 40):
        d, p_h, c0 = evaluate(n)
        print(f"{n} nodes per band:  d={d:.10f}  P_H={p_h:.10f}  C_+(0)={c0:.8e}")
