#!/usr/bin/env python3
"""Schwarzschild s wave, 2M=1. Run 'python two_band.py > run.json'.

Two normalized incoming packets have the same |F| but different local stress.
The complex weight D is held fixed across all runs. See the accompanying notes.
"""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import json
import sys
import numpy as np
from numpy import pi
import scipy
from scipy.integrate import solve_ivp
from scipy.special import expit, roots_legendre

BANDS = ((.30, .10), (.85, .15))
D = 0.26529067363-0.29740135500j  # pilot B1/B2 rounded to 11 decimal places


def integrate(rhs, a, b, y0, tol):
    sol = solve_ivp(rhs, (a, b), np.concatenate(y0), method="DOP853",
                    rtol=tol, atol=tol*.01)
    if not sol.success:
        raise RuntimeError(sol.message)
    return np.split(sol.y[:, -1], 2)


def evaluate(c, z):
    """Polynomial and its derivative at z, with frequency-dependent coefficients."""
    y, dy = c[-1], 0.
    for a in c[-2::-1]:
        dy, y = z*dy+y, z*y+a
    return y, dy


def horizon(w, r, order):
    """Ingoing unit-horizon reduced mode = exp(-iw r_*) h(r), analytic h."""
    z = 2j*w
    c = [np.zeros_like(z), np.zeros_like(z), np.ones_like(z)]
    for n in range(order):
        val = ((1-n*(2*n-1-3*z))*c[-1]
               -(n-1)*(n-2-3*z)*c[-2]+z*(n-2)*c[-3])
        c.append(val/((n+1)*(n+1-z)))
    h, dh = evaluate(c[2:], r-1)
    phase = np.exp(-1j*w*(r+np.log(abs(r-1))))
    return phase*h, phase*((r-1)/r*dh-1j*w*h)


def incoming(w, r, order):
    """Ingoing unit-infinity reduced mode and tortoise derivative at r."""
    c = [np.ones_like(w), np.zeros_like(w)]
    for n in range(1, order):
        c.append((n*n*c[-2]-n*(n+1)*c[-1])/(2j*w*(n+1)))
    h, dh = evaluate(c, 1/r)
    phase = np.exp(-1j*w*(r+np.log(r-1)))
    return phase*h, phase*(-(r-1)/r**3*dh-1j*w*h)


def exterior(w, delta, order, radius, far_order, tol):
    def rhs(r, y):
        psi, dxpsi = np.split(y, 2)
        return np.concatenate((r/(r-1)*dxpsi, (1/r**3-w*w*r/(r-1))*psi))
    y, v = integrate(rhs, 1+delta, radius, horizon(w, 1+delta, order), tol)
    a, b = incoming(w, radius, far_order)
    det = a*b.conj()-b*a.conj()
    ain = (y*b.conj()-v*a.conj())/det
    aout = (a*v-b*y)/det
    tau = 1/ain
    refl = aout/ain
    return tau, np.max(np.abs(abs(tau)**2+abs(refl)**2-1))


def interior(w, delta, order, rmin, tol):
    # q=psi/r and p=r(1-r)q_r are a canonical pair for z=log[r/(1-r)].
    def rhs(z, y):
        q, p = np.split(y, 2)
        return np.concatenate((p, -(w*w)*expit(z)**4*q))
    r0 = 1-delta
    psi, dxpsi = horizon(w, r0, order)
    init = psi/r0, -r0*dxpsi-(1-r0)*psi/r0
    q, p = integrate(rhs, np.log(r0/(1-r0)), np.log(rmin/(1-rmin)), init, tol)
    B = np.sqrt(2/3)*p/np.sqrt(4*pi*w)
    return B, np.max(np.abs(np.imag(q.conj()*p)/w-1))


def pair(z):
    return [float(z.real), float(z.imag)]


def diagnostic(n, delta, order, radius, far_order, rmin, tol):
    u, wt = roots_legendre(n)
    w = np.concatenate([center+width*u for center, width in BANDS])
    dw = np.concatenate([width*wt for center, width in BANDS])
    bump = np.tile(np.exp(-1/(1-u*u)), 2)
    tau, flux_error = exterior(w, delta, order, radius, far_order, tol)
    B, wronskian_error = interior(w, delta, order, rmin, tol)
    y00 = 1/np.sqrt(4*pi)
    terms = dw*bump*tau*B*y00
    s1, s2 = terms[:n].sum(), terms[n:].sum()
    spectrum = bump**2
    spectrum[n:] *= abs(D)**2
    norm = np.sqrt(dw@spectrum)
    prob = dw@(spectrum*abs(tau)**2)/norm**2
    coeff = [1.5*abs((s1+phase*D*s2)/norm)**2 for phase in (1, 1j, -1)]
    dB_minus = -1j*(w[:n]@terms[:n]-D*(w[n:]@terms[n:]))/norm
    return dict(n_per_band=n, delta=delta, horizon_order=order, radius=radius,
                far_order=far_order, rmin=rmin, rtol=tol, atol=tol*.01,
                max_flux_error=flux_error, max_interior_wronskian_error=wronskian_error,
                B1=pair(s1), B2=pair(s2), B1_over_B2=pair(s1/s2),
                incoming_norm_before_normalization=norm, P_H=prob,
                C_0=coeff[0], C_pi_over_2=coeff[1], C_pi=coeff[2],
                B_plus=pair((s1+D*s2)/norm), B_minus=pair((s1-D*s2)/norm),
                dt_B_minus=pair(dB_minus))


def direct_mode(w, rstop):
    """Second radial formulation with a first-order horizon start."""
    r0 = 1+np.sign(rstop-1)*1.e-8
    slope = 2j*w/(1-2j*w)

    def rhs(r, y):
        u, v = np.split(y, 2)
        return np.concatenate([v, ((1+2j*w*r*r-2*r)*v+2j*w*r*u)/(r*(r-1))])

    u, v = integrate(rhs, r0, rstop, (1+slope*(r0-1), slope), 2.e-13)
    r = rstop
    if r < 1:
        phase = np.exp(-1j*w*(r+np.log(1-r)))
        p = phase*(r*(1-r)*v+1j*w*r*r*u)
        return np.sqrt(2/3)*p/np.sqrt(4*pi*w)
    # Plane-wave projection corrected only through order r^(-2).
    return (1+1/(4j*w*r*r))/(r*u+1j*(1-1/r)*(u+r*v)/(2*w))


def cross_check():
    w = np.array([.2, .25, .3, .4, .7, .85, 1.])
    tau, _ = exterior(w, .005, 16, 150., 20, 8.e-14)
    B, _ = interior(w, .005, 16, 1.e-6, 8.e-14)
    tau_diff = {str(R): float(np.max(np.abs(direct_mode(w, R)-tau)))
                for R in [100, 200, 400, 800]}
    b_diff = float(np.max(np.abs(direct_mode(w, 1.e-6)-B)))
    return dict(frequencies=w.tolist(), max_abs_tau_diff_by_radius=tau_diff,
                max_abs_B_diff=b_diff)


if __name__ == "__main__":
    settings = [(48, .02, 10, 64., 10, 1.e-4, 2.e-11),
                (96, .01, 12, 100., 16, 1.e-5, 1.e-12),
                (144, .005, 16, 150., 20, 1.e-6, 8.e-14)]
    runs = [diagnostic(*setting) for setting in settings]
    checks = cross_check()
    if any(abs(row["P_H"]-runs[-1]["P_H"]) > 1.e-8 or
           abs(row["C_0"]-runs[-1]["C_0"]) > 1.e-10 or
           abs(row["C_pi_over_2"]-row["C_0"]/2) > 1.e-10 or
           row["C_pi"] > 1.e-18 or row["max_flux_error"] > 1.e-8 or
           row["max_interior_wronskian_error"] > 1.e-9 for row in runs):
        raise RuntimeError("Two-band convergence or normalization check failed.")
    if (checks["max_abs_B_diff"] > 1.e-9 or
            checks["max_abs_tau_diff_by_radius"]["800"] > 1.e-7):
        raise RuntimeError("Second radial formulation disagrees.")
    print(json.dumps(dict(python=sys.version.split()[0], numpy=np.__version__,
                          scipy=scipy.__version__, bands_center_halfwidth=BANDS,
                          fixed_d=pair(D), runs=runs, cross_check=checks), indent=2, allow_nan=False))
