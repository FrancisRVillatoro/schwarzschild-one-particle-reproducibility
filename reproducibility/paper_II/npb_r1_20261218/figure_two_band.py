"""Figure 3 of the article: two incoming s-wave packets with the same incident and
transmitted spectra and different local stress coefficients (units 2M = 1).

Writes two_band_spectra.pdf (left panel) and two_band_coefficient.pdf (right panel).
The radial problems are solved by the routines of two_band.py at its finest settings.
"""
import numpy as np
from numpy import pi
from scipy.special import roots_legendre
from two_band import exterior, interior, BANDS, D
from figstyle import panel, save, BLUE, ORANGE, INK, GREY


def profiles(n, t):
    x, weights = roots_legendre(n)
    w = np.concatenate([c + h*x for c, h in BANDS])
    dw = np.concatenate([h*weights for c, h in BANDS])
    bump = np.exp(-1/(1 - x*x))
    f = np.concatenate([bump, D*bump])
    f /= np.sqrt(dw @ abs(f)**2)
    tau, _ = exterior(w, .005, 16, 150., 20, 8e-14)
    B, _ = interior(w, .005, 16, 1e-6, 8e-14)
    data = f*tau*B/np.sqrt(4*pi)

    def amplitudes(indices):
        return np.concatenate([np.exp(-1j*np.outer(tt, w[indices])) @ (data[indices]*dw[indices])
                               for tt in np.array_split(t, 12)])

    a, b = amplitudes(slice(n)), amplitudes(slice(n, None))
    transmitted = dw @ abs(f*tau)**2
    parseval = 3*pi*(dw @ abs(data)**2)          # integral of C_F over t_* at fixed angle
    return w, abs(f)**2, abs(f*tau)**2, 1.5*abs(a + b)**2, 1.5*abs(a - b)**2, transmitted, parseval


def main():
    t = np.linspace(-40, 40, 1601)
    w, inc, trans, cp, cm, p_h, parseval = profiles(144, t)
    _, _, _, cp2, cm2, _, _ = profiles(96, t)
    change = np.max(np.abs(np.r_[cp - cp2, cm - cm2]))
    if change > 1e-11:
        raise ArithmeticError("coefficient not converged in the frequency quadrature")
    n = len(w)//2

    fig, ax = panel()
    for sl in (slice(0, n), slice(n, None)):
        ax.fill_between(w[sl], trans[sl], inc[sl], color="#e9ebee", lw=0)
        ax.plot(w[sl], inc[sl], color=INK, lw=1.5, label=r"$|F_\pm|^2$" if sl.start == 0 else None)
        ax.plot(w[sl], trans[sl], color=INK, lw=1.3, ls=(0, (4, 2.2)),
                label=r"$|\tau^{\rm in}F_\pm|^2$" if sl.start == 0 else None)
    ax.set(xlim=(0.13, 1.06), ylim=(0, 9), xlabel=r"$\omega$", ylabel="spectral density")
    ax.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticks([0, 2, 4, 6, 8])
    ax.legend(loc="upper right", handlelength=2.3)
    save(fig, "two_band_spectra.pdf")

    fig, ax = panel()
    ax.axvline(0, color=GREY, lw=0.6)
    ax.plot(t, 1e4*cp, color=BLUE, lw=1.6, label=r"$F_+$")
    ax.plot(t, 1e4*cm, color=ORANGE, lw=1.5, ls=(0, (4, 2.2)), label=r"$F_-$")
    ax.plot([0], [1e4*cp[800]], "o", ms=4.5, color=BLUE, mec="white", mew=0.8, zorder=5)
    ax.plot([0], [1e4*cm[800]], "o", ms=4.5, color=ORANGE, mec="white", mew=0.8, zorder=5, clip_on=False)
    ax.set(xlim=(-40, 40), ylim=(0, 6.2), xlabel=r"$t_*$", ylabel=r"$10^4\,C_F(t_*)$")
    ax.set_xticks([-40, -20, 0, 20, 40])
    ax.set_yticks([0, 2, 4, 6])
    ax.legend(loc="upper right", handlelength=2.3)
    save(fig, "two_band_coefficient.pdf")

    print("change from 96 to 144 nodes per band: %.1e" % change)
    print("P_H = %.10f" % p_h)
    print("C_+(0) = %.8e    C_-(0) = %.1e" % (cp[800], cm[800]))
    dt = t[1] - t[0]
    print("integral of C_F over t_* at fixed angle: %.8f (frequency space), "
          "%.8f and %.8f (F_+ and F_- on the plotted window)" % (parseval, dt*cp.sum(), dt*cm.sum()))


if __name__ == "__main__":
    main()
