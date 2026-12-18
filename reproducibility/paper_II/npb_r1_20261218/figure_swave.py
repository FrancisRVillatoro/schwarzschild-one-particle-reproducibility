"""Figure 2 of the article: endpoint-Hankel occupation of the massless s-wave
horizon-Jost mode from the infrared to the ultraviolet (units 2M = 1).

Writes swave_occupation.pdf (left panel) and swave_ratio.pdf (right panel).
The connection coefficients come from the Frobenius series in swave_series.py.
"""
import numpy as np
import mpmath as mp
from swave_series import endpoint_hankel, A_S
from figstyle import panel, save, BLUE, INK, GREY


def main():
    K = np.logspace(-4, 3, 85)
    n = np.empty_like(K)
    defect = 0.0
    for i, k in enumerate(K):
        al, be = endpoint_hankel(mp.mpf(float(k)))
        n[i] = float(abs(be)**2)
        defect = max(defect, abs(float(abs(al)**2 - abs(be)**2 - 1)))
    if defect > 1e-25:
        raise ArithmeticError("normalization defect %.1e" % defect)
    a_s = float(A_S())
    lam = 1 + 2*n + 2*np.sqrt(n*(1 + n))          # principal covariance ratio (|alpha|+|beta|)^2

    fig, ax = panel()
    ax.axhline(1/np.pi, color=GREY, lw=0.8, ls=(0, (4, 3)))
    ax.axhline(a_s, color=GREY, lw=0.8, ls=(0, (1, 2)))
    ax.semilogx(K, K*n, color=BLUE, lw=1.7)
    ax.text(4.0e2, 1/np.pi + 0.005, r"$1/\pi$", color=INK, va="bottom", ha="right")
    ax.text(1.6e-4, a_s + 0.005, r"$A_s$", color=INK, va="bottom")
    ax.set(xlim=(1e-4, 1e3), ylim=(0.22, 0.46), xlabel=r"$K$", ylabel=r"$K\,|\beta_H|^2$")
    ax.set_xticks([1e-4, 1e-2, 1e0, 1e2])
    ax.set_yticks([0.25, 0.30, 0.35, 0.40, 0.45])
    save(fig, "swave_occupation.pdf")

    fig, ax = panel()
    ax.loglog(K, 4/(np.pi*K), color=GREY, lw=0.8, ls=(0, (4, 3)), label=r"$4/(\pi K)$")
    ax.loglog(K, 2*np.sqrt(a_s/K), color=GREY, lw=0.8, ls=(0, (1, 2)), label=r"$2\,(A_s/K)^{1/2}$")
    ax.loglog(K, lam - 1, color=BLUE, lw=1.7, label=r"$\lambda^{+}\!-\!1$")
    ax.set(xlim=(1e-4, 1e3), ylim=(1e-2, 3e4), xlabel=r"$K$", ylabel=r"$\lambda^{+}\!-\!1$")
    ax.set_xticks([1e-4, 1e-2, 1e0, 1e2])
    ax.set_yticks([1e-2, 1e0, 1e2, 1e4])
    handles, labels = ax.get_legend_handles_labels()
    ax.legend([handles[2], handles[0], handles[1]], [labels[2], labels[0], labels[1]],
              loc="upper right", handlelength=2.2)
    save(fig, "swave_ratio.pdf")

    i = int(np.argmin(K*n))
    print("normalization defect below %.0e" % max(defect, 1e-60))
    print("minimum of K|beta_H|^2 on the grid: %.4f at K = %.3f" % (K[i]*n[i], K[i]))
    print("K|beta_H|^2 at K = 1e-4, 1e3: %.6f %.6f   (1/pi = %.6f, A_s = %.6f)"
          % (K[0]*n[0], K[-1]*n[-1], 1/np.pi, a_s))


if __name__ == "__main__":
    main()
