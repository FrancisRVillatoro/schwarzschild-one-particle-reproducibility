"""Figure 1 of the article: schematic Penrose diagram of the Schwarzschild exterior and
black-hole interior with the elements of the two calculations.  Writes setting.pdf.

Compactified Kruskal coordinates p = arctan V, q = arctan U, with
X = 2 (p - q)/pi and Y = 2 (p + q)/pi.  The singularity U V = 1 is the line Y = 1.
"""
import numpy as np
from figstyle import setup, save, BLUE, ORANGE, INK, GREY


def xy(p, q):
    return 2*(p - q)/np.pi, 2*(p + q)/np.pi


def main():
    plt = setup()
    fig, ax = plt.subplots(figsize=(4.9, 3.55))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set(xlim=(-1.22, 2.24), ylim=(-1.2, 1.31))
    h = np.pi/2

    # incoming packet: band of constant V (constant p), reflected band of constant U
    p1, p2 = 0.56*h, 0.70*h
    c_barrier = -0.5*np.exp(1.5)                       # U V on r = 3M
    qb = lambda p: np.arctan(c_barrier/np.tan(p))
    band = np.array([xy(p1, -h), xy(p2, -h), xy(p2, h - p2), xy(p1, h - p1)])
    ax.fill(band[:, 0], band[:, 1], color=BLUE, alpha=0.22, lw=0)
    refl = np.array([xy(p1, qb(p1)), xy(p2, qb(p2)), xy(h, qb(p2)), xy(h, qb(p1))])
    ax.fill(refl[:, 0], refl[:, 1], color=BLUE, alpha=0.10, lw=0)
    pm = 0.5*(p1 + p2)
    arrow = dict(arrowstyle="-|>", color=BLUE, lw=1.1, mutation_scale=9, shrinkA=0, shrinkB=0)
    ax.annotate("", xy=xy(pm, -0.47*h), xytext=xy(pm, -0.93*h), arrowprops=arrow)
    qm = 0.5*(qb(p1) + qb(p2))
    ax.annotate("", xy=xy(0.95*h, qm), xytext=xy(0.72*h, qm), arrowprops=dict(arrow, lw=0.9, alpha=0.75))

    # causal structure
    ax.plot([1, 0, -1], [-1, 0, 1], color=INK, lw=0.9)                  # past horizon V = 0
    ax.plot([0, 1], [0, 1], color=INK, lw=0.9)                           # future horizon U = 0
    ax.plot([1, 2, 1], [-1, 0, 1], color=INK, lw=0.9)                    # null infinity
    s = np.linspace(-1, 1, 1201)
    ax.plot(s, 1 + 0.022*np.sin(2*np.pi*23*(s + 1)/2), color=INK, lw=0.9)  # singularity

    # a regular slice r = r0 and the cylinder supporting the Cauchy data
    c0 = 0.42
    p = np.linspace(1e-4, h - 1e-4, 600)
    X, Y = xy(p, np.arctan(c0/np.tan(p)))
    ax.plot(X, Y, color=GREY, lw=0.7, ls=(0, (4, 2.5)))
    sel = (X > -0.58) & (X < -0.24)
    ax.plot(X[sel], Y[sel], color=INK, lw=2.6, solid_capstyle="butt")

    # radial timelike geodesic (schematic) ending on the singularity
    P = np.array([[0.74, -0.34], [0.70, 0.12], [0.44, 0.58], [0.27, 1.0]])
    u = np.linspace(0, 1, 200)[:, None]
    curve = (1-u)**3*P[0] + 3*(1-u)**2*u*P[1] + 3*(1-u)*u**2*P[2] + u**3*P[3]
    ax.plot(curve[:, 0], curve[:, 1], color=ORANGE, lw=1.4)
    ax.annotate("", xy=curve[120], xytext=curve[112],
                arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.2, mutation_scale=9))
    ax.plot(*P[3], "o", ms=4.2, color=ORANGE, mec="white", mew=0.7, zorder=6)

    t = dict(ha="center", va="center", fontsize=10)
    ax.text(1.60, -0.58, r"$\mathcal{I}^-$", **t)
    ax.text(1.60, 0.58, r"$\mathcal{I}^+$", **t)
    ax.text(0.37, -0.52, r"$\mathcal{H}^-$", **t)
    ax.text(0.25, 0.40, r"$\mathcal{H}^+$", **t)
    ax.text(2.08, 0.0, r"$i^0$", **t)
    ax.text(1.06, 1.09, r"$i^+$", **t)
    ax.text(1.0, -1.09, r"$i^-$", **t)
    ax.text(-0.52, 1.12, r"$r=0$", **t)
    ax.text(-0.02, 0.64, r"$r=r_0$", **t)
    ax.text(-0.42, 0.67, r"$I\times S^2$", **t)
    ax.text(0.27, 1.13, r"$(t_*,\vartheta_*)$", **t)
    ax.text(1.62, -0.16, r"$F$", color=INK, **t)
    xm, ym = xy(pm + 0.012*h, 0.085*h)
    ax.text(xm, ym, r"$\tau^{\rm in}F$", color=INK, fontsize=9, ha="center", va="center", rotation=-45)
    ax.text(1.35, 0.20, "reflected", fontsize=8.5, ha="center", va="center", rotation=45, color=INK)
    ax.text(0.71, -0.42, "geodesic", fontsize=8.5, ha="center", va="center", color=INK)
    ax.text(1.02, -0.70, "exterior", fontsize=8.5, ha="center", va="center", style="italic", color=GREY)
    ax.text(-0.14, 0.33, "interior", fontsize=8.5, ha="center", va="center", style="italic", color=GREY)
    save(fig, "setting.pdf")


if __name__ == "__main__":
    main()
