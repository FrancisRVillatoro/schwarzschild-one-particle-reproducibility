# Phase dependence of the stress of a transmitted scalar packet

Run the following command in this directory with Python, NumPy and SciPy.

    python two_band.py > run.json

The reference run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. In
the JSON, a complex number is stored as its real and imaginary parts. All
calculations use double precision. The checks are numerical diagnostics.
Their tolerances and printed digits carry no rigorous error bounds.

## Incoming data

Set $2M=1$, $t_*=0$, $l=m=0$ and $Y_{00}=1/\sqrt{4\pi}$. For
$(c_j,h_j)=(0.30,0.10),(0.85,0.15)$ take $u_j=(\omega-c_j)/h_j$ and
$b_j=\exp[-1/(1-u_j^2)]$ for $|u_j|<1$, extended by zero. Write

$$
B_j=Y_{00}\int b_j \tau^{\rm in}_{\omega 0}\mathfrak B_{\omega0}\,d\omega,
\qquad F_\theta=(b_1+e^{i\theta}d b_2)/N,
\qquad N^2=\int(b_1^2+|d|^2 b_2^2)\,d\omega.
$$

The exact choice $d=B_1/B_2$ gives $C_\theta=3|\mathcal B_*|^2/2=
6|B_1/N|^2\cos^2(\theta/2)$. The disjoint supports make both the
incoming spectrum and the transmitted fraction independent of $\theta$.
The script fixes $d=0.26529067363-0.29740135500i$, rounded from a pilot
integration. It uses this same value for every resolution. Each reported
ratio $B_1/B_2$ is a diagnostic only. The residual at $\theta=\pi$ depends
on rounding and integration errors. Exact cancellation holds for the
analytic ratio. The code also gives the endpoint time derivative of the
destructive combination by inserting $-i\omega$ in the integrals.

## Normalization and radial evolution

Use $x=r_*=r+\ln|r-1|$ on both sides of the horizon. For the massless
$s$ wave the reduced solution satisfies

$$
\psi_{xx}+[\omega^2-(r-1)/r^4]\psi=0 .
$$

Write the ingoing wave as $\psi=e^{-i\omega x}h$. Then
$r^2(r-1)h''+(r-2i\omega r^3)h'-h=0$, with primes denoting $r$
derivatives. The horizon solution has $h(1)=1$. Set $\lambda=2i\omega$.
For its Taylor series in $r-1$, take $c_0=1$, $c_j=0$ for $j<0$ and

$$
(n+1)(n+1-\lambda)c_{n+1}
= [1-n(2n-1-3\lambda)]c_n
 -(n-1)(n-2-3\lambda)c_{n-1}+\lambda(n-2)c_{n-2}.
$$

Start the exterior and interior integrations at $1+\delta$ and
$1-\delta$ with this same analytic factor and the indicated phase.

In the exterior integrate $(\psi,\psi_x)$ to $R$ and resolve both data
against the incoming solution and its conjugate. For the incoming solution
at infinity use $h\sim\sum a_n r^{-n}$, $a_0=1$, $a_1=0$ and

$$
\lambda(n+1)a_{n+1}=n^2a_{n-1}-n(n+1)a_n,\qquad n\ge1.
$$

If the coefficients are $A_{\rm in},A_{\rm out}$, the physical
transmission and reflection amplitudes are $1/A_{\rm in}$ and
$A_{\rm out}/A_{\rm in}$. The code checks flux conservation.

Inside, set $q=\psi/r$, $p=r(1-r)q_r$, $z=\ln[r/(1-r)]$ and integrate
$q_z=p$, $p_z=-\omega^2r^4 q$. The conserved normalization is
$\operatorname{Im}(\bar q p)=\omega$. Since $q=O(1+|\ln r|)$,
$p(r)-p(0)=O(r^4[1+|\ln r|])$. Thus the endpoint coefficient in
the paper's field normalization is evaluated as
$\mathfrak B_{\omega0}=\sqrt{2/3}\,p(0)/\sqrt{4\pi\omega}$ using
$p(r_{\min})$. The code retains the complex transmission amplitude
inside each frequency integral.

## Convergence and cross-check

The three runs use Gauss–Legendre quadrature on each band and DOP853
for both radial problems. The absolute tolerance equals 0.01 times the
relative tolerance. Orders are the highest powers retained.

| Nodes per band | $\delta$ | Horizon order | $R$ | Far order | $r_{\min}$ | Relative tolerance |
|---:|---:|---:|---:|---:|---:|---:|
| 48 | 0.02 | 10 | 64 | 10 | $10^{-4}$ | $2\times10^{-11}$ |
| 96 | 0.01 | 12 | 100 | 16 | $10^{-5}$ | $10^{-12}$ |
| 144 | 0.005 | 16 | 150 | 20 | $10^{-6}$ | $8\times10^{-14}$ |

The finest run gives $P_H\simeq0.7494227722$,
$C_0\simeq5.267942576\times10^{-4}$ and
$C_{\pi/2}\simeq2.633971288\times10^{-4}$. The three numerical values of
$C_\pi$ are all below $10^{-23}$. The last quantity is a cancellation
diagnostic. It has no significance as a measured nonzero coefficient.

A separate radial formulation evolves $U=e^{i\omega x}\psi/r$ directly.
It obeys

$$
r(r-1)U''+(2r-1-2i\omega r^2)U'-2i\omega rU=0.
$$

The code uses linear horizon data from $U(1)=1$,
$U'(1)=2i\omega/(1-2i\omega)$ at offsets $\pm10^{-8}$.
At large $R$ the incoming plane-wave projection has leading correction
$1+1/(4i\omega R^2)$, with residual of order $R^{-3}$ at fixed
frequency. The second method retains only this correction. The maximum
complex transmission discrepancy over seven frequencies decreases from
$2.88\times10^{-6}$ at $R=100$ to $5.71\times10^{-9}$ at $R=800$.
The maximum difference in the two interior coefficients at
$r_{\min}=10^{-6}$ is below $2\times10^{-14}$. Both methods use DOP853.
This check probes radial variables, matching and phase conventions.
