# Paper II: scripts of the revised NPB version (18 December 2026)

Companion to **Terminal scalar states, Hadamard obstruction and local stress in
the Schwarzschild interior**, Francisco R. Villatoro, revised version submitted
to Nuclear Physics B.

These scripts generate Figures 1 to 3 of the revised article and check its new
numerical statements, namely the infrared limit of the massless s-wave
occupation, Eq. (6.12), the example of two packets with the same incident and
transmitted spectra, Eqs. (8.18) to (8.20), and the phase between the two
interior time variables, Eq. (C.1). Equation, figure and table numbers refer to
the revised article. The scripts are self-contained and use none of the other
folders of this repository. The supplementary notes of the article give the
conventions and the recorded results. All calculations use units 2M = 1.

## Contents

| File | Purpose |
|---|---|
| `swave_series.py` | Massless s wave. Connects the horizon-Jost solution to the singularity by Frobenius series about r = 1 and r = 0, matched at r = 1/2, with no ODE integrator. Returns the connection coefficients and the endpoint-Hankel coefficients. Run directly, it prints the infrared limit of Eq. (6.12) and the upper panel of Table 1. |
| `check_infrared.py` | Independent check of Eq. (6.12) by integration of a scaled first-order system at two endpoint and tolerance settings. Prints JSON. |
| `two_band.py` | Two-band example of Section 8.4. Exterior transmission amplitude and interior logarithmic coefficient at three resolutions, and a second radial formulation. Prints JSON. Conventions and recurrences are in `two_band_notes.md`. |
| `two_band_series_check.py` | Independent evaluation of the same example. Interior coefficient from the series of `swave_series.py`, exterior problem integrated in the tortoise coordinate. |
| `check_jost_phase.py` | Phase difference of Eq. (C.1) by quadrature, compared with its law at large K. |
| `figure_setting.py` | Figure 1 (`setting.pdf`), schematic Penrose diagram. |
| `figure_swave.py` | Figure 2 (`swave_occupation.pdf`, `swave_ratio.pdf`). |
| `figure_two_band.py` | Figure 3 (`two_band_spectra.pdf`, `two_band_coefficient.pdf`). |
| `figstyle.py` | Common style of the figures. |

## Reproduction

Run the scripts from this folder with Python 3 and the packages of
`requirements.txt`, which adds Matplotlib to the dependencies of the repository.

```bash
cd reproducibility/paper_II/npb_r1_20261218
python3 -m pip install -r requirements.txt
python3 swave_series.py
python3 check_infrared.py
python3 two_band.py
python3 two_band_series_check.py
python3 check_jost_phase.py
python3 figure_setting.py
python3 figure_swave.py
python3 figure_two_band.py
```

Each figure script writes one PDF file per panel in the working directory. The
other scripts print their results, and `check_infrared.py` and `two_band.py`
print them as JSON. No output is stored in the repository, because the scripts
regenerate it. Platform differences may change the last printed digits.

The integrations of `check_infrared.py` and `two_band.py` were recorded with
Python 3.12, NumPy 2.3 and SciPy 1.17. The series, the independent evaluation
of the two-band example and the figures were produced with Python 3.13,
NumPy 2.5, SciPy 1.18, Matplotlib 3.11 and mpmath 1.3.

## Reference values

| Quantity | Value | Script |
|---|---|---|
| K\|β_H\|² at K = 10⁻⁶ | 0.318309386194 (1/π − K/2 = 0.318309386184) | `swave_series.py`, `check_infrared.py` |
| K\|β_H\|² at K = 2, 8, 32, 128 | 0.306176, 0.356089, 0.385566, 0.401401 | `swave_series.py` |
| minimum of K\|β_H\|² | 0.2417 at K ≈ 0.352 | function `endpoint_hankel` of `swave_series.py` |
| d = B₁/B₂ at t\* = 0 | 0.26529067 − 0.29740136 i | `two_band.py`, `two_band_series_check.py` |
| P_H | 0.74942277 | both |
| C₊(0) | 5.267943 × 10⁻⁴ | both |
| δ₁(10⁴) | 0.154904 (asymptotic law 0.154970) | `check_jost_phase.py` |

`figure_swave.py` also prints the minimum of K|β_H|² on its grid of 85 wave
numbers. The zero of C₋ at t\* = 0 is exact for the analytic ratio d.
`two_band.py` holds d fixed at a rounded value, so its printed C₋(0) is a
cancellation residual of order 10⁻²³.
