# Scientific figures and numerical checks

Liqun Gao · Shanxi University · aliqungao@126.com

[Figure plates](../plates.pdf) group the six figures by topic. [Vector PDFs](../figures/) can be placed directly in a paper. The [SVGs](svg/) use outlines for portable typography, the [PNGs](png/) are rendered at 600 dpi, and the [TikZ files](tikz/) retain editable labels and coordinates.

| Figure | Subject | Source | Numerical tables |
| --- | --- | --- | --- |
| 1 | Orbital phase drift, tidal acceleration and fixed-rank error | [TikZ](tikz/fig1_mechanism.tex) | [Optimal RMS error](data/rank2.csv) |
| 2 | Boundary terminals and convex hulls | [TikZ](tikz/fig2_terminals.tex) | Exact planar geometry |
| 3 | Leading coefficient in the wiring cost per term | [TikZ](tikz/fig3_cost.tex) | [Cost coefficients](data/cost.csv) |
| F1 | Leading radial component of the solar tide | [TikZ](tikz/figF1_radial_tide.tex) | [Radial factor](data/tide.csv) |
| F2 | Phase drift and orthogonal cosine snapshots | [TikZ](tikz/figF2_cosines.tex) | [Time traces](data/cosine_phase.csv), [snapshots](data/cosine_snapshots.csv) |
| F3 | An orthogonal change of coordinates and a quartic oscillator | [TikZ](tikz/figF3_quartic.tex) | [Normalized displacements](data/quartic.csv) |

## Reproduction

Use Python 3.10 or newer with NumPy, XeLaTeX with TikZ and Latin Modern, and Poppler's `pdftocairo` for PNG and SVG exports. Run the following commands from the directory that contains `plates.tex`.

```sh
python -m pip install numpy
python artwork/verify.py
python artwork/generate.py --export
xelatex plates.tex
```

The generator rewrites the tables and the corresponding TikZ sources. Edit `generate.py` for persistent changes, or work on a separate copy of an individual TikZ file. Omit `--export` to build only the data, TikZ and PDFs. Use `--source-only` to regenerate just the data and TikZ without TeX or Poppler. Each TikZ file can also be compiled directly with XeLaTeX.

## Figure 1

**Panel (a).** The two circular reference orbits have radii in the ratio 1.12. Kepler scaling gives a rate ratio of $1.12^{-3/2}$. After 1.5 periods of the smaller orbit, the angular separation is $3\pi(1-1.12^{-3/2})$, about 84.42 degrees. These circles illustrate the scaling law.

**Panel (b).** Each vector points from a binary component toward the third mass. The lengths use a common normalization and vary as the inverse square of the depicted distance. The tidal contribution to the relative acceleration is the acceleration of component 2 minus that of component 1.

**Panel (c).** The example in Appendix F.2 uses $F_t(x,y)=\cos(2\pi t(x+y))$ with uniform independent $x,y$ on $[0,1]$. Both one-sided averages are removed and the grand mean is restored. The resulting joint response $B_t$ has Gram kernel

$$
K(t,u)=\langle B_t,B_u\rangle=\frac{h(t,u)+h(t,-u)}{2},
$$

$$
h(t,u)=\cos(2\pi(t-u))\left[\operatorname{sinc}(t-u)-\operatorname{sinc}(t)\operatorname{sinc}(u)\right]^2,
\qquad \operatorname{sinc}(v)=\frac{\sin(\pi v)}{\pi v}.
$$

At zero, the sinc function takes its continuous value 1. For each positive window length $T$, the script uses a 96-point Gauss–Legendre rule for $dt/T$ on $[0,T]$. It weights the kernel matrix on both sides by the square roots of the quadrature weights. The square root of the sum of all eigenvalues except the largest two estimates $D_{2,2}$. The optimal two-dimensional space is recomputed for each window. The plotted grid runs in steps of 0.05 up to 8, with the limiting value at zero. A 144-point rule checks every tenth sample.

The independent check in `verify.py` discretizes both spatial variables directly with 40 nodes each and time with 84 nodes. It uses a weighted singular value decomposition of the double-centered responses for $T=0.5,1,2,4,8$. These values describe the cosine family of Appendix F.2. Estimating the constants for a specific three-body system requires the separate bounds discussed in Appendix E.2.

## Other figures

Figures 2 and 3 use the half-perimeters 1.5 and 3 and the coefficient $\Delta\max(1-\beta,0)$ in the asymptotic cost per term. The solar tide in Figure F1 uses the leading radial factor from equation (F4). Figure F2 uses two frequencies, 1 and 1.05, and integer snapshots at 1 and 4. For Figure F3, the normalized solution is evaluated through twelve odd Fourier harmonics of the Jacobi elliptic cosine with parameter $m=1/2$. An independent fourth-order Runge–Kutta integration checks both amplitudes in the original oscillator equation.


## License

© 2026 Liqun Gao. The original paper, figures, data, documentation and scripts are available under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). You may share and adapt these materials for noncommercial purposes with attribution, a license link and an indication of changes. Commercial reuse is outside this license. See [LICENSE](../LICENSE) for the scope and third-party exclusions.
