# Incompressibility without chaos: temporal rank and information-sharing cost in bounded quasiperiodic orbit families

*An application to families of quasiperiodic orbits in the full spatial Newtonian three-body problem*

**Liqun Gao**  
Doctoral student, School of Computer and Information Technology  
Shanxi University, Taiyuan, China  
[aliqungao@126.com](mailto:aliqungao@126.com)

[English manuscript (PDF)](main.pdf) · [Zenodo record](https://zenodo.org/records/25338419) · [LaTeX source](main.tex) · [Six figures with captions (PDF)](plates.pdf) · [Figure data and methods](artwork/README.md)

![Phase drift on similar orbits, differential tidal acceleration, and the optimum two-curve RMS error for a separate cosine family](artwork/svg/fig1_mechanism.svg)

A single quasiperiodic orbit has finitely many fundamental frequencies. Can a fixed number of time curves represent the joint response of a whole family over arbitrarily long observation windows? We show that, at sufficiently small fixed tolerance, this number grows linearly with the window length for two observables in the full spatial Newtonian three-body problem. The result applies to positive-volume quasiperiodic families confined to a common collision-free compact set. The manuscript also quantifies the cost of sharing frequency indices across observation intervals.

## Build the manuscript

Run the following commands from this directory with a current XeLaTeX installation. In an online LaTeX editor, choose XeLaTeX and set `main.tex` as the main document.

```sh
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
```

The two passes resolve the equation and figure references. The bibliography in `sections/references.tex` is self-contained. All six vector figures are included, so the manuscript build requires neither Python nor a separate bibliography program. The document uses the standard article class, AMS mathematics, graphicx, xcolor and fontspec.

## Contents

- `main.tex` and `sections/` contain the article, the acknowledgments, Appendices A–F and the author–year references.
- `figures/` contains the vector PDFs used in the paper.
- `plates.tex` and `plates.pdf` collect the six figures by topic. Use `xelatex plates.tex` to rebuild the plates.
- `artwork/` contains editable TikZ sources, CSV tables, SVG files, 600 dpi PNG files and scripts to generate and check the figures.

## Reproduce the numerical checks

Run `python artwork/verify.py` with NumPy installed. The script checks the data for the cost and tide plots, the two cosine examples and the quartic oscillator. In particular, it recomputes the best two-curve error in Figure 1(c) from the double-centered cosine family using an independent weighted singular value decomposition. See [Methods and data](artwork/README.md) for all numerical settings and the commands to regenerate the figures.

## Citation

Gao, Liqun (2026). *Incompressibility without chaos: temporal rank and information-sharing cost in bounded quasiperiodic orbit families — An application to families of quasiperiodic orbits in the full spatial Newtonian three-body problem*. Preprint, version R4.2. Zenodo. [https://doi.org/10.5281/zenodo.25338419](https://doi.org/10.5281/zenodo.25338419)

This English edition was checked against the Chinese manuscript R3.2. The two orbital sketches in Figure 1 illustrate Newtonian scaling and tidal coupling. The error curve in panel (c) is calculated for the cosine family in Appendix F.2. All six figures are supplied individually in PDF, SVG, PNG and TikZ formats.

## Acknowledgments

The author thanks GPT-6.3 Astra for assistance with mathematical review and Codex for assistance with translation, editing, numerical checks, vector graphics and LaTeX typesetting. The author is responsible for the mathematical claims, interpretation and final text.

## License

© 2026 Liqun Gao. The original paper, figures, data, documentation and scripts are available under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). You may share and adapt these materials for noncommercial purposes with attribution, a license link and an indication of changes. Commercial reuse is outside this license. See [LICENSE](LICENSE) for the scope and third-party exclusions.
