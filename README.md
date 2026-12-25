# The radial Merle-Raphaël Spectral Property holds exactly up to dimension 12

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-25.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25619369.svg)](https://doi.org/10.5281/zenodo.25619369)

The Spectral Property is the numerical hypothesis in the Merle-Raphaël proof of the log-log blow-up law for the mass-critical nonlinear Schrödinger equation. The paper decides in which dimensions it is true.

## Main results

- For radial functions the Spectral Property holds if and only if $2\le d\le12$, among all $d\ge2$.
- For all functions it holds if and only if $2\le d\le10$, among all $d\ge2$. This threshold was first proved in an anonymous preprint of 23 December 2026, <https://doi.org/10.5281/zenodo.25575538>. The proof here is independent and uses a different method.

The exact form of the property, and what is cited and not proved here, is stated in the paper. Failure of the property ends this route to the log-log law in the dimension concerned. It does not disprove the law.

## Contents

- `merle-raphael-nls-dimension-cutoff.pdf` and `paper.md`: the paper.
- `intro/`: a plain-language companion introduction.
- `figures/`: the figures and the scripts that draw them.
- `code/`: the certificate programs in C99, double-precision interval arithmetic with directed rounding.
- `results/`: their output, with checksums.
- `PROVENANCE.md`: how the work was done.

## Verification

On x86-64 Linux with gcc (and Python 3 with numpy, scipy and matplotlib for the figures):

```
bash code/run_all.sh build
diff -r build/O2 results/cases
bash code/sabotage.sh build
```

The first command builds the programs at `-O0` and `-O2`, runs all 158 cases and prints `O0 == O2: 158 outputs` followed by two SHA-256 digest lines for `-O0` and `-O2`. The second prints nothing. The third runs damaged copies of the programs and false statements, and prints 18 lines that begin with `caught`.

## Licenses

The paper, introduction and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
