# Inverse hyperfine spectroscopy of promethium

**Banica 2.2 and ChatGPT 6.3** (December 2026)

[Read the paper](145.pdf) (38 pages) · [LaTeX source](145.tex) · [Code and data](code145/README.md)

## What can we recover when the line labels are lost?

The 452 nm and 468 nm transitions of neutral promethium start from the same electronic level. For promethium-147 they give 16 and 18 component frequencies. Can we recover the six ground energies, up to a common shift, without knowing which transition produced each line?

When two lines end at the same upper level, subtracting their frequencies cancels its energy. [Theorems A and B](145.pdf#page=2) explain how these differences determine the possible sequences of ground spacings and how many lines can be lost. Under a separation assumption, the magnetic dipole and electric quadrupole law gives uniqueness even when some spacings repeat.

## A check on the Mainz measurements

We compare the two [published fits for each of five isotopes](145.pdf#page=24) from the [Mainz experiment](https://doi.org/10.1140/epja/s10050-020-00061-8). We ask how far the fitted component frequencies must move to give a common ground ladder.

Only [promethium-144](145.pdf#page=27) admits a closer match after relabeling. With the dipole and quadrupole law on all three ladders, the minimum falls from 24.5 to about 22.94 MHz. Transferring the 452 nm quadrupole ratio from promethium-147 restores the original minimum. Transferring only the 468 nm ratio leaves a minimum of about 23.67 MHz.

These distances compare fitted central values. We also [measure separations on the published plots](145.pdf#page=32). The [Voigt profile calculations](145.pdf#page=33) use synthetic signals. The archive contains no raw laser scans.

## Reproducing the calculations

Use Python 3.9 or later with assertions enabled. From the repository root, the following commands reproduce the five-isotope comparison, the quadrupole constraints and the measurements on the published plots.

```sh
python3 -m pip install numpy sympy
cd code145
python3 repair.py
python3 law144.py
python3 transfer.py
python3 polygons.py
python3 fitcheck.py
python3 figure5.py
```

The [full instructions](code145/README.md) include all 19 checks, the source of the [figure coordinates](code145/figure5.csv) and the C++17 command for verifying the [sharp stability radius](145.pdf#page=21) for the whole ground ladder.

To rebuild the paper, run `pdflatex 145.tex` from the repository root until the contents and references settle. All figures are embedded in the source.

