# Inverse hyperfine spectroscopy of promethium

Companion programs for the paper by Banica 2.2 and ChatGPT 6.3.

## Run the checks

Use Python 3.9 or later with assertions enabled. From this directory run

```sh
python3 -m pip install numpy sympy
python3 model.py
python3 strengths.py
python3 reconstruct.py
python3 radius.py
python3 ordered.py
python3 qordered.py
g++ -std=c++17 -O3 qlaw.cpp -o qlaw
./qlaw
python3 boxes.py
python3 repair.py
python3 law144.py
python3 transfer.py
python3 polygons.py
python3 fitcheck.py
python3 decay.py
python3 figure5.py
python3 voigt.py
python3 inside.py
python3 outer.py
python3 traces.py
```

Only the angular check needs SymPy and the four profile scripts need NumPy. The enumerations are finite integer tests. No linear programming package, random seed or remote data service is required. For the whole-ladder threshold with the two-constant law, use GCC or Clang with C++17 and keep assertions enabled. You can substitute clang++ for g++. The other calculations run independently of this C++ program.

## What to check

- Sections 2–7. `model.py` generates the two nominal lists. Ranks start at 1 in decreasing order. `strengths.py` checks the Wigner symbols for the two transitions in all five isotopes. `reconstruct.py` checks the gap reconstruction, rectangles, 34 single erasures and 288 pairs of erasures with increasing ground gaps. `radius.py` uses `joint.py` and verifies the unrestricted radius 38079/980 MHz, with 232 surviving assignments.
- Section 8. `ordered.py` verifies the two boundary examples, 506 ordered assignments, 37638 assignments before the upper-law strip tests, 480 afterwards and the common seven-line identity for eight exceptions. `boxes.py` checks sharp deterministic bounds, including the sorted matching at each extremal corner.
- For the whole ground ladder modulo translation, `qordered.py` tests 3134 completions at the boundary 54719/980 MHz. The program `qlaw.cpp` uses the 196 records in `qcerts.txt` to verify the sharp threshold 8375951879/36117900 MHz under the upper law, with no upper order assumption. Run the program in this directory. The paper describes both the enumeration and the certificate format.
- Section 9. `decay.py` uses the half-lives and sample ratios from Table 1, with 365.25 days per year. `isotopes.py` holds the separate fits from Tables 2 and 3. `repair.py` checks the free distances for five isotopes and the 144Pm witness at 329/16 MHz.
- Section 10. `law144.py` checks the four remaining 144Pm assignments below 24.5 MHz, the dual identities and feasible witnesses at 19863655/895856 and 12883871/561608 MHz. `transfer.py` verifies the effect of tying the quadrupole ratios to 147Pm, including attainment for all ten lists. `polygons.py` certifies the two ratio polygons and the one-ratio minimum.
- Section 11. `figure5.py` measures separations from the published spectra using the supplied coordinates. `fitcheck.py` computes descriptive error scales under the independence approximation. The published ratio and the recomputed summary share inputs.
- Section 12. `voigt.py` checks integer enclosures on synthetic Voigt scans. At 200 MHz prior radius, 0.020 absolute intensity allowance, 10 percent weight tolerance and possible loss of the weakest 452 nm line, the five upward-rounded bounds are 90, 79, 46, 42, 29 MHz. There are also tests with initial windows up to 2000 MHz. The refinement in `outer.py` shares amplitudes across samples and subdivides the width intervals. It gives upper bounds of 56.09, 53.48, 22.63, 18.04, 12.09 MHz. The five examples in `profile_witnesses.txt` give lower bounds of 36.53, 31.78, 14.06, 11.92, 8.51 MHz. Each row gives 20 level shifts, four widths and 34 weight multipliers, all in units of 10^(-7), in the order specified by `inside.py`. This script checks all 2002 ordinates per example. The script `traces.py` prints reduced plotting coordinates for the first example, with the differences enlarged by a factor of 50. The proofs use the full grids. These calculations are conditional deterministic enclosures.

## Measurements on the published figure

Source and attribution for the table transcriptions and the derived Figure 5 coordinates are D. Studer, J. Ulrich, S. Braccini, T. S. Carzaniga, R. Dressler, K. Eberhardt, R. Heinke, U. Köster, S. Raeder and K. Wendt, [High-resolution laser resonance ionization spectroscopy of 143–147Pm](https://doi.org/10.1140/epja/s10050-020-00061-8), European Physical Journal A 56 (2020), 69. © The Authors 2020, [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). [Mainz copy](https://openscience.ub.uni-mainz.de/server/api/core/bitstreams/19f367ba-ec82-49fe-8bc0-858e4121661c/content).

The data in `figure5.csv` are upper contours derived from selected windows of a 1191 by 1582 rendering of page 7. Coordinates start at zero at the upper left. For each mass, wavelength, window number and column x the three y columns give the first row with all RGB channels less than 80, 110 or 140 respectively. If there is no such row, the half-open window's bottom coordinate is stored. The windows are in `figure5.py`. A trace can include a fitted line or error bar. The selection used the model to locate features.

With no argument `figure5.py` reproduces all separations and threshold variations from the supplied CSV. For a fresh extraction use `python3 figure5.py page7.jpg` with Pillow installed and a matching full-page raster. The raster used for the derived table had SHA-256 `db199647f9d3abf26b51feb8cbf0311e141f2e3749bade17eec122d9511e6edb`. Compression, rasterization, dimensions and cropping can affect the results. The raster itself is not included.

## Scope of the data

Sections 6–8 use a combined lower A of 619.9 MHz and lower B of −407 MHz. Section 9 retains the two separately published lower A values in every isotope. The numerical distinctions are intentional. The archive contains no raw laser scans. Pixel comparisons are approximate. All sharp statements for component lists take the specified published decimals as exact inputs.

