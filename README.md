# Minimum spectral radius at nonintegral ratios of order to excess

Zenodo: [10.5281/zenodo.25404271](https://doi.org/10.5281/zenodo.25404271)

Yitzchak Shmalo

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [List of figures](main.pdf#page=34) · [Table of notation](main.pdf#page=35)

Among connected graphs with n vertices and n + s edges, which has the smallest adjacency spectral radius? Assume s > 0, n > 2s and s does not divide n. A two-row matrix gives a lower bound, exact at nine values of n/s modulo three, including every half-integer. When the longer of two path lengths is rare, a bound using distance from these paths is stronger and exact at infinitely many further ratios. We determine all minimizers in the exact cases. At other fixed ratios the gap stays positive as the order grows. We give matching estimates for the gap as a ratio approaches an exact case from either side, and a two-term expansion of the minimum when long paths are rare.

## Reproducing the figures

From the repository directory run

```sh
python3 -B verify.py
```

The programs need Python 3.9 or later and its standard library. They read no external data and need no network connection. Two checks use a pseudorandom generator with a fixed seed. The seed is 31698 in `ratio_frontier.py` and 20261218 in `ratio_both_sides.py`. Leave assertions enabled. The check takes about 29 seconds on one Apple M6 core with Python 3.9.6. It prints nine lines beginning with `PASS`, followed by a comparison of the tables and plotted values. Each program can also be run separately, for instance `python3 -B ratio_test_layers.py`.

Figures 1–18 are vector drawings in [main.tex](main.tex). The verifier checks the order of all twenty figures. For Figures 2, 7 and 12 it reads edges and vertices from the source and checks their incidence counts.

* [Pages 2–4](main.pdf#page=2) work through the 31-vertex graph, the passage from a graph to its kernel, three colorings and the exact fractions.
* [Pages 5–11](main.pdf#page=5) show interpolation along a path, which class supplies the crossings, two cycle constructions, rounding and the last two levels.
* [Pages 13–24](main.pdf#page=13) show how often a difference enters a sum, why an average can be impossible at a vertex, how to balance leaves and how to count crossings of a cut.
* [Pages 26–30](main.pdf#page=26) show a block, how to move an open end, disjoint routes and the effect of moving one subdivision vertex.

Figures 19 and 20 use data computed by [ratio_figures.py](ratio_figures.py). Run that program to print the two comma-separated tables in sequence, with their headers. The verifier recomputes both tables and checks the corresponding vector coordinates in the source.

| Figure | Data | How to read it |
| --- | --- | --- |
| [19](main.pdf#page=30) | [limits.csv](limits.csv) | For a = 1 and ζ = 2/5, the left panel shows the scaled gain at depths 2 through 16. The right panel shows the distance below √2/28 at depths 10 through 16. The table also gives depths 24, 32 and 48. |
| [20](main.pdf#page=31) | [gaps.csv](gaps.csv) | For each s from 4 through 40, divide the two interval endpoints by one million. They enclose s² times the difference between the tested graph's spectral radius and the bound from levels. A filled dot gives their midpoint. Open circles at s = 5, 7, 11, 15, 23 and 31 mark the exact cases from the proof. |

For example, the largest value among these 37 tested graphs lies between 0.009418 and 0.009429 at s = 20. This comparison concerns the particular graphs in Figure 20. Determining the minimum over all graphs is a separate question.

## Checks in the paper

| Program | What it checks |
| --- | --- |
| [ratio_gap_check.py](ratio_gap_check.py) | The two-row inequalities at 3,258 parameter choices, with 54 exact cases. |
| [ratio_layers.py](ratio_layers.py) | The backwards recurrence in 924 models through depth 64. |
| [ratio_test_layers.py](ratio_test_layers.py) | Rational brackets for 144 graphs by two methods and a strict increase for 72 changed graphs. |
| [ratio_scale.py](ratio_scale.py) | The scaled displacement in 1,395 finite cases and 155 limits, with 324 right slopes. |
| [ratio_rare_paths.py](ratio_rare_paths.py) | Elimination from the leaves for 432 choices of parameters, including the approach to √2/28. |
| [ratio_balanced.py](ratio_balanced.py) | The balanced construction in 876 cases, including 800 with unequal tree orders. |
| [ratio_frontier.py](ratio_frontier.py) | The exceptional rows, block exits and 24 forests used in the estimates near exact ratios. |
| [ratio_both_sides.py](ratio_both_sides.py) | The two approaches to exact ratios on 24 kernels, with 18 incompatible reference kernels as controls. |

The mathematical proofs do not depend on these computations. To typeset the paper with a populated Tectonic cache, run `tectonic -C --untrusted main.tex` in a working copy. All drawings and the bibliography are in the source. The [notation record](main.notation.json) refers to the source and PDF in this release. A local rebuild can have a different PDF checksum.

## Version 1.0

The PDF has 39 pages. Its final five pages list 133 entries, with a section link and a separate definition link for each entry.

| File | SHA-256 |
| --- | --- |
| main.pdf | `8b6bd70be9ae7e8a4a624cee24c5652f66cc8282c46161583edf4398f53a6b29` |
| main.tex | `c2d082fdb866c9e38797ad30cfb228507eb064e982d66a8155919eff984cf4e8` |
