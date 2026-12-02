# New putative global minima for modified-Dzugutov, Z1 and Z2 clusters

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24760234.svg)](https://doi.org/10.5281/zenodo.24760234)

Thanh Van Nguyen, Tsinghua Shenzhen International Graduate School, Tsinghua University
(rwc26@mails.tsinghua.edu.cn), with AI assistance (Claude, Anthropic).

Version 1.0, 3 December 2026. Licence: CC-BY-4.0 (https://creativecommons.org/licenses/by/4.0/).

This dataset gives the coordinates of 64 atomic clusters whose energies are lower than the
putative global minima listed in the Cambridge Cluster Database (CCD) and lower than every other value
we know of: 42 modified-Dzugutov, 5 Z1 and 17 Z2 clusters. 60 of these sizes
have not been improved before; 4 improve on earlier community reports (see "Credit and overlap").
They are putative global minima: nothing is proved about global optimality.

## Files

| File | Content |
|---|---|
| `xyz/<potential>_<N>.xyz` | one structure per size; comment line holds potential, N, E, E_CCD, dE and point group |
| `minima.csv` | the 64 structures: system, N, class, E_CCD, E_ours, dE, point group, earlier report and its energy, xyz file |
| `overlap.csv` | all 81 sizes improved by us or by an earlier report, with the class of each (a-e, below) |
| `verify_minima.py` | stand-alone check, needs only Python 3 and numpy |
| `README.md` | this file |

The xyz files use the dummy element symbol `X` and give coordinates as round-trip double-precision
numbers. Energies and distances are in the reduced units of the CCD tables.

## Potentials

Modified Dzugutov (Doye and Wales, Phys. Rev. Lett. 86, 5719 (2001)):

    V(r) = A (r^-m - B) exp(c/(r-a)) H(a-r) + B exp(d/(r-b)) H(b-r)
    A = 3.00, m = 4, c = 0.52, a = 1.65, B = 2.109, d = 0.55, b = 1.94      (H = Heaviside step)

Z1 and Z2 (Doye, Wales, Zetterling and Dzugutov, J. Chem. Phys. 118, 2792 (2003)):

    V(r) = a exp(alpha r) cos(2 kF r) / r^3 + b (sigma/r)^n + V0     for r < rc, 0 otherwise
    Z1: a = 1.58, alpha = -0.22, kF = 4.120, b = 4.2e8, sigma = 0.331, n = 18
    Z2: a = 1.04, alpha =  0.33, kF = 4.139, b = 4.2e6, sigma = 0.348, n = 14.5

rc is the third minimum of the unshifted potential (V'(rc) = 0) and V0 = -V_unshifted(rc):
Z1 rc = 2.6490855913, V0 = 0.0468263241; Z2 rc = 2.6448778412, V0 = 0.1339154254.
For Z2, Table I of the 2003 paper prints b = 4.2e7; b = 4.2e6 is the value in the Wales group's GMIN
source (`Zetterling.f`) and reproduces the CCD energies. This was reported publicly in GitHub PR #375
(below) before our work; it is not our finding.

## Verification criteria

Each structure was found by basin hopping with growth and etching seeds (C code) and then re-checked with
a separate numpy implementation of the potentials:

1. the energy is recomputed from the coordinates;
2. Newton refinement with the analytic Hessian brings the largest gradient component below 1e-11
   (worst case over all structures: 9e-12);
3. the Hessian has exactly six eigenvalues of magnitude below 1e-6 (translations and rotations) and no
   negative eigenvalue (smallest non-zero eigenvalue over all structures: 0.26);
4. the analytic gradient agrees with central finite differences (largest difference 6e-08);
5. the cluster is connected within the potential cutoff;
6. the energy is below the CCD value by more than 2e-6.

`verify_minima.py` repeats checks 1 and 6 and reports the largest gradient component and the gradient
norm for every file; `--hessian` adds a finite-difference Hessian and counts zero and negative
eigenvalues. Run `python3 verify_minima.py` (or `python3 verify_minima.py --hessian`).

## Credit and overlap

- **Cambridge Cluster Database** (D. J. Wales and co-workers; tables by J. P. K. Doye):
  modified-Dzugutov table dated 19/12/2000, Z1/Z2 table 2002. The E_CCD column is the listed table energy.
  Five CCD coordinate files (Z1 N = 13, 25, 33, 37 and Z2 N = 25) do not reproduce their listed energies;
  this was reported before our work in PR #375 (and, for the four Z1 files, by Olivier).
- **GitHub PR #375**, elder-plinius/V3R1T4S, opened 18 October 2026 by Zerbytheboss (GitHub user
  HindsightWise): 20 lower structures (modified Dzugutov N = 74, 134, 177, 241; Z1 N = 38, 42, 44, 54, 65,
  67, 68, 74, 75, 76; Z2 N = 35, 43, 56, 59, 69, 80). https://github.com/elder-plinius/V3R1T4S/pull/375
- **A. Olivier**, Zenodo, 29 October 2026, doi:10.5281/zenodo.23775350: 6 lower structures (modified
  Dzugutov N = 74, 134, 177, 186; Z1 N = 54, 68).

We re-evaluated all 26 structure files of these two reports with our code. Each size is in one class
(energies compared to 1e-6):

| Class | Meaning | Sizes |
|---|---|---|
| a | ours, lowest known, not reported before | mDz N = 33, 35, 45, 52, 63, 64, 65, 66, 67, 79, 80, 81, 82, 83, 84, 87, 97, 98, 99, 100, 103, 113, 114, 132, 133, 135, 136, 137, 142, 147, 169, 204, 205, 206, 208, 222, 223, 242, 244; Z1 N = 47, 56, 57, 62, 63; Z2 N = 40, 45, 47, 48, 49, 53, 63, 64, 66, 67, 68, 72, 73, 74, 76, 79 |
| b | ours, lower than an earlier report | mDz N = 134, 186, 241; Z2 N = 59 |
| c | equal to an earlier report: their priority, not in this dataset | mDz N = 74, 177; Z1 N = 38, 42, 44, 54, 67, 68, 74, 75, 76; Z2 N = 35 |
| d | an earlier report is lower than ours: not in this dataset | Z2 N = 56, 69, 80 |
| e | improved only by an earlier report; we did not reach it | Z1 N = 65; Z2 N = 43 |

Only classes a and b are included as xyz files. The idea of starting Z1/Z2 runs from the structures of
another potential, used in our final runs, is taken from PR #375. With it we reached the PR's Z1 N = 38, 42
and 44 structures (class c above) and our class-a Z1 N = 47 structure.

## How to cite

Thanh Van Nguyen, "New putative global minima for modified-Dzugutov, Z1 and Z2 clusters" (dataset),
version 1.0, 3 December 2026. Zenodo, doi:10.5281/zenodo.24760235 (this version); doi:10.5281/zenodo.24760234 (all versions).
Source: https://github.com/Thanh-Van-2001/cluster-minima-2026
