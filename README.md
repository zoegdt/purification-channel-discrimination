# Purification enables an unbounded query separation in sequential quantum channel discrimination

MATLAB code for the numerical figures in the Supplemental Material to *Purification Enables an Unbounded Query Separation in Sequential Quantum Channel Discrimination* by Zoe García del Toro, Marco Túlio Quintino, and Jessica Bavaresco. [Read the paper on arXiv](https://arxiv.org/abs/2609.40218).

| Figure | Quantity | Manuscript PDF |
| --- | --- | --- |
| S5 | Optimal two-query discrimination probability for parallel bare, sequential bare, and sequential averaged-purification access. The inset magnifies the same three curves. | [Comparison](figures/S5-comparison.pdf) |
| S6 | Sequential averaged-purification primal lower bound and sequential bare-channel dual upper bound. | [Bounds](figures/S6-bounds.pdf) |
| S7 | Difference between the two numerical bounds in S6 and its analytical lower bound, $(7-3\sqrt{5})t/6$. | [Gap](figures/S7-gap.pdf) |

## Reproduce the figures

Use MATLAB with [QETLAB](https://github.com/nathanieljohnston/QETLAB), [YALMIP](https://github.com/yalmip/YALMIP), and the [SCS MATLAB interface](https://www.cvxgrp.org/scs/install/matlab.html) on the MATLAB path. SCS needs a working MATLAB MEX installation. The code was checked with MATLAB R2024b and QETLAB 0.9.

From the repository directory, run

```matlab
make_figures
```

This solves all 50 points and writes three vector PDFs into `output/`. The PDFs in `figures/` are the exports used in the manuscript. For a single parameter value, run `R = solve_points(25)`. To solve once and redraw the figures later in the same session, run

```matlab
R = solve_points();
plot_figures(R, 'output')
```

## Calculation

The two equally likely channels have unnormalized Choi operators $C_\pm(t)=I/2\pm tH$, with $H=X\otimes Z-Y\otimes Y-I\otimes X$. The code uses $t_j=j/(102\sqrt{5})$, $j=1,\ldots,50$, and environment dimension four. The two-copy averaged purification pairs the symmetric and antisymmetric input-output sectors with the corresponding normalized environment sectors. The SDP input order is $I_1 O_1 E_1 I_2 O_2 E_2$ for purified access.

The implementation retains the channel construction, tester constraints and SCS settings of the original two-copy computations. The primal solver uses absolute and relative tolerances of `1e-7`, and the bare dual solver uses `1e-9`. The code checks dual slack and normalization residuals against `1e-7`. S7 uses the purified tester score minus the bare dual value. Agreement with the analytical curve is numerical. The paper gives the proof of the lower bound.

The projection routines in `private/` are adapted from Marco Túlio Quintino’s MATLAB implementations. Partial traces and subsystem permutations use QETLAB.
