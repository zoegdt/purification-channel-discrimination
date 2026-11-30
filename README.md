# Purification enables an unbounded query separation in sequential quantum channel discrimination

MATLAB code for the two-query numerical figures and the three-query discrimination example in *Purification Enables an Unbounded Query Separation in Sequential Quantum Channel Discrimination* by Zoe García del Toro, Marco Túlio Quintino, and Jessica Bavaresco. [Read the paper on arXiv](https://arxiv.org/abs/2609.40218).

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

## Three-copy Choi example

From the repository directory, run

```matlab
Check_parallel_primals_3copy_C0_C1
```

The script constructs the two qubit-channel Choi operators $C_0$ and $C_1$ in input–output order. It stores their tensor cubes in `Cbare(:,:,1)` and `Cbare(:,:,2)`. For equal priors, the original discrimination functions return the tester elements and the success probability:

```matlab
[Tpar, ppar] = Nchannels_3copy_parallel_discrimination(Cbare,[din,dout]);
[Tseq, pseq] = Nchannels_3copy_sequential_discrimination(Cbare,[din,dout]);
```

Here `d = [din,dout]` gives the dimensions of **one** query. The third array index labels the hypothesis. For averaged purification the script constructs `CScal` with $d_E=3$, verifies that tracing out the three environments returns the bare Choi powers, and evaluates the pair-specific sequential tester in `ReducedSequentialScal3Primal_C0_C1.m`. Its two outcome probabilities are checked for each hypothesis. The table `primalResults` and the testers remain in the MATLAB workspace. Set `saveResults = true` before running the script to write local outputs to `output/`.

## Two-copy discrimination functions

`solve_points` constructs the bare Choi squares and their averaged purifications and calls the original `Nchannels_2copy_parallel_discrimination` and `Nchannels_2copy_sequential_discrimination` functions. Both take the same `(Ck,d)` arguments and return `[T,psucc]`. The per-query dimensions are `[2 2]` for bare access and `[2 8]` for purified access, where the output includes a four-dimensional environment. To also evaluate parallel access to the averaged purification at the same grid point, run

```matlab
[R, parallelPurified] = solve_points(25);
```

The separate parallel and sequential discrimination functions for two and three copies are the versions supplied by Jessica Bavaresco for these calculations.

## Two-copy calculation

The two equally likely channels have unnormalized Choi operators $C_\pm(t)=I/2\pm tH$, with $H=X\otimes Z-Y\otimes Y-I\otimes X$. The code uses $t_j=j/(102\sqrt{5})$, $j=1,\ldots,50$, and environment dimension four. The two-copy averaged purification pairs the symmetric and antisymmetric input-output sectors with the corresponding normalized environment sectors. The SDP input order is $I_1 O_1 E_1 I_2 O_2 E_2$ for purified access.

The implementation retains the channel construction, tester constraints and SCS settings of the original two-copy computations. The primal solver uses absolute and relative tolerances of `1e-7`, and the bare dual solver uses `1e-9`. The code checks dual slack and normalization residuals against `1e-7`. S7 uses the purified tester score minus the bare dual value. Agreement with the analytical curve is numerical. The paper gives the proof of the lower bound.

The projection routines in `private/` are adapted from Marco Túlio Quintino’s MATLAB implementations. Partial traces and subsystem permutations use QETLAB.
