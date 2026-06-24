# BorideOxidation

Thermodynamic workflow for modeling oxidation of mixed diborides,
including Mo\(_x\)V\(_{1-x}\)B\(_2\) and Hf\(_x\)Zr\(_{1-x}\)B\(_2\),
using GRACE-computed phase energies.

## Overview

This repository contains scripts and generated summary data for a simplified
oxidation model of mixed borides. The workflow is:

1. Generate SQS structures for mixed borides and compute their energies
   with GRACE.
2. Collect elemental, oxide, boride, and intermetallic structures from
   Materials Project and compute their energies with GRACE.
3. Organize the calculated energies into phase tables.
4. Fit the boride 0 K enthalpy with a Redlich--Kister model.
5. Add ideal configurational entropy on the mixed-metal boride sublattice as the only
   temperature-dependent term.
6. Minimize an oxygen grand potential at fixed initial composition,
   temperature, and oxygen chemical potential.

The model treats non-boride phases as line compounds with constant energies.
Oxygen is controlled by an external chemical potential, so oxygen is not a
conserved element in the optimization.

## Repository Layout

- `main.tex`
  - Overleaf-ready report entry point. The required figures are also copied at
    the repository root so that a GitHub-imported Overleaf project can compile
    without path changes.
- `scripts/`
  - PowerShell utilities for preparing phase tables and solving the linear
    programming problem.
- `matlab/`
  - MATLAB scan and plotting scripts.
  - `run_oxidation_scan.m`: one-dimensional scans versus oxygen chemical
    potential or oxygen pressure.
  - `run_muO_T_phase_map.m`: assemblage map in the \(\mu_O\)-temperature plane.
  - `run_muO_x_phase_map.m`: assemblage map in the \(\mu_O\)-initial-composition
    plane.
  - `run_hfzrb_oxidation_scan.m`: Hf--Zr--B one-dimensional scan.
  - `run_hfzrb_muO_T_phase_map.m`: Hf--Zr--B assemblage map in the
    \(\mu_O\)-temperature plane.
  - `run_hfzrb_muO_x_phase_map.m`: Hf--Zr--B assemblage map in the
    \(\mu_O\)-initial-composition plane.
- `tables/`
  - Processed phase tables, RK coefficients, and compact scan summaries.
- `figures/`
  - PNG figures used in the report.
- `report/`
  - LaTeX source and compiled PDF report.

## Main Thermodynamic Model

For a boride pseudo-phase Mo\(_y\)V\(_{1-y}\)B\(_2\),

\[
G_{\mathrm{boride}}(y,T)
= H_{\mathrm{RK}}(y)
+ k_B T \left[y\ln y + (1-y)\ln(1-y)\right].
\]

For each fixed initial composition \(x_{\mathrm{Mo}}\), temperature \(T\), and
oxygen chemical potential \(\mu_O\), the phase amounts are obtained by
minimizing

\[
\Omega =
\sum_p n_p \left(G_p - a_{p,O}\mu_O\right),
\]

subject to the two metal elements and B conservation. Here \(n_p\) is the amount of phase \(p\)
in formula units, and \(a_{p,E}\) is the stoichiometric coefficient of element
\(E\) in phase \(p\).

## Hf--Zr--B Workflow

Prepare the Hf--Zr--B tables from the downloaded calculation folder:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\prepare_hfzrb_tables.ps1
```

This writes:

- `tables/hfzrb_boride_energy_points.csv`
- `tables/hfzrb_boride_rk_coefficients.csv`
- `tables/hfzrb_phase_table.csv`

The corresponding MATLAB entry points are:

- `matlab/run_hfzrb_oxidation_scan.m`
- `matlab/run_hfzrb_muO_x_phase_map.m`
- `matlab/run_hfzrb_muO_T_phase_map.m`

## Report

The current English summary report can be compiled directly from:

- `main.tex`

For the local repository layout, a mirrored copy is also kept at:

- `report/movb_oxidation_report.pdf`
- `report/movb_oxidation_report.tex`

## Notes

The raw downloaded Materials Project/GRACE calculation folders are not included
in this repository. The committed CSV tables are the processed inputs used by
the MATLAB and PowerShell scripts.
