# Amikacin population pharmacokinetic models: implementation code

Code of the 25 published adult amikacin population pharmacokinetic (PPK) models evaluated in
*External validation of 25 published population pharmacokinetic models for amikacin in Japanese adults*
(citation and DOI to be added on publication).

Each model is written twice, as an mrgsolve model file and as a NONMEM control stream, from the equations
in Table S3 of Supplemental Digital Content 1. All parameters are fixed at the published values; nothing is
estimated. The files compute population predictions (PRED, all random effects set to zero) over a recorded
dosing history with time-varying covariates.

**This repository contains no patient data.** The example data set in `example/` is invented.

## Contents

| Code | Model | Compartments | mrgsolve | NONMEM |
|---|---|---|---|---|
| A | Bressolle 1996 | 2 | `models_mrgsolve/A_Bressolle.mod` | `models_nonmem/A_Bressolle.ctl` |
| B | Tod 1998 | 2 | `models_mrgsolve/B_Tod.mod` | `models_nonmem/B_Tod.ctl` |
| C | Romano 1998 (ICU) | 1 | `models_mrgsolve/C_Romano_ICU.mod` | `models_nonmem/C_Romano_ICU.ctl` |
| D | Joubert 1999 | 2 | `models_mrgsolve/D_Joubert.mod` | `models_nonmem/D_Joubert.ctl` |
| E | Romano 1999 (hematologic) | 1 | `models_mrgsolve/E_Romano_hematologic.mod` | `models_nonmem/E_Romano_hematologic.ctl` |
| F | Delattre 2010 | 2 | `models_mrgsolve/F_Delattre.mod` | `models_nonmem/F_Delattre.ctl` |
| G | Jang 2011, as simplified by Lee 2022 | 1 | `models_mrgsolve/G_Jang_Lee.mod` | `models_nonmem/G_Jang_Lee.ctl` |
| H | Illamola 2018 | 2 | `models_mrgsolve/H_Illamola.mod` | `models_nonmem/H_Illamola.ctl` |
| I | Carrié 2020 | 2 | `models_mrgsolve/I_Carrie.mod` | `models_nonmem/I_Carrie.ctl` |
| J | Aréchiga-Alvarado 2020 | 1 | `models_mrgsolve/J_Arechiga_Alvarado.mod` | `models_nonmem/J_Arechiga_Alvarado.ctl` |
| K | Pérez-Blanco 2020 | 1 | `models_mrgsolve/K_Perez_Blanco.mod` | `models_nonmem/K_Perez_Blanco.ctl` |
| L | Siebinga 2020 | 1 | `models_mrgsolve/L_Siebinga.mod` | `models_nonmem/L_Siebinga.ctl` |
| M | Jin 2020 | 2 | `models_mrgsolve/M_Jin.mod` | `models_nonmem/M_Jin.ctl` |
| N | Medellín-Garibay 2022 | 2 | `models_mrgsolve/N_Medellin_Garibay.mod` | `models_nonmem/N_Medellin_Garibay.ctl` |
| O | Yamamoto 2025 | 1 | `models_mrgsolve/O_Yamamoto.mod` | `models_nonmem/O_Yamamoto.ctl` |
| P | Steffens 2025 | 1 | `models_mrgsolve/P_Steffens.mod` | `models_nonmem/P_Steffens.ctl` |
| Q | Dräger 2026 | 2 | `models_mrgsolve/Q_Drager.mod` | `models_nonmem/Q_Drager.ctl` |
| R | Nguyen 2026 | 2 | `models_mrgsolve/R_Nguyen.mod` | `models_nonmem/R_Nguyen.ctl` |
| S | Zhou 2026 (constants of Kato 2017) | 1 | `models_mrgsolve/S_Zhou.mod` | `models_nonmem/S_Zhou.ctl` |
| T | Tong 2026 | 2 | `models_mrgsolve/T_Tong.mod` | `models_nonmem/T_Tong.ctl` |
| U | Sitaruno 2026 | 1 | `models_mrgsolve/U_Sitaruno.mod` | `models_nonmem/U_Sitaruno.ctl` |
| V | Loo 2026 | 1 | `models_mrgsolve/V_Loo.mod` | `models_nonmem/V_Loo.ctl` |
| W | Marsot 2020 | 2 | `models_mrgsolve/W_Marsot.mod` | `models_nonmem/W_Marsot.ctl` |
| X | Sáez Fernández 2019 | 1 | `models_mrgsolve/X_Saez_Fernandez.mod` | `models_nonmem/X_Saez_Fernandez.ctl` |
| Y | Watanabe 2026 | 1 | `models_mrgsolve/Y_Watanabe.mod` | `models_nonmem/Y_Watanabe.ctl` |

Assumptions made where a publication was incomplete (for example the ideal body weight formula, the
mean-to-median conversion for Model A, and the uncentered creatinine clearance for Model P) are listed in
Table S3, and their effect is shown in Table S4 of Supplemental Digital Content 1. Switches for the
alternative specifications of Table S4 are parameters in the mrgsolve files (for example `CONVERT`,
`SEPSIS_ON`, `IBW_FORM`, `BSA_FORM`, `CG_CENTRE`, `MALE_MID`, `ABW_ALL`).

## Data format

Both versions read one NONMEM-format data set with the columns

`ID TIME AMT RATE DV MDV EVID CMT KEY BQL OTYP FRST AGE WT HT SCR SEX ALB VCM NSAID SEPS`

Units: TIME h; AMT mg; RATE mg/h; AGE years; WT kg; HT cm; SCR mg/dL (enzymatic); ALB g/dL; SEX 1 = male,
0 = female; VCM, NSAID, SEPS 1 = present (vancomycin co-administration, nonsteroidal anti-inflammatory drug,
sepsis or positive blood culture). OTYP marks peaks (1) and troughs (2); KEY is a record identifier.
Covariate timing: before every record except a patient's first, an EVID = 2 record at the same time carries the
covariates of the previous record, so that the interval up to a record is computed with the previous record's
covariates and the record itself (a dose, or the volume at an observation) with its own.

## Running

mrgsolve (R ≥ 4.1, package mrgsolve, and Rtools on Windows):

```
Rscript example/run_example.R
```

This compiles the 25 model files and writes the population predictions for the three invented patients to
`example/example_predictions.csv`. The manuscript used R 4.4.2 and mrgsolve 1.4.1; the example was also run
with R 4.5.3 and mrgsolve 2.0.1.

NONMEM (tested with 7.6): the control streams read `../data/amk_nonmem.csv` (`$DATA`). Point `$DATA` to
your own data set in the format above, for example `../example/synthetic_data.csv`, and run each `.ctl`
file with `nmfe`. `$ESTIMATION MAXEVAL=0`; PRED is written to the `sdtab` table.

## Verification

In the study, the mrgsolve and NONMEM predictions agreed with an independently coded Python implementation
(matrix-exponential solution) to within 7 × 10⁻¹³ mg/L and a relative difference of 5 × 10⁻¹², respectively,
for all 186 concentrations, and each equation was checked against its source publication (Table S14).
The example (three invented patients) gave the same predictions with R 4.4.2 and mrgsolve 1.4.1, R 4.5.3 and
mrgsolve 2.0.1, and NONMEM 7.6 (largest relative difference from the Python implementation, 3 × 10⁻¹⁰).

## License and citation

The code is released under the MIT License (see `LICENSE`). If you use it, please cite the article
(citation to be added on publication) and this repository.
