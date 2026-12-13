# Analysis of the simulation records

**Estimating the azimuthal range of fuel temperature changes under simultaneous cooling reductions at two condensers**

Zhenglin Ruan, Haibing Guo, Zhenghong Li and Hongli Chen

This directory contains the R19 simulation files, analysis scripts and `prediction_provenance.csv`. Table S2 is in the [repository root](../supplementary_table_s2.csv). Use a working copy and run the commands below from `analysis/`. Unless specified otherwise, the input tables are in `data/`.

The supplied profiles and histories support prediction and scoring at both conductivities, including the refined-grid cases at 20 W/(m K). For the experimental comparison, follow [Reading the published figure](#reading-the-published-figure) before using the comparison and plotting scripts. A separate operator archive, available on request, supports time integration on the original grid at 20 W/(m K). Its use is described in the last section.

## Exact steady check on an eight-sector ring

```sh
python steady_ring.py ring
```

This example checks the steady forcing and power relations in Eqs. (14)–(16). It uses Python's standard library, no files from the coupled calculation and no fitted parameters. The ring has one temperature and one sink per sector. The comparison concerns this steady limit only.

Measure temperatures above the sink in units of the initial driving temperature, conductance in units of the initial sink conductance, and both heat and power in units of their product. Each link between neighbours has unit conductance. The initial temperature is 1 in every sector and the total heat input is 8. For the fractional conductance losses `loss[j]`, the direct calculation solves

```text
(3 - loss[j]) x[j] - x[(j-1) mod 8] - x[(j+1) mod 8] = q/8
sum(x[j]) = 8
y[j] = x[j] - 1
dQ = q - 8
dP = dQ / 0.94
```

The first line represents eight balances. Positive heat input and power changes denote increases above the initial values. The second fixes the mean at its initial value, as required at nonzero steady power with the imposed feedback. The unknowns are eight absolute driving temperatures and the uniform source total q. The program solves the nine equations by exact rational elimination. The factor 0.94 converts the heat increment into the power increment in the same units.

Sector 0 loses half its conductance. Sector k, either 1 (adjacent) or 4 (opposite), loses half or a quarter. These are fractions of **effective conductance**, distinct from the film-coefficient fractions in the core calculations. For the estimate, solve the one-branch problem only once with loss[0] = 1/2. Call this response z. Set X = 1, s = z[0], u+ = z[−k], u− = z[k], d1 = 1 and d2 = 2 loss[k] in Eq. (12). The estimate is w1 z[j] + w2 z[j−k] with cyclic indexing. The estimated power increment is the single-branch increment multiplied by w1 + w2.

| Angle | Loss at k | Direct heat increment | Direct range | Maximum absolute sector error | Power increment error |
|---:|---:|---:|---:|---:|---:|
| 45° | 1/2 | −168/137 | 48/137 | 0 | 0 |
| 45° | 1/4 | −24024/27193 | 8124/27193 | 0 | 0 |
| 180° | 1/2 | −120/107 | 20/107 | 0 | 0 |
| 180° | 1/4 | −360/431 | 90/431 | 0 | 0 |

Compare both output files with `data/steady/`. The 32 rows of `steady_profiles.csv` give the original and rotated single-branch responses, the direct paired changes and the estimates. The four rows of `steady_cases.csv` give the weights, determinants, power and heat increments, ranges and residuals. For both solutions each local imbalance, the mean change and the total heat imbalance vanish exactly. All quantities in these two files are dimensionless. No row belongs to the 40 core transients in Table S2.

For the simple sum in this benchmark, use `single + (2 loss[k]) rotated` in each sector of `steady_profiles.csv`. For the amplitude correction alone, replace the second coefficient by `d2 / (1 + (1 - d2) s)`. Take the maximum minus the minimum over all eight sectors for each method. The signed relative error is the estimated range divided by the direct range, minus one, expressed as a percentage.

| Spacing | Loss at k | Simple sum | Amplitude only | Both terms |
|---:|---:|---:|---:|---:|
| 45° | 1/2 | −2.77% | −2.77% | 0 |
| 45° | 1/4 | −0.22% | −1.47% | 0 |
| 180° | 1/2 | +6.32% | +6.32% | 0 |
| 180° | 1/4 | +1.96% | +2.56% | 0 |

## Predicting the range without paired simulations

Use a new output directory or output filename for each command. The predictor requires Python and NumPy. The versions used here were Python 3.12.3 and NumPy 1.26.4. SciPy 1.11.4 is used for the time-scale analysis and independent time integration. The article figures were drawn with Matplotlib 3.6.3.

```sh
python estimate.py data predictions20 --predict-only
python estimate.py data/k40 predictions40 --predict-only
```

The supplied predictor uses the full and half fractions only. Its conversion from heat rate to temperature requires positive conductances with H1 < Hhalf < H0. Each command writes `predictions.csv` from just two inputs, `features.csv` and `single_ring.csv`. The first contains the effective conductances in W/K and the initial and current heat rates to the sink in W for all eight condensers. The second contains the changes in fuel temperature in K at 56 midplane sites ordered by mathematical angle from P3. Only the cooling coefficient of P3 changes in the input run. The second disturbance is clockwise from P3, so a shift of minus seven array indices gives the response at the original angle plus 45 degrees. Each combination of mesh, wall model, conductivity and equilibrium uses its own P3 record.

To test the input requirement directly, copy only these two input files from the same data directory to a new folder and pass that folder as the first argument. If `paired_ring.csv` is absent, the script stops after exporting predictions even without the flag. With `--predict-only` the script skips the paired file even when it is present. Each output row gives the dataset, source, time, separation, imposed fractions, amplitude-only weights, interacting weights, three predicted ranges and three maximum sampled temperature changes. It contains no target value or error. The supplied `data/predictions.csv` has 336 rows and `data/k40/predictions.csv` has 144.

## Evaluating the predictions and reproducing the simulation tables

```sh
python estimate.py data scores20
python estimate.py data/k40 scores40
python matched.py data matched_checks
python table_s2.py data table_s2.csv
```

In each scoring run, `predictions.csv` is written before `paired_ring.csv` is read. The remaining files are `comparison.csv`, `performance.csv` and `ranking.csv`. The distributed copies in `data/` and `data/k40/` can be compared with the two sets of outputs. Join the prediction and error records on `dataset, source, t_s, separation_deg`. The paired profiles use `separation` for the angle and add a unique run label. At the reference conductivity, `fingerprints.csv` identifies the common starting fields. At higher conductivity, `cases.csv` records the history digests.

The root-level `prediction_provenance.csv` records the saved-prediction fingerprint and launch times for the ten additional original-grid B1 paired runs at 40.09 W/(m K). Their predictions were saved before those paired calculations. The earlier full-reduction pairs at 45 and 180 degrees are outside this ten-run record. For the other pairs, single-pipe inputs are kept separate from the paired profiles used for scoring.

The SHA-256 digest refers to the entire `data/k40/predictions.csv` file. Match each label to Table S2 and to the trace hash in `data/k40/cases.csv`. Times with a UTC offset have one-second resolution. Two paired runs started in the same reported second as the end of the prediction batch. For these rows, compare the original file modification times in integer nanoseconds since the Unix epoch. Read these columns as integers or text to preserve the last digits. The prediction file and the checksum were written before the end marker, which preceded each paired start marker. The timestamps refer to the original files, not the copies in this archive.

The script `table_s2.py` uses the supplied three-method comparisons. To use newly exported scores, replace the two comparison files in a working copy of `data/`. The command above creates `table_s2.csv` in the working directory for comparison with `../supplementary_table_s2.csv`. The script joins the final sample to the corresponding direct transient and cost record by run label and counts changes in error over the 12 samples of each run. The figure script also needs inputs from the published plot, as described below.

For example, filter `comparison.csv` for dataset full, source hs1, 1800 s and 45 degrees. In the run with P3 disturbed the initial driving temperature is 709.116 K. The affected condenser warms by 26.498 K and its neighbours by 7.215 and 7.210 K. The first weight is 1.01028. The unweighted sum predicts 59.124 K, the corrected calculation about 59.732 K, and the pair solve 59.665 K. These are ranges of changes at 56 nodes. An offset common to every node cancels from the range. The arithmetic ring mean used for plotting differs from the volume-weighted fuel mean in the feedback law.

The three principal datasets cover the four spacings with the following fractions of the film reduction. Full uses (1,1), half uses (0.5,0.5), and mixed uses (1,0.5). At 20 W/(m K), each has the 2 wall models, B0 and B1, on the original grid, with 4 spacings and 12 sampling times. At 40.09 W/(m K), each has B1 on the original grid with the same spacings and times. The 20 W/(m K) refined-grid cases use B0 and B1 with (1,1) at 45 and 180 degrees and the same 12 times. These are repeated observations from deterministic transients, not independent statistical replicates. No interpolation in time or amplitude fitting enters the comparison.

### Reading Table 4(b)

For each error column, take the maximum absolute value across the 96 rows with `dataset=mixed` in `data/comparison.csv`. The maxima lie in three different rows, all with `source=hs1` (B1). The following entries are absolute errors in K. Each row uses one direct solution at one time.

| Separation (deg) | Time (s) | Direct range | Rotated sum | Amplitude only | Both terms |
|---:|---:|---:|---:|---:|---:|
| 135 | 1800 | 33.1015 | 0.17777 | 0.18218 | 0.01282 |
| 45 | 1200 | 47.8622 | 0.08650 | 0.29209 | 0.00469 |
| 90 | 600 | 37.6184 | 0.11652 | 0.07050 | 0.05402 |

At 45 degrees and 1200 s, the weights are (1, 0.5), (1, 0.49090) and (1.00488, 0.49575). The corresponding predicted ranges in `data/predictions.csv` are 47.77566, 47.57007 and 47.85747 K. All three errors at this point are negative before taking absolute values. The reported errors use the unrounded ranges.

### Separating amplitude and interaction

At each time, the rotated sum uses the film-reduction fractions. The amplitude-only estimate sets the two off-diagonal elements of U to zero. It uses d X / [X + (1 - d) s] for each weight. The full estimate uses Eq. (12). Each error is the predicted 56-site range minus the direct range in kelvin. In the scores directory, comparison.csv reports individual estimates, performance.csv gives error summaries and ranking.csv lists the angular ordering. In the ranking file the first angle gives the highest direct range at a fixed time, amplitude, wall model and grid. Only the refined-grid data contain two spacings. Each original-grid group contains four. Small differences in nearly equal values can change an order or a tie under rounding.

For the matched comparison in Section 5.2, select `source=hs1` in `data/ranking.csv` and `source=k40_hs1` in `data/k40/ranking.csv`. Each file then gives 36 groups. Count entries equal to 1 in each of the three `*_order_correct` columns. Each method matches 27 and 30 complete orders, respectively. The 96 groups in the first row of `data/order.csv` include both wall models and the refined grid.

For the 0.10 K comparison, use the same two source filters in the corresponding `comparison.csv` files, with `dataset=mixed`. Count rows where the absolute value of `simple_error_K`, `amplitude_error_K` or `corrected_error_K` strictly exceeds 0.10. The counts in that order are 8, 14 and 0 at 20 W/(m K) and 0, 1 and 0 at 40.09 W/(m K). Each count covers 48 readings from four transients.

For the 336 reference and refined comparisons the counts are 272 lower absolute errors, 2 unchanged and 62 higher. The rank counts refer to 96 groups, not 336 independent decisions. Fig. 5(e) uses simple_shape_error_K and corrected_shape_error_K, the maximum absolute nodal errors after removing the respective 56-site arithmetic means. Fig. 6 shows the maximum absolute error of the range at each time.

### Fuel conductivity

The material input for the reference model specifies density 17 476 kg/m3, specific heat 177.4 J/(kg K) and thermal conductivity 20 W/(m K). The original source gives no temperature for this constant. The sensitivity case holds conductivity at 40.09 W/(m K), obtained from Eq. (2.25) of Jamison et al. (2020) at 800 degrees Celsius for fresh U-10Mo. This is a surrogate property. The alloy composition and temperature do not exactly match the experiment.

For each Cartesian coordinate vector v, v-transpose K v divided by the integrated fuel volume recovered 20 W/(m K) from the trilinear fuel conduction block K. We multiplied only K by 40.09/20 before assembling the coupled operator. The fuel heat capacity, deposition shape, interface, pipe and sink terms were unchanged. Scaling the entire fuel submatrix after adding the contacts would also change their conductances. We recomputed the thermal equilibrium and started the 14 B1 histories from that one state with the initial relative reactivity set to zero. All use 3600 exchanges of 0.5 s.

The folder data/k40 reports the higher-conductivity cases and their computational costs in cases.csv and cost.csv. The common preparation is charged once. The labels k40_hd1, k40_hs1, k40_adj1 and k40_opp1 denote the control, P3, P3/P4 and P3/P7. The single reduction follows the first interruption for 1800 s. The group changes for all 40 assignments at the instrument elevations are in groups.csv. The heat rates of all eight condensers are in features.csv. The 12 pairs include all combinations of three amplitude settings and four spacings. The two labels k40_adj1 and k40_opp1 denote full reductions. The remaining labels give the reduction pattern and angle before the B1 suffix.

The 672 rows in `data/k40/single_ring.csv` give 12 profiles of 56 sites. The 8064 rows in `data/k40/paired_ring.csv` give the 12 direct paired profiles at each time. No profile at 20 W/(m K) enters a prediction at 40.09 W/(m K).

### Matched B1 comparison and energy balances

Run `matched.py` on the supplied data or in a working copy with the regenerated comparison and ranking files. Compare its three CSV outputs with `data/matched.csv`, `data/order.csv` and `data/costs.csv`. In matched.csv, use rows marked full, half and mixed for Table 7. The all rows summarise the 144 B1 observations per conductivity on the original grid. The sources hs1 and k40_hs1 exclude B0 and the refined mesh. The separate ordering check includes B0 and the refined grid at 20 W/(m K) and all 36 B1 groups at 40.09 W/(m K).

For each sample and method, peak means the largest temperature change on the 56-site ring. Peak error subtracts the maximum of the direct profile from the maximum of the estimated profile. The two maxima can occur at different sites. Mean bias is the signed arithmetic mean of the 56 pointwise errors, whereas maximum nodal error uses their largest absolute value. The columns ending in `_max_at_s` and `_max_deg` identify the first occurrence of the indicated maximum. Better and worse counts compare the absolute range error to the rotated sum without rounding. To reproduce the adjacent mixed result at 1200 s, select dataset mixed, angle 45, time 1200 and the source for the desired conductivity. In the higher-conductivity case the direct range is 24.93170 K. The signed errors for the three estimates are −0.02918, −0.08955 and −0.00792 K.

In `data/energy_terms.csv`, each row gives the cumulative energies at one saved time. The net input uses the interval mean fission power in Eq. (1). Hot and cold denote the sums over the eight fuel-to-pipe interfaces and the eight condensers, respectively. The integrals use the endpoint heat rates in each implicit 0.5 s interval, excluding the initial row. Residuals in joules are net minus hot minus the fuel storage change, hot minus cold minus the wall storage change, and net minus cold minus both storage changes. The script checks these identities and matches the direct ranges to comparison.csv. The full-step maximum residuals come from the complete traces in the research archive. The 12 exported times per pair support the corresponding sampled checks.

The elapsed times in `data/costs.csv` sum individual process durations on a shared AMD EPYC 7663 host, using one core per thermal branch. They start from the assembled fuel matrices and prescribed source shape. The `all` rows cover B1 on the original grid and include reference preparation, an undisturbed control for drift, the P3 history and 12 paired transients. Their totals are 1488.84 s at 20 W/(m K) and 913.95 s at 40.09 W/(m K). The P3 histories took 75.21 and 64.43 s at the two conductivities. The corresponding totals for the 12 paired transients were 1336.93 and 782.34 s. The `new_pairs` row counts the ten additional higher-conductivity pairs and is already included in the latter total. CPU entries split user and system seconds. Peak resident memory is the largest single-process value in KiB.

With the single-pipe records already available, prediction of the 336 rows at 20 W/(m K) took 0.15 s and prediction of the 144 rows at 40.09 W/(m K) took 0.12 s. The former include both wall models and the refined cases; the latter cover B1 on the original grid. These are times for the complete prediction outputs, not for generating the single-pipe records or the paired solutions. `data/processing.csv` records these times and the historical extraction, scoring, matched comparison, Table S2 and plotting times. The scoring runs recompute predictions. The timings include process startup and file I/O. `data/processing_cost.csv` gives an earlier comparison, and `data/checks_cost.csv` records the subsequent steady check, history extraction, sample checks, extended Table S2 and figures. The steady computation took 0.03 s. All timings depend on the machine and its load.

### Error counts and finite-time diagnostics

`python sample_checks.py data sample_output` uses the regenerated plot sampling times described below and produces the three files archived in `data/checks/`. In `counts.csv`, the following comparisons use B1 on the original grid only. Each entry counts the number of times the absolute error with both terms was smaller or larger than for the rotated sum. There were no ties in these six groups. The 12 times within each trajectory are unevenly spaced. They receive equal weight in the means. The counts describe repeated evaluations of deterministic solutions.

| Conductivity W/(m K) | Reductions | R smaller | R larger | M smaller | M larger |
|---:|---|---:|---:|---:|---:|
| 20 | Full | 30 | 18 | 21 | 27 |
| 20 | Half | 48 | 0 | 48 | 0 |
| 20 | Unequal | 35 | 13 | 20 | 28 |
| 40.09 | Full | 31 | 17 | 22 | 26 |
| 40.09 | Half | 48 | 0 | 48 | 0 |
| 40.09 | Unequal | 31 | 17 | 19 | 29 |

For each metric, the gain at one row is the absolute error of the rotated sum minus that of the two-weight estimate. Its average gives the reduction in mean absolute error. The largest paired gain compares estimates at the same time and spacing. The reduction in worst error compares two maxima that can occur at different times or spacings. In the unequal case at 40.09 W/(m K), the two measures for R were 0.04335 K and 0.02830 K, respectively. Differences use unrounded values.

`finite_time.csv` uses the original-grid B1 records at 20 W/(m K). For each selected time it substitutes the instantaneous weights and single-branch power change into the steady formula, then subtracts the direct paired power change. For the adjacent full reductions at 1800 s this gives −20.71 W. The paired volume-mean rise was still 0.601 K. At 1200 s the weighted single-branch volume-mean rise minus the paired value was −0.58760 K, close to the −0.58090 K arithmetic mean error on the ring. The two means use different spatial weights. Their agreement cannot separate the effects of power history, stored heat and the distribution of the boundary forcing.

### Checking the higher-conductivity histories

The four files `hd1.csv`, `hs1.csv`, `adj1.csv` and `opp1.csv` in `data/k40/history/` cover the control, P3 alone, P3/P4 and P3/P7. Each contains 3601 rows, from 0 to 1800 s inclusive in steps of 0.5 s. They retain the archived time, fission power, volume-mean temperature change, midplane contrast and 56-site range of changes. The last two variables are G and R. The selected columns preserve the source precision. The accompanying `summary.json` contains the original run summary. The script recomputes the reported statistics from the histories and checks them against that file.

The other ten higher-conductivity pairs are represented by their 12 sampled profiles in `data/k40/paired_ring.csv` and their summaries in `data/k40/cases.csv`.

`data/checks/history.json` reports a maximum power difference of 6.97783 W and a maximum volume-mean difference of 0.059902 K between the adjacent and opposite pairs. At 1800 s their ranges differ by 19.16651 K. The largest control power drift is 1.42 × 10⁻⁹ W. For the first interruption we retain the same 20 readable power times as in Table 10, excluding the next event. The sampled minimum occurs at 360 s. The nine times from 900 through 1620 s give a mean power change of −186.20 W and a mean contrast change of 13.566 K. These means supply the two green diamonds in Fig. 7. Each diamond is plotted at the centre of the time window. No higher-conductivity sequence after the first interruption is inferred.

The zero-time row of `data/k40/history/sensor_changes.csv` gives absolute baseline temperatures at candidate sensor sites and the initial contrast. Later rows give changes from that baseline. The script uses the combinations in `data/k40/groups.csv` to reconstruct all 40 baseline differences and first-window contrast changes. The changes span 13.457–13.553 K.

### Interpreting Table S2

Each row in the separately supplied `supplementary_table_s2.csv` describes one direct two-pipe calculation. Of the 40 records, the 28 without the k40 prefix identify runs in `data/case_matrix.csv`. The 12 k40 labels refer to `data/k40/cases.csv`. The fractions are reductions in the film coefficient relative to the full prescribed reduction. `t_min_s` is the time of minimum **fission power**, not the time of minimum reactivity or maximum mean temperature. These extrema are taken separately over 1800 s. The four range columns and the signed error all refer to 1800 s. `R_1800_K` is the range of changes at 56 positions. `rotated_R_K` is the simple sum estimate, amplitude_R_K suppresses condenser interaction, and `corrected_R_K` uses Eq. (12). `signed_error_K` is the corrected estimate minus `R_1800_K`. Peak, bias and maximum pointwise errors in Table S2 also refer to the final sample. The 12-time comparisons include this final sample. The last six columns report improvements, ties and deteriorations relative to the rotated sum for R and M across all 12 times for this row. Each set of three counts sums to 12. Group the base-grid B1 rows by conductivity and reduction fractions to obtain the six rows in `data/checks/counts.csv`. The summary table in the main text for the reference conductivity covers the first 28 cases. Differences in the article are computed before rounding the individual entries.

### Reference heat-pipe properties and interface check

Equation (5) uses the pure-gas pressure-gradient law in Hansel and Charlot (2025), INL/RPT-25-85650, pp. 7–8, Eqs. (40)–(44), https://doi.org/10.2172/3223962. Here the Knudsen term is the first approximation in Eq. (43). The pressure-dependent correction in their Eq. (42) is omitted. The effective conductivity follows by multiplying the mass flux by the latent heat and using the ideal-vapour Clausius–Clapeyron slope at the working temperature. The model uses one fixed conductivity in both B0 and B1.

We used the following Chapman–Enskog expression for dynamic viscosity. The archive specifies a molecular diameter of 3.567e-10 m, a Lennard–Jones well depth divided by Boltzmann's constant of 1375 K, and a molar mass of 0.022989769 kg/mol. These are model inputs. The three-term collision integral is given in the [IDAES v2.13.0 Chapman Enskog Viscosity Model documentation](https://idaes-pse.readthedocs.io/en/stable/explanations/components/property_package/general/transport_properties/chapman_enskog.html) under “Formulation” (accessed 13 December 2026). With temperature T in kelvin, molecular mass m in kg, diameter sigma in m and k_B in J/K, the expression gives viscosity in Pa s.

```text
x = T / 1375
Omega = 1.16145 / x^0.14874 + 0.52487 exp(-0.77320 x) + 2.16178 exp(-2.43787 x)
mu = 5 sqrt(m k_B T / pi) / (16 sigma^2 Omega)
```

`transfer_check.json` records the archived kinetics comparison and the short B0 and B1 continuations. Times are in seconds. The seven entries in each error array are ordered as power followed by the six precursor groups. The hashes identify the underlying transfer records. This check uses the archived non-equilibrium state, separate from the thermal reference used below.

The earlier THNDYC transfer check used stages 1810 and 1811, separate from the new equilibria. The earlier stage supplied the input for the later transport step, which gave a multiplication factor of 0.99991 ± 0.00009. Reintegrating 6.25 s gave a power difference of 0.00060 W relative to the stored 4094.735 W. The largest relative discrepancy in the seven kinetic variables was 3.32e-7. We then continued for 15.625 ms at the last accepted reactivity, after equilibrating the pipes with their ten respective contacts. On returning the coupled interface loads to the component solvers, the largest differences were 2.70e-10 K in the solid, 1.75e-9 K in the pipes and 5.53e-8 W in a contact heat rate. The cooling transients use new equilibria at 2750 W fission power and 2350 W net fuel heat input. They retain the normalised deposition shape and 26.2664 μs generation time from the completed transport step.

The kinetics card supplies the relative weights (26,146,129,281,90,19), normalised by their sum of 691 and multiplied by 0.00690. The same input specifies the six decay constants listed in the article. The thermal transients use fixed relative feedback. The selected transport returns in the supplement are diagnostic snapshots.

### Numerical inputs and software

The thermal solve uses sparse direct LU factorisation. In the adaptive six-group advance, the initial time step is 1e-4 s. Once a previous internal state is available, a Hermite interpolant through the preceding state and the trial endpoint is evaluated at the current time. The controller uses the largest relative discrepancy in neutron density and the six precursor values, with an absolute difference when both values are below 1e-14 in magnitude. For a discrepancy above 1e-4 the controller proposes a step 0.9 times as long. Retries are limited to 25, with the proposed retry step strictly between 2e-6 and 2e-3 s. A discrepancy below 1e-6 gives a factor of 1.1 for the proposed next step. The end of each thermal interval limits the accepted advance.

`data/numerical_provenance.json` lists the recorded executable, source and directory-index SHA-256 digests. The four transport outputs identify MCNP5_RSICC version 1.14 and the same executable and cross-section directory index. The index fingerprint does not identify a single evaluated-data release for every table. Its release field is left empty. The independent time integration described below uses the assembled matrices and does not call a transport code.

## Numerical records

All CSV files are comma-separated and have a header. The compressed histories use gzip. Positive inlet and outlet rates mean heat leaving the fuel and entering the sink, respectively. Temperatures and changes use kelvin, power uses watts, time uses seconds and 1 pcm equals 1e-5 in reactivity. The last digit of most derived tables is rounded.

- `case_matrix.csv` lists 82 complete thermal branches. Labels ending in 0 and 1 denote B0 and B1. The step and stop columns use seconds, R is the additional contact resistance in square metres kelvin per watt, gain scales the temperature coefficient, and fraction means the incremental heat load coefficient. A blank second strength means the same strength on both sides when a pair is present. In a control no reduction is applied. Native in the kinetics column denotes the THNDYC point-kinetics integrator. The full time histories use fixed source shape and relative feedback, without repeated neutron transport.
- `runs.csv`, `events.csv`, `checks.csv`, `azimuth.csv` and `equal.csv` cover the main cases and diagnostic runs. Point quantities in event rows are instantaneous. The heat load and rates in each row after the initial one apply to the interval ending there. The recorded reactivity is the updated value. The column rho_used_pcm is the previous value used by the kinetics solve.
- `d/s`, `hd/hs` and `qd/q` denote control and single reduction at 1, 0.5 and 0.25 s. `fd/fs` use the refined fuel mesh at 1 s. `wr` doubles the wall rings to 32. `hu` is uniform cooling and `hsq` the four-event sequence at 0.5 s. `u` and `seq` use 1 s. `e` uses an augmented matrix exponential. The 60 s `df/sf` variants retained other solids, the full normalised source and insulated exterior at 2750 W. Their different equilibrium (1220.84 K fuel mean) excludes them from the reference comparison.
- `heat` weights feedback by the heat-deposition shape. `open` fixes fission power. `lo/hi` multiply the feedback by 0.8 and 1.2. `prop/free` set the incremental deposition to 2350/2750 and 1. The `joint` case adds 3.869e-5 square metres kelvin per watt to each contact.
- `spacing.csv` and `pair_checks.csv` include direct paired runs. The 45, 90, 135 and 180 degree labels start with adj, rt, obt and opp. `ad1/op1` are the adjacent and opposed cases at a 1 s exchange interval, `fad/fop` use the refined grid at 1 s and `wad/wop` use heat-weighted feedback. `additional.csv` includes the half reductions ha, hr, hb and hp. `mixed.csv` uses mix1 to mix4 for increasing separation. Each table retains the final model digit.
- `profiles.csv` and `rotation.csv` give the unweighted full-reduction comparison. `half_refined_checks.csv` records the earlier half-amplitude and refined checks against paired solutions. These checks are separate from the prediction-only files. Signed range errors are estimated minus directly calculated. `reduced.csv` and `B0_lumped.csv`, `B1_lumped.csv` give the one-temperature calculation. `equal0.csv.gz` and `equal1.csv.gz` use the reference total fuel extraction, redistributed equally as a change at 80 contacts.
- `mechanics.csv`, `transport.csv`, `return.csv` and `kdiff.csv` are snapshot tests of transfer to elasticity, neutron transport and back to the coupled model. ref and ref32 use identical input at different process counts. They are not independent histories. The return calculation holds the newly calculated absolute reactivity for one 0.5 s interval. The propagated error scale assumes zero cross-covariance.
- `auxiliary.csv` and the individual tables report elapsed, user and system seconds and peak resident KiB for the relevant processes. TEAM elapsed time is the duration of the solver command. For MPI runs peak RSS is the value reported for the timed launcher, not a sum over ranks. Concurrent branches share the server. A sum of individual elapsed times measures serial workload, not campaign duration. The snapshot and diagnostic costs are separate from transient times.

## Reading the published figure

The experimental comparison requires a local copy of the source paper. The public dataset excludes five files from the authors’ working archive, all under `data/`.

- `trace_candidates.csv`, `benchmark_timeseries.csv` and `stage_benchmark.csv` contain readings from the published figure and the corresponding window statistics.
- `windows.csv` and `time_scales.json` combine plot readings with simulation results.

The simulation-only estimates, scoring, Table S2 and steady ring check do not need these files.

Figure 16 of D. I. Poston et al., Nuclear Technology 206 (2020), S89–S117, DOI 10.1080/00295450.2020.1730673, occurs on p. S108. The source is the public NASA record at https://ntrs.nasa.gov/citations/20205009351. For the raster readout use the same PDF, whose SHA-256 is `212d64c31cc991d7e09aba410596a65343a1c1793dc2235324ce7502bae9ff9d`. The extractor also requires Pillow and the Poppler pdfimages utility.

```sh
python digitize_fig16.py --pdf Poston2020.pdf --out new_readings
```

`trace_candidates.csv` stores candidate positions. Colours are sorted by image height, with no persistent identity assigned to a curve. The continuous red trace is read on the right-hand scale. Columns with missing or merged strokes are omitted for the affected variable. The line-reading allowance is half the stroke width plus two pixels, with an additional two pixels and the maximum tick-fit residual for calibration. The horizontal bars in the paper indicate averaging windows, not a timing error. These allowances omit digitisation ambiguity along steep slopes, incorrect colour separation and instrument error. `benchmark_timeseries.csv`, `stage_benchmark.csv` and `windows.csv` give individual samples, observed means and comparisons with the calculation. Digitisation alone does not recover the nitrogen-flow histories.

Poston, LA-UR-21-26141, Fig. 2 and Table 2, DOI 10.2172/1805703, identifies the actual sensing sites. Files in `data/sensors0` and `data/sensors1` contain the B0 and B1 coordinate checks. The row at zero in sensor_changes.csv gives the absolute initial temperatures. Later rows give temperature changes from that state. A thermocouple wire label differs from the physical position. We consider 2 of 5 functioning channels at 22.5 and 337.5 degrees and 3 of 4 at 157.5 and 202.5 degrees. For every stage, groups.csv enumerates 40 possible constant group assignments. Temperature changes are projected to the tabulated elevations by linear interpolation along the mesh edge. The stage windows use the saved power histories and start at the saved field 900 s into each stage. The midplane check is against the recorded temperatures of the original run.

### From the published figure to the experimental comparison

After extraction, copy `benchmark_timeseries.csv` and `stage_benchmark.csv` from `new_readings/` into `data/` in a working copy. Leave `trace_candidates.csv` in the extraction directory. Use fresh output paths.

```sh
python check_windows.py data checks
python sample_checks.py data sample_output
python time_scales.py data --samples-only > sampling.json
```

The first command writes `checks/window_means.csv` and `checks/groups.csv`. The former contains two baseline rows and eight event rows. The latter records candidate sensor groups. Window limits come from `stage_benchmark.csv`, individual samples from `benchmark_timeseries.csv` and B0 and B1 histories from `hsq0.csv.gz` and `hsq1.csv.gz`. Each mean uses the readable samples for that variable, including window endpoints. Pre-event values are held at the reference. The mapping is `t_s = 3600 * (nominal_time_h - 12)`. The plot-reading allowance for a change is the sum of the two window-mean allowances, each obtained by averaging the pointwise allowances.

For the complete figure set, join `checks/window_means.csv` to the `start_h` and `stop_h` columns of `data/stage_benchmark.csv` on `window`, keeping the model and row order of the first file. Save the joined table as `data/windows.csv`. The Python commands below add those two columns and create the figures. Figure 7 also uses `data/checks/history.json`, which contains the higher-conductivity simulation means.

```python
import csv
from pathlib import Path

with Path("data/stage_benchmark.csv").open() as f:
    bounds = {r["window"]: r for r in csv.DictReader(f)}
with Path("checks/window_means.csv").open() as f:
    rows = list(csv.DictReader(f))
for r in rows:
    window = bounds[r["window"]]
    r.update(start_h=window["start_h"], stop_h=window["stop_h"])
with Path("data/windows.csv").open("x", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
```

```sh
python figures.py data figures
```

The stored `sensor_changes.csv` rows contain fuel temperatures interpolated to the thermocouple elevations. The new script uses these rows directly. It reconstructs 40 assignments per stage for each model, or 320 rows. The 40 assignments are conditional on the junctions nearest the two interrupted simulators. The nearby wire labels in the text on p. S108 of Poston et al. (2020) differ from the figure annotations. Table 2 of the 2021 report maps wire labels to junctions. Individual plotted traces have no unique published channel assignment. The angular suffix is the wire label. The near group comprises c_1_0, c_2_0 and c_3_0 at 22.5 degrees (6.25, 14.58 and 18.75 cm) and c_1_315 and c_2_315 at 337.5 degrees (6.25 and 14.58 cm). The far group comprises c_1_135, c_2_135 and c_3_135 at 157.5 degrees (6.25, 14.58 and 22.92 cm) and c_3_180 at 202.5 degrees (22.92 cm). Set `excludes_poor_contact = 1` when filtering checks/groups.csv generated by check_windows.py to omit assignments containing c_3_180. The original `max_check_K` column compares the numerical projection with the saved midplane history at the solver time step. Reconstructing the group means does not repeat this field projection.

### Power minima and heat-capacity comparison

The time_scales.py script processes the first 1800 s following hours 12 and 13 using half-open intervals and the 20 readable power times in each. It reports native minima, minima on the common 90 s sampling grid and values at the lowest plot reading. A possible minimum is a point whose lower reading bound does not exceed the smallest upper reading bound in that interval. This criterion does not interpolate the record. The horizontal reading allowance is reported separately. The results distinguish the pre-12 h baseline from the start of the hour-13 interruption.

The command with `--samples-only` reads the recorded histories without solving any dynamics. It writes the sampling and window results to the redirected output file. To include the optional single-node calculation run `python time_scales.py data > time_scales.json` in a fresh directory containing the scripts and data. For Eq. (19), the script retains the loss and conductance in reduced.csv and the six precursor groups. Radau integration uses relative and absolute tolerances of 1e-10 and 1e-11. Scalar minimisation on the dense solution brackets the first local minimum within one second on either side. The first two capacities recover the records in reduced.csv. The 15 and 19.3 kJ/K cases are illustrative lumped capacities with no corresponding change to the three-dimensional solution.

### Transport snapshots for Section 5.4

The initial source shape is fixed throughout the paired transients. The following separate check returned an absolute transport estimate over one 0.5 s interval. The reference and the 180 s single-disturbance fields were transferred to TEAM and MCNP5 1.14. The changes in maximum cell-average fuel temperature relative to the reference had magnitudes 3.54 and 3.37 K, above the original 2.5 K update threshold. Mechanical and thermal averages over 110 fuel regions agreed within 1e-10 K. Temperatures, densities and cylindrical surfaces of the fuel were updated. Other thermal zones retained the restart values. The calculations used 200 000 histories per cycle with 30 inactive and 270 active cycles. The return used the resulting reactivity, generation time and normalised fuel tallies.

| Field | Multiplication factor | Absolute reactivity (pcm) | Prescribed reactivity (pcm) | Initial power (W) | Returned power (W) |
|---|---:|---:|---:|---:|---:|
| Reference | 1.00062(9) | 61.96 | 0.00 | 2750.0 | 3081.4 |
| B0, 180 s | 1.00078(11) | 77.94 | −3.99 | 2559.9 | 2972.1 |
| B1, 180 s | 1.00083(10) | 82.93 | −3.78 | 2579.7 | 3024.3 |

Parentheses give one standard deviation in the last digits. With zero covariance assumed, the reference-relative changes are 15.98 ± 14.19 and 20.97 ± 13.43 pcm. Their signs are unresolved at two standard uncertainties. The B1 minus B0 result is 4.99 ± 14.84 pcm. The corresponding prescribed difference is 0.21 pcm. The 32- and 64-process reference calculations gave the same printed result and count only once. The separate TEAM calculations took 64.5 to 65.0 s each (mechanics.csv). The 32-process reference, B0 and B1 transport checks took 619.63, 1116.07 and 676.02 s, respectively. The 64-process repeat of the reference took 1166.81 s. The metadata do not establish a common release of all nuclear data tables. See `data/transport.csv`, `data/kdiff.csv`, `data/return.csv` and `data/numerical_provenance.json`.

## Independent time integration from assembled operators

The saved files support the range estimates directly. The figure comparisons also require the inputs described above. For the separate check of time integration, contact Zhenglin Ruan for the reference operator archive (SHA-256 5022b7d45329bd31f5893cc8749c062b6dca38d581e37b043a407dd52c4101a2). The archive covers the original mesh at 20 W/(m K) only. The 40.09 W/(m K) and refined-grid estimates and scores can be reconstructed from the saved data.

Extract the requested archive into a separate directory, for example `../reference_operators/`, so that `L.npz`, `M0.npz`, `M1.npz` and `loads.npz` are in `../reference_operators/operators/` relative to the `analysis/` directory. The archive contains an earlier README and a copy of `replay.py` that matches the script here. Use this README and script. With NumPy and SciPy, run the following examples.

```sh
python replay.py ../reference_operators/operators one.csv B1 0
python replay.py ../reference_operators/operators adjacent.csv B1 45
python replay.py ../reference_operators/operators opposite.csv B1 180
python replay.py ../reference_operators/operators mixed.csv B1 90 --reduction mixed
```

Use -1 for the control. The script propagates an augmented seven-variable kinetics system by a matrix exponential and solves the implicit thermal equation, using the archived matrices and reference state. It writes the power, mean, reactivity, two spatial observables, eight condenser rates and 56 temperature changes every 0.5 s. This tests time integration independently of the THNDYC kinetics routine while sharing the thermal matrix assembly. `data/replay_checks.csv` gives maximum absolute differences from six archived histories. The reference histories for the six comparisons are hs0, hs1, hd1, adj1_pair, opp1_pair and mix21 (all under `data/` with extension `.csv.gz`). The mixed case uses B1 at 90 degrees, with a full reduction at P3 and half the reduction at the second pipe. The underlying solver restarts, full fields and transport installation are separate from the supplement.
