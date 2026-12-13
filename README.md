# Data and analysis scripts for paired cooling reductions

**Estimating the azimuthal range of fuel temperature changes under simultaneous cooling reductions at two condensers**

Zhenglin Ruan, Haibing Guo, Zhenghong Li and Hongli Chen

This snapshot contains the authors’ simulation records and analysis scripts for an eight-pipe reactor model. The main comparison tests whether one simulated cooling reduction and eight heat-rate histories can estimate the range of temperature changes across 56 midplane sites for a pair of affected condensers.

## Files

- [Table S2](supplementary_table_s2.csv) gives the results and computational costs of 40 paired transients. One row represents one simulation.
- [Analysis instructions](analysis/README.md) describe the numerical inputs, units, dependencies, steady ring example, checks and optional comparisons. The scripts and numerical files come from the R19 revision.
- [SHA256SUMS](SHA256SUMS) lists every other file in this snapshot. From the repository root, run `sha256sum -c SHA256SUMS` to check the files before generating new output.

## Reproduce the paired estimates

From the repository root, use Python 3 and NumPy. Choose fresh output directories and a new output filename.

```sh
cd analysis
python estimate.py data scores20
python estimate.py data/k40 scores40
python table_s2.py data rebuilt_s2.csv
```

Both scoring commands first export the estimates and then compare them with the direct paired profiles. For estimates alone, add `--predict-only` to either command. The two conductivities are 20 and 40.09 W/(m K). Table S2 uses the archived comparison files.

## Data sources and scope

The simulation data are independent of the separate comparison with the published KRUSTY test. This repository omits the source figure and five files of digitised readings and derived comparisons listed in the [figure-reading instructions](analysis/README.md#reading-the-published-figure). Readers can obtain the paper by [Poston et al. (2020), Fig. 16](https://ntrs.nasa.gov/citations/20205009351) and use the supplied extraction script for that comparison. The digitised values are estimates from a published plot.

The full simulation environment, restart files, transport software, nuclear data and assembled operators are outside this repository. The corresponding author can provide the separate operator archive for time integration on the original grid at 20 W/(m K) on request. Both conductivities can be analysed from the saved profiles here.
