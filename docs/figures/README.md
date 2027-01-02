# FUSE figures

## Differentiable FUSE v2 schematic

[fuse_v2_schematic.R](fuse_v2_schematic.R) draws the water balances, snow
elevation bands, two soil stores and unit hydrograph routing. The geometry
is schematic. No model run or input data are needed.

### Reproduce the figure

Use R with Cairo graphics support. The script uses the standard R packages
`grid` and `grDevices`. Install DejaVu Sans to match the headings in the
reference figure. R may substitute fonts if they are unavailable.

From the repository root, run

```sh
Rscript --vanilla docs/figures/fuse_v2_schematic.R
```

From another working directory, pass the full path to the script.
For example, if the repository is in `~/models/fuse`, run

```sh
Rscript --vanilla "$HOME/models/fuse/docs/figures/fuse_v2_schematic.R"
```

### Outputs

The script creates `docs/figures/generated/` beside the script and replaces
these files on each run. Git ignores the generated directory.

| File | Format |
| --- | --- |
| `fuse_v2_schematic.pdf` | Vector figure for the manuscript |
| `fuse_v2_schematic.svg` | Vector figure for editing |
| `fuse_v2_schematic.png` | 600 dpi raster figure |

The figure is 180 mm wide. Edit the drawing in the R script and regenerate
all three formats together.

## TOPMODEL in differentiable FUSE

From the repository root, run

```sh
Rscript --vanilla docs/figures/fuse_topmodel.R
```

The script uses standard R packages and Cairo graphics. It writes
`fuse_topmodel.pdf`, `fuse_topmodel.svg` and `fuse_topmodel.png` (600 dpi)
to the same generated directory as the schematic. No model run is required.

The three illustrative mean log indices (LOGLAMB) share a Weibull shape
of 2, lower bound of 3 and transmissivity exponent of 5 (QB_POWR).
Symbols identify the same example at a mean storage ratio of 1.3 across
the exceedance, local storage and saturated area panels. Local storage
ratios are uncapped diagnostic values. The script checks their area means
by numerical integration before drawing the figure.
