# PJ1 | Snow sensitivities

For differentiable physics, request derivatives for one evaluation with the optional wantSnowDeriv argument.

```fortran
call fuse_evaluate(xpar, info, work, domain, outputFlag, metricVal, &
                   wantSnowDeriv=.true., ierr=ierr, message=message)
```

For forward runs omit wantSnowDeriv and pass ierr and message by keyword. There is no new configuration switch. The driver starts each requested trajectory with zero SWE sensitivities, including warm-up. The cell history spans forcing chunks. An unsuccessful evaluation must be discarded.

Immediately after `updateSnow` in `physics_diff`, the current cell has these quantities.

| Field | Meaning |
| --- | --- |
| `work%adj%df_dPar(:)%eff_ppt` | Total effective precipitation sensitivity in model parameter order, ready for the soil input term |
| `work%snow%dPptDirect` | Partial derivative at fixed starting SWE, in snow order |
| `work%snow%dPptTotal` | Total derivative including earlier snowfall and melt, in snow order |
| `work%snow%dSweCell(:,iBand,iSpat1,iSpat2)` | End SWE sensitivity in snow order, retained for the next interval |
| `work%snow%sbands(iBand)%var` | Local partials dRain_dPar, dSnow_dPar, dPotMelt_dPar, dMelt_dPar and dMelt_dSWE, plus the propagated dSWE_dParam |

Snow order is MBASE, MFMAX, MFMIN, PXTEMP, OPG, LAPSE, RFERR_MLT. The map `work%snow%parIndex` identifies the corresponding model columns by name. Without snow, only RFERR_MLT is active and its derivative is the unadjusted precipitation. The history has zero bands.

For each band, the derivative of effective precipitation with respect to its starting SWE is the area fraction times dMelt_dSWE. The total melt derivative is dMelt_dPar plus dMelt_dSWE times the incoming SWE sensitivity. At equality choose the snow-limited branch. Incoming SWE sensitivity then passes to liquid input and only the current snowfall contributes to outgoing SWE sensitivity. A positive residual on the potential branch retains its sensitivity regardless of its size. The forward minimum and nonnegative storage guard are unchanged.

For the paper's flux vector read dSnow_dPar, dRain_dPar, dPotMelt_dPar and dMelt_dPar as rows 1 through 4. Read local columns in the order (7, 5, 6, 4, 1, 3, 2) for the paper's parameter order. The model column for each is given by parIndex. Only row 4 has a nonzero starting-storage partial. At exact depletion the selected slope is one-sided. A centered perturbation can split the whole response between two days.

Use the total effective precipitation derivative once in the soil input term. The flux fields are scratch for the current cell and time. Only the SWE history persists for all cells. No time series, soil sensitivities or loss gradient are produced by PJ1.

Run the native test in a serial build with BUILD_TESTING enabled.

```sh
cmake --build cmake-build --target snow_sensitivity_unit
ctest --test-dir cmake-build -R '^snow_sensitivity_unit$' --output-on-failure
```
