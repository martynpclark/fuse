# SUNDIALS integration in Differentiable FUSE v2

Technical audit and implementation plan · 26 December 2026

## Decision

Add an optional IDA backend for the existing two-store differentiable equations. Start with a standalone Fortran integration test and a shared, repeatable tendency evaluator. Keep backward Euler as the discrete reference. Leave the original physics path alone. The first hydrologic test should integrate storage **and the fluxes used by routing**. A storage-only demonstration can pass while predicting the wrong hydrograph.

Treat IDA initially as a numerical reference and an experimental forward solver. Production use depends on conservation, admissibility, repeatability and cost. IDAS forward sensitivities address a separate scientific question from differentiating the discrete time step specified in the v2 design.

## 1. Scope and reproducibility

| Input | Revision from sidecar | Role |
|---|---|---|
| fuse_sundials.tar.gz | `61c315ae670bfde30a9c67d69e62db94a2b7efd1` | Target. All FUSE line numbers refer to this archive before the separate diff. |
| summa_sundials.tar.gz | `3112a01ea01b94c7bce1b3e4a3aee9c595485089` | Fortran interface and build reference |
| toy_differentiable_model.tar.gz | `86e135a87be8f2a443d101727f0f1e3fa8c1aae2` | Discrete derivative and test reference |

The project design specification matches the copy under `docs/design` byte for byte. The older staging snapshot is outside the target baseline. No SUNDIALS references were found in FUSE src or its CMake configuration. This audit evaluates integration readiness. No source changes were made.

**Baseline reconciliation.** `git apply --check` passed for `fuse_sundials.diff` against the extracted FUSE tree. The reverse check failed. This five-file patch includes the Task 2.8a queue reset and CMake test registration. The archive and patch both omit `test/regression/routing_reset_unit.f90` and `test/regression/routing_reset.R`. Applying it alone leaves a missing test source in a testing-enabled configuration. Recover both files from the matching working tree or use a complete subsequent commit. Retain the archived snapshot as a separate comparison point. Do not attribute a routing reset to a solver change.

Both archives have empty external directories for mizuRoute (28514dea, v3.1.1) and toml-f (28f4601f, v0.5.2). FUSE CMakeLists.txt:22–25 requires both. The audit host lacks CMake, gfortran, nf-config and Rscript. I checked source paths, patch applicability, equation assembly and independent arithmetic. I did not compile Fortran, verify installed SUNDIALS targets, run CTest/R, reproduce a field trajectory or measure speed. The numerical examples below can be rerun with Python alone.

## 2. Where to integrate

Paths below are relative to the FUSE root.

| Location | Current behavior | Integration consequence |
|---|---|---|
| src/prelim/getnumerix.f90:40,67–68,95–123 | Reads method and error control. Optional final 0/1 selects physics, default original. Rejects trailing records. Converts timestep bounds from minutes to days. | Keep physics selection independent. Never append unparsed solver records. |
| src/driver/setup_model_definition.f90:135–181 | Differentiable mode requires fixed implicit Euler (2,0), max step at least the forcing interval and a structural allowlist. | Branch on method for numerical checks only. Retain structural checks. Explicitly reject IDA with original physics. |
| src/runtime/get_time_windows.f90:182 and src/driver/fuse_evaluate.f90:311–312,540–589 | DELTIM in days becomes dt_full. Loads each cell, packs x0, initializes fluxes and derivative scratch, dispatches physics. | Pass the interval explicitly. Nothing in a trial callback may commit to the domain. |
| src/solver_orig/physics_orig.f90:95 and src/runtime/fuse_solve.f90:197–247 | ODE_INT uses bounds, substep aggregation and legacy global storage. | Keep as a separate comparison pathway. Its flux conventions and process options differ. |
| src/physics/physics_diff.f90:43–79 | Updates snow once or applies multiplicative precipitation error. Rejects interception. Calls implicit_solve directly. | Replace only the soil call with dispatch. Keep snow and adjusted precipitation fixed during all soil trials. |
| src/physics/implicit_solve.f90:13–53,219–240 | Private dx_dt unpacks a trial, calls mod_derivs_diff and increments a global counter. Newton uses global DELTIM. | Extract the evaluator and count calls in the backend. Do not call the Newton integrator from IDA. |
| src/physics/mod_derivs_diff.f90:45–61 | Calls seven flux routines then mstate_rhs_diff. Optional J_g switches derivatives on. | Reuse this ordering. Ensure a Jacobian call is correct even without a preceding residual at the same state. |
| src/driver/fuse_evaluate.f90:595–641 | Routes work%step%flux before unpacking x1, writing states, snow, fluxes and network runoff, then collecting statistics. | Return both accepted x1 and interval fluxes before routing. Route exactly once per forcing interval. |

The supported structure is `onestate_1 / unlimpow_2 / arno_x_vic / perc_w2sat / sequential / intflwnone / no_intrcep / multiplc_e`. Start with no snow and bypass routing. Follow with temperature-index snow and gamma delay. In `update_swe_diff.f90:289–336`, the melt cap depends on initial SWE divided by the full interval, and effective input is the area-weighted rain plus melt rate. Calling this routine at Newton trials would advance snow repeatedly. A failed attempt must leave snow and the routing queue unchanged on retry.

## 3. Equations and Jacobian

`src/prelim/assign_stt.f90:28–61` packs U = WATR_1 then L = WATR_2 for these decisions. Assert that order and nState = 2. Use mm, days and mm/day. Let P denote effective precipitation, A saturated area, E upper evaporation, D percolation, B baseflow and Qs = PA. For this structure interflow, both overflow rates and lower evaporation vanish (qinterflow_diff:49, q_misscell_diff:78–79,111–115, evap_lower_diff:68–80).

```text
g₁ = P − Qs − E − D          g₂ = D − B
G  = [ −P Aᵤ − Eᵤ − Dᵤ      0  ]
     [  Dᵤ                  −Bₗ ]
R  = y′ − g                  J_IDA = cj I − G
```

The two hard-coded rows in `src/physics/mstate_rhs_diff.f90:62–72,89–100` match these terms in the interior. The existing backward Euler residual is y − y₀ − Δt g(y), with Jacobian I − Δt G. Pass IDA its supplied cj on every Jacobian call. For the first-order special case cj = 1/Δt, multiplying the IDA matrix by Δt recovers the Euler matrix. Test each column by perturbing y and y′ together along (v, cj v). The nonzero off-diagonal is in row 2, column 1 of G, a useful check for accidental transposition.

| Quantity | Source under src/physics | What to verify |
|---|---|---|
| Qs | qsatexcess_diff.f90:74–104,158 | Differentiate P times saturated area. The state row uses the area derivative directly. |
| E | evap_upper_diff.f90:88–128 | Uses PET and MAXTENS_1, distinct from MAXWATR_1. |
| D | qpercolate_diff.f90:62–94 | Uses PERCRTE and PERCEXP with the smoothed fraction of MAXWATR_1. |
| B | q_baseflow_diff.f90:64–74,101 | QBSAT times (L/MAXWATR_2)^QB_POWR. QBSAT itself depends on parameters through src/prelim/qbsaturatn.f90:30–36. |

### Independent numerical checks

The appendix transcribes the active formulas with illustrative parameters. For 18 states including the tension transition, upper capacity and groundwater above its scale, the maximum absolute error across all four entries of G was as follows.

| Central perturbation (mm) | Maximum absolute difference (1/day) |
|---:|---:|
| 1e−3 | 1.31e−7 |
| 1e−4 | 1.24e−9 |
| 1e−5 | 3.40e−10 |
| 1e−6 | 3.12e−9 |

This checks the mathematics. A compiled test must additionally exercise array initialization, packing, Fortran callbacks and the actual parameter derivation.

## 4. Findings that affect numerical interpretation

**High priority — storage limits are not invariant under the current equations.** With the smoother in `smoothers.f90:58–106`, at U = 0 the smoothed maximum of 1 and 0 exceeds 1. For P = 12 mm/day and AXV_BEXP = 0.4, Qs = −0.000120 mm/day. At U = MAXWATR_1 the smoothed argument is 0.005, so infiltration remains positive. With P = 200, PET = 4 and PERCRTE = 8 mm/day, the appendix gives g₁ = +12.0233 mm/day at capacity. A converged integration can cross that boundary. Smaller timesteps alone cannot resolve this. Record exceedance time, magnitude and mass discrepancy. Fail the physical acceptance check on invalid output. Decide separately whether to revise saturation or add a conservative overflow law with derivatives. Keep the equations unchanged for the reference comparison.

**High priority — the dry-state derivative is inconsistent.** In `smoothers.f90:19–55`, sfrac floors the numerator at zero and dsfrac ignores that floor. The flat branch extends to m/(4C), with m = 1e−4. At C = 60 mm the one-sided numerical slope over 1e−8 mm is zero and dsfrac returns 0.01667 per mm. Correct the active branch in a separately tested patch, specifying the derivative at the kink. Guard fractional powers before evaluation for negative trial L and check zero-base derivatives for the allowed exponents. A recoverable trial-domain error can trigger a smaller step. Invalid inputs or repeated failures need explicit diagnostics.

**High priority — the current fallback can return inconsistent state and flux.** In `implicit_solve.f90:325–356`, a tiny update alone can declare convergence. On failure g_best may refer to an earlier iterate while mutable fluxes reflect the last evaluation. conserve_clamp changes step%state1, yet x1 receives the pre-correction x_try and the driver later unpacks x1 again. Also `fix_ovshoot.f90:138–154` permits L up to 1000 times its scale whereas `conserve_clamp.f90:273–289` caps L at the scale. Do not copy this fallback. Instrument Euler residual, tiny-step exits and fallback counts. Compare solvers separately on clean and failed intervals. Never silently switch methods.

**High priority — repeatability depends on scratch and routing state.** XTRY_2_STR uses module DPARAM for diagnostic partitions (`src/util/xtry_2_str.f90:22,54–55,73–74`). The active flux equations also use work-local parameters. Verify consistent parameter binding. Derivative arrays are initialized once per cell and some routines write only selected entries. Reset soil-owned outputs on each evaluation, preserving snow and EFF_PPT derivatives. Check residual A/B/A, Jacobian-first and two parameter sets interleaved. Avoid a deep copy of the entire work object per call. The single future queue in `fuse_evaluate.f90:192–195,597–600` needs separate per-cell isolation tests. The diff moves zeroing outside allocation in `src/prelim/qtimedelay.f90:80–93`. That addresses same-size reuse between evaluations only.

## 5. Flux integration and water balance

`src/physics_orig/q_overland.f90:67–90` sums surface runoff, both overflows, interflow and baseflow, then delays or bypasses that rate. A final callback can be a rejected trial. Even a perfectly evaluated endpoint is generally the wrong interval mean. For a linear reservoir starting at 100 mm with a 1/day recession coefficient, the exact first-day release is 63.2121 mm. The endpoint rate times one day gives 36.7879 mm.

**Recommended first implementation.** Augment the two soil states with four accumulated depths Z for Qs, E, D and B. Reset Z to zero at each forcing boundary. These are solver-local variables. Keep FUSE nState = 2. For h = (Qs,E,D,B), solve Z′ = h(y) alongside y′ = g(y). The six-by-six Jacobian has upper blocks cj I₂ − G and zero, lower blocks −hᵧ and cj I₄. Use separate absolute tolerances for storage and accumulated depths. The added states participate in error control and can affect step selection. Record the cost. A later IDAS quadrature comparison can quantify this tradeoff.

Return Z/Δt to the four corresponding flux fields, zero the structurally absent rates, retain prepared P, and evaluate endpoint diagnostics separately. Document whether SATAREA is an endpoint diagnostic or a time average. Never divide Qs by zero rainfall to reconstruct it. Review the “instantaneous runoff” label in `src/util/metaoutput.f90:114` when using interval means.

Check both layer balances and their sum before routing, in double precision.

```text
rU = ΔU − (P Δt − Zs − ZE − ZD)
rL = ΔL − (ZD − ZB)
rT = Δ(U+L) − (P Δt − Zs − ZE − ZB)
```

Report signed cumulative error, maximum absolute interval error, sum of absolute errors and any bound violations. Verify the routing queue change separately, including terminal carryover. Add band-weighted SWE to the whole-system balance and use adjusted precipitation. The daily diagnostic in `test/regression/analyze.R:38–55` omits the final interval without a terminal state. Extend it for explicit interval lengths and terminal states. Output conversion in `src/util/varextract.f90:52,88` uses real32, so file precision limits the independent check.

## 6. What to reuse from SUMMA

Paths relative to SUMMA. Engine files are under `build/source/engine`.

| Reference | Reuse or adapt |
|---|---|
| build/CMakeLists.txt:29,70–76,297–300 and build/source/CMakeLists.txt:153–159 | Follow optional discovery and conditional compilation. SUMMA asks for fida_mod_shared and fkinsol_mod_shared. FUSE needs only the IDA path for this design. Verify actual installed targets and transitive serial vector, dense matrix, dense linear solver and context symbols in a link test. |
| summaSolv4ida.f90:94–98,383–427 | Use the context, serial vectors, FIDACreate, user data and callback registration pattern. SUMMA caches context and vectors per thread and creates IDA memory in the solve. Prefer explicit ownership by a FUSE run or worker. |
| eval8summaWithPrime.f90:729–830 and computJacobWithPrime.f90:513–596 | Adapt bind(C), c_funloc, user-data recovery and vector access. Replace SUMMA residual, state indexing and matrix layout with FUSE equations and a dense matrix. |
| tol4ida.f90:56–97 and summaSolv4ida.f90:489–500,812–844 | Reuse the stop-time and controls pattern. Start with scalar relative and component absolute tolerances. Existing Newton update thresholds are not local truncation tolerances. |
| summaSolv4ida.f90:370,531–615,661–681 | SUMMA uses one-step calls, feasibility checks, a first-step right rectangle and subsequent trapezoids, plus root-related reinitialization. Do not import the layer events or assume those flux sums satisfy the FUSE layer balances. |
| summaSolv4ida.f90:725–745,1050 onward | Adapt statistics and error translation. Route all partial setup and integration failures through cleanup. Do not depend on hitting the successful teardown path. |

### Proposed lifecycle

1. Build a backend-specific owner outside ordinary copyable hydrological scratch. Verify working precision (`src/numrec/nrtype.f90:5,13`), index kinds and Fortran module/compiler compatibility. Use a stable user-data target with explicit lifetime. Avoid retaining pointers to temporary arguments or copying owning handles.
2. Prepare forcing and snow once. Bind the cell and parameter data, reset local time to zero, initialize y = (U,L,0,0,0,0) and y′ = (g,h). All six components are differential. Set initial derivatives from the same evaluator.
3. Initialize or reinitialize for each new interval or independent cell. Reset stop time to Δt and enforce explicit step/work limits. Use normal integration to the stop for the augmented prototype. Verify returned time and flag, including stop-time returns. Reset history at forcing discontinuities even when memory is reused.
4. At callbacks, evaluate only trial scratch. Reject nonfinite values and handle valid recoverable errors before fractional powers. Return fatal errors for invalid configuration. Preserve diagnostic context with cell, time, flag, current state, residual and counters. Existing STOP branches must be excluded by validation or converted to propagated errors.
5. On success check admissibility and closure before returning rates and state. On failure leave domain state, output buffers and routing queue unchanged. Collect per-interval steps, residual and Jacobian calls, nonlinear failures and error-test failures before reinitializing. Free IDA memory, linear solver, matrix, vectors and context in ownership order, including failed setup. Test repeated teardown.

## 7. Reviewable patch sequence

Each row is a proposed change. Preserve independent before/after runs and record source, compiler, dependency versions, input configuration and solver controls. No changes to the default physics or numerical method are needed.

| Patch | Files and scope | Evidence for acceptance |
|---|---|---|
| 0. Complete baseline | Reconcile Task 2.8a and both tests. Restore pinned submodules. | Clean CMake build, CTest, native R regression, routing A/B/A with same-size queues. Archive comparison against the previous native baseline. |
| 1. Optional build | Root CMakeLists.txt:16–32,142–145,271–291,348 onward, BUILDING.md and proposed test/regression/ida_smoke.f90. Add FUSE_SUNDIALS default OFF. | OFF succeeds without SUNDIALS. ON runs a standalone linear reservoir with cumulative release, forcing jump, reinitialization and teardown. Absent modules give a clear configure error. No hydrology changes. |
| 2. Shared evaluation | Extract private dx_dt into proposed src/physics/soil_evaluate.f90, retain implicit_solve wrapper and counters. | Unchanged Euler outputs. Compiled RHS and G checks at interior and boundary states, both callback orders, repeat and failure recovery. Isolate any smoother correction in a separate commit. |
| 3. Forward prototype | Proposed src/physics/ida_context.f90 and ida_soil.f90, standalone driver, initially using numerical matrix differences. | Six-variable balance checks for drydown, pulse, constant forcing, intense rain, L above scale and subdaily steps. Explicitly flag physically invalid solutions. |
| 4. Analytical matrix | Add dense callback in ida_soil.f90. | Perturb every column of the augmented residual for multiple cj values. Compare numerical and analytical runs under tolerance refinement. |
| 5. User selection | src/share/model_numerix.f90, src/prelim/getnumerix.f90, src/driver/setup_model_definition.f90, src/physics/physics_diff.f90, src/driver/fuse_evaluate.f90, src/netcdf/def_params.f90 and docs/modes/simulation_setup.md. | Proposed method 5 with adaptive control 1 after confirming downstream compatibility. Methods 0–4 retain meaning. Reject unsupported builds, modes and structures before stepping. Test old files and provenance, including NMETH in src/util/selectmodl.f90:243. |
| 6. End-to-end verification | Extend test/regression/physics_mode.R, analyze.R, output_chunks.R and routing tests. | No change for existing methods in either build. Check snow/no snow, gamma/bypass, chunk boundaries, consecutive evaluations, cell isolation, terminal mass and objective reconstruction. |
| 7. Performance and derivatives | Separate benchmark and sensitivity work after the forward comparison. | Compare matched accuracy, throughput, failure rates and gradients. Keep IDAS opt-in pending its own tests. |

For patch 1, run the following from a complete checkout **after** the new option and test exist. Confirm that CMake actually used the option.

```bash
cmake -S . -B out/ida-off -DCMAKE_BUILD_TYPE=Release -DFUSE_SUNDIALS=OFF
cmake --build out/ida-off --parallel 4
ctest --test-dir out/ida-off --output-on-failure
cmake -S . -B out/ida-on -DCMAKE_BUILD_TYPE=Release -DFUSE_SUNDIALS=ON
cmake --build out/ida-on --parallel 4
ctest --test-dir out/ida-on --output-on-failure
```

Run the existing R harness against each corresponding binary, verifying executable provenance. Use the current native reference, preserving historical references. For IDA use a sequence of tighter tolerances and a separate refined fixed-step integration of the same soil equations. Keep snow, forcing and routing on the original interval during refinement. Compare individual stores, flux depths, peak timing, routed discharge, KGE and RMSE. Require convergence toward the same reference for admissible smooth cases. Report unsupported or failed cases separately. Establish thresholds from measured reference uncertainty and output precision. A coarse daily Euler trajectory is unsuitable as an IDA equality target.

## 8. Sensitivity strategy and proposed design-spec addition

The toy model in `src/model/model.R:99–128,163–171` propagates S⁺ = A S + B and combines inherited and direct runoff derivatives before routing. Reuse the test pattern in `tests/test_oneStep.R`, `test_run_model_derivatives.R`, `test_routing_derivatives.R` and `test_objective_function.R`. Its state dimension and process equations differ from FUSE.

For a converged unconstrained backward Euler step with fixed Δt, solve (I − Δt G) S⁺ = S + Δt gθ. Include forcing and parameter transformations in gθ. Account separately for parameter-dependent initial states, active corrections and any failed-step policy. FUSE allocates df_dPar in src/util/alloc_scratch.f90:71 and has effective-precipitation derivative logic in update_swe_diff.f90:326–336. This is insufficient for a complete soil gθ, flux hθ, routing or objective gradient.

For continuous sensitivities, S′ = G S + gθ and accumulated flux sensitivities satisfy Zθ′ = hᵧ S + hθ. Carry physical sensitivities across forcing boundaries, reset the interval accumulators and their derivatives, and differentiate the routing kernel, queue history and objective. Check parameter perturbation sweeps across solver tolerances. Test smooth periods separately from phase, melt and bound transitions. A continuous sensitivity need not match the derivative of an adaptive algorithm at finite tolerance.

**Suggested text for the design specification**

> The differentiable land equations expose instantaneous tendencies, flux rates and their derivatives through a common evaluator. Each solver returns an accepted end state, interval-integrated fluxes expressed as mean rates for routing, and explicit numerical diagnostics. The fixed-step implicit solver is the reference for discrete sensitivities. Optional IDA integration provides an independent forward solution for tolerance refinement. Any IDAS implementation identifies its gradients as continuous sensitivities and verifies their convergence separately. Solver comparisons hold the hydrological equations, forcing intervals, snow update and routing conventions fixed.

### External interface references

- [SUNDIALS IDA usage](https://sundials.readthedocs.io/en/latest/ida/Usage/index.html) covers residuals, Jacobians, integration controls and returns.
- [SUNDIALS IDAS usage](https://sundials.readthedocs.io/en/latest/idas/Usage/index.html) separates quadrature and sensitivity interfaces. Verify exact Fortran exports against the installed release during patch 1.

## Appendix. Reproducible equation probe

Run with Python 3. All quantities are synthetic. The final two calculations illustrate intense rainfall and the exact linear-reservoir balance.

```python
from math import sqrt, exp
def m(x): return (x+sqrt(x*x+1e-4))/2
def dm(x): return (1+x/sqrt(x*x+1e-4))/2
def frac(x,a): return max(0,a-m(a-x))/a
def df(x,a): return dm(a-x)/a
def evaluate(x,y):
    u=1-x/100
    A=1-m(u)**0.4
    Ax=0.004*m(u)**(-0.6)*dm(u)
    E=4*frac(x,60)
    Ex=4*df(x,60)
    D=8*frac(x,100)**2
    Dx=16*frac(x,100)*df(x,100)
    B=3*(y/200)**1.5
    By=4.5/200*(y/200)**0.5
    return (12*(1-A)-E-D,D-B), ((-12*Ax-Ex-Dx,0),(Dx,-By))
def error(x,y,h):
    g,J=evaluate(x,y)
    return max(abs((evaluate(x+(j==0)*h,y+(j==1)*h)[0][i]-
                    evaluate(x-(j==0)*h,y-(j==1)*h)[0][i])/(2*h)-J[i][j])
               for i in range(2) for j in range(2))
for h in (1e-3,1e-4,1e-5,1e-6):
    print(h,max(error(x,y,h) for x in (1,35,60,90,99.9,100)
                              for y in (1,50,250)))
print('dry',12*(1-m(1)**0.4),df(0,60), (frac(1e-8,60)-frac(0,60))/1e-8)
print('full',evaluate(100,50)[0][0]+(200-12)*m(0)**0.4)
print('linear',100*(1-exp(-1)),100*exp(-1))
```
