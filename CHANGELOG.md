# Changelog

All notable changes to EconPDEs.jl are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/), and the project follows
[semantic versioning](https://semver.org/).

## [3.2.0] — 2026-12-30

### Improvements

- Compute the Jacobian with central rather than one-sided finite differences. The error of
  one-sided differences grew as the grid got finer, until Newton diverged. The Bolton, Chen,
  and Wang example, which failed with 300 grid points or more, now converges with several
  thousand, and the neoclassical growth model with 1,000 points converges in 4 time steps
  instead of 11. Solutions are unchanged. Each Jacobian takes about twice as many
  evaluations of the PDE function.
- `is_algebraic` no longer needs to list every unknown: `is_algebraic = (; p = true)` marks
  only `p` as algebraic.

### Documentation

- Brunnermeier–Sannikov: solve for the price of capital jointly with the two
  wealth–consumption ratios, instead of finding it with a sweep and a root-find inside the
  PDE function. The code is half as long and converges on finer grids. The price of capital
  is closer to its fine-grid limit at 200 points, but the wealth–consumption ratios are
  further from theirs (about 1% where experts have little wealth).
- Haddad: use the calibration of the 2014 draft, with a productivity of active capital that
  reproduces its Figure 5. The risky share of passive investors now varies between 0.8 and 1;
  it used to be zero over most of the grid.
- Wachter: use the paper's distribution of disaster sizes (Barro and Ursua, 2008). The
  wealth–consumption ratio at the long-run mean rises from 57 to 83.
- Give the source of the calibration in the asset-pricing and corporate-finance examples.
- Simplify and shorten the manual, the README, and the text of the examples. Correct the claim
  that the balance sheets of experts respond more to uncertainty when they are weak (Di Tella).
- Explain in the manual how to give values a large time step and prices a small one, which the
  Brunnermeier–Sannikov example now does. Write market-clearing equations with the same sign as
  value functions (`rt = r - r_implied`), so that all time steps are positive.

### Tests

- Test convergence on fine grids.

## [3.1.1] — 2026-12-30

### Changes to Results

- In models with two or more states, `bc` is now stored separately for each state. The
  boundary derivative given for one state used to overwrite those of the other states at
  the corners of the grid, including states left out of `bc`.
- Cross derivatives now use `bc` at the boundary of the grid. They used to treat every
  boundary as reflecting.
- In time-dependent problems, the implicit step that solves for `τs[i]` now evaluates the
  equation at `τs[i]`. It used to evaluate it at the later date `τs[i+1]`, so solutions with
  time-varying coefficients lagged by one step. `residual_norm[i]` now belongs to `τs[i]`,
  and is zero at the terminal date.
- Convergence is now tested on the largest residual across equations. The previous norm
  (the 2-norm divided by the number of equations) shrank with the grid, so fine grids
  stopped early. `residual_norm` and the printed residuals report the new norm. The time
  step still adapts to an average, the root mean square.
- With `lower_bound` or `upper_bound`, the residual is now the distance to the
  complementarity condition. Solves with bounds far from zero, or with a bound that binds
  everywhere, used to report a failure to converge, and a guess that solved the equation
  but violated the bound was returned as converged.
- `inner_abstol` now defaults to `min(abstol, sqrt(eps()))`, so an `abstol` below `sqrt(eps())`
  can be reached. In time-dependent problems, an `inner_abstol` looser than `abstol` sets the
  tolerance used for `converged`.

### Improvements

- State grids must be finite and strictly increasing, with at least two points. A
  decreasing grid used to be accepted and gave wrong derivatives.
- A `DomainError` during a solve (such as the square root of a negative number) now shrinks
  the time step, as `NaN` already did, instead of stopping the solve.
- A PDE function that returns `Inf` at the initial guess is reported like one that returns
  `NaN`, with the equation and the state.
- Integer initial guesses are converted to floating point.
- A PDE function that can be called with both two and three arguments still receives the
  time as its third argument, but now with a warning, because an optional third argument
  may be a parameter.
- Saved objects are matched by name, so branches of the PDE function may return them in
  different orders.
- The monotonicity check no longer warns about algebraic equations or about equations
  relaxed forward (`Δ < 0`), and it runs once per solve with bounds rather than at every
  iteration.

### Documentation

- Correct several examples, which changes their numbers:
  - Tuckman and Vila: use the calibration of the 1991 working paper (the previous
    values did not match it), a wider grid, 200 dates, and upwinding on the drift that
    multiplies `Fz`.
  - Wachter: extend the grid from `λ = 0.1` to `λ = 2`. The wealth–consumption ratio at the
    long-run mean falls from 80 to 57.
  - Campbell and Cochrane: add the missing `σ^2 / 2` in the growth rate of consumption.
  - Brunnermeier and Sannikov: correct the saved second derivative `qxx`.
  - Risky asset: correct the asymptotic condition at the top of the wealth grid, drop `bc`,
    and use the normal distribution of income. Saving is now zero at the borrowing limit.
  - Diffusion income: use the normal rather than the gamma distribution for the income grid.
  - Bolton, Chen, and Wang: interpolate the refinancing point, so the search for the boundary
    slopes converges. The payout boundary moves from 0.233 to 0.206.
- Correct the text of the Haddad, Gomez, He and Krishnamurthy, and Leland examples, and
  remove unused parameters (`ϕ` in `WachterModel`, `ν` in `GomezModel`) and saved objects.
- Correct the solver documentation: step rejection, `max_residual_growth`, `warn`, the sign of
  the residual, the cost of a solve, and the printed output.
- Fix the documentation build, which needs NLsolve in its environment.

### Tests

- Test the Windows build on 64-bit Julia, because a test dependency no longer precompiles
  on 32-bit.

## [3.1.0] — 2026-08-28

### Improvements

- Support NLsolve 5 in addition to NLsolve 4.

## [3.0.1] — 2026-08-17

### Improvements

- A PDE function that returns `NaN` at the initial guess or terminal condition is reported
  with the name of the equation and the values of the state.
- Initial guesses that contain `NaN` or `Inf` are rejected with the name of the unknown.
- `NaN` residuals during a solve now shrink the time step instead of raising an NLsolve
  exception.
- The error for a vector `Δ` of the wrong length points to the `NamedTuple` form.

## [3.0.0] — 2026-07-19

### Breaking Changes

- Revert back to using NLsolve as the default nonlinear solver, selected with
  `alg = :newton` (the default) or `alg = :trust_region`. NonlinearSolve.jl is now
  optional and is no longer exported by EconPDEs; load it explicitly before passing one
  of its algorithm objects. Loading NonlinearSolve activates a package extension, so
  calls such as `alg = NonlinearSolve.TrustRegion()` remain supported.

### Improvements

- `Δ` may now be a `NamedTuple`/`OrderedDict` in `pdesolve` (or a vector in
  `finiteschemesolve`), giving each unknown its own pseudo-time step. The sign of an
  entry sets the direction of that unknown's false transient: positive marches its
  equation backward in time (the value-function convention), negative forward — so
  market-clearing equations written in their natural tâtonnement direction
  (`rt = r_implied - r`) can be relaxed toward equilibrium jointly with the value
  functions, e.g. `Δ = (; pA = Inf, r = -1.0)`. `±Inf` entries disable damping for an
  unknown. The entries fix a relative profile that the continuation scales by one common
  adaptive factor.
- Add a `max_residual_growth = 10.0` guard to the pseudo-transient continuation: an
  accepted implicit step whose stationary residual grows by more than this factor (a
  blowup, or a `NaN`, which counts as infinite growth) is now reverted and retried with
  a smaller time step instead of accepted. The default is deliberately loose — false
  transients may legitimately increase the residual, and rejecting every worsening step
  can deadlock the continuation — so well-behaved solves are unaffected.
- The sign-convention diagnostic now runs per unknown and understands relaxation
  directions: an unknown whose residual-Jacobian diagonal is opposite in sign to its
  pseudo-time step at every grid point is reported by name, with the suggestion to flip
  either its `Δ` entry or its returned time derivative.
- The Gârleanu–Panageas long-run-risk example now solves values and prices jointly with
  a signed per-unknown `Δ` (values backward on a fast clock, prices forward on a damped
  one), replacing the hand-rolled alternation between valuation solves and damped price
  updates. The solve has two stages — a `maxΔ`-capped continuation to a loose tolerance
  followed by one undamped Newton polish — and converges across grid sizes (tested from
  10×5×5 to 100×5×5 and 50×9×9) where both the uncapped continuation and the old
  alternation's damped price iteration degrade.

### Documentation

- Standardize section headings across the example gallery.

## [2.1.0] — 2026-07-10

### Improvements

- Add a three-state Gârleanu–Panageas long-run-risk asset-pricing example. The model
  keeps the interest rate and three prices of risk as algebraic unknown functions and
  alternates between valuation and market-clearing price updates.
- Solver summaries now report the names and sizes of the state-grid dimensions, such as
  `grid x×y×z = 2×3×4`.
- Add `warn = true` to `pdesolve` and `finiteschemesolve`, separating convergence-failure
  warnings from the existing `verbose = true` progress output. Pass `warn = false` when
  failures are expected and the caller checks convergence explicitly.

### Documentation

- Expand the README tutorial to separate the state grid, initial guess, and pointwise PDE
  residual, and add multidimensional and coupled-PDE interface examples.
- Document when to substitute equilibrium prices into an HJB and when to keep them as
  algebraic unknown functions.
- Clarify the numerical role of `Δ`: state the conditions under which `Δ = Inf` gives
  globally convergent Howard policy iteration for a discrete HJB, explain why finite `Δ`
  can help Newton, and qualify the convergence result for related linearized
  pseudo-transient methods.
- Refresh the example explanations and comments throughout the gallery.

### Compatibility

- Fix deprecated result-alias tests on Julia nightly by matching their deprecation
  messages explicitly.

## [2.0.0] — 2026-07-07

### Breaking Changes

#### Migration Map

| 1.x API | 2.0 API | Applies to |
|---|---|---|
| `method = :newton` | `alg = NonlinearSolve.NewtonRaphson()` | `pdesolve`, `finiteschemesolve` |
| `method = :trust_region` | `alg = NonlinearSolve.TrustRegion()` | `pdesolve`, `finiteschemesolve` |
| `iterations` | `maxiters` | `pdesolve`, `finiteschemesolve` |
| `inner_iterations` | `inner_maxiters` | `pdesolve`, `finiteschemesolve` |
| `maxdist` | `abstol` | `pdesolve`, `finiteschemesolve` |
| `innerdist` | `inner_abstol` | `pdesolve`, `finiteschemesolve` |
| `y̲`, `ȳ` | `lower_bound`, `upper_bound` | `pdesolve`, `finiteschemesolve` |
| `J0` | `jac_prototype` | `finiteschemesolve` |
| `result.zero` | `result.solution` (`result.zero` remains as a deprecated alias) | `pdesolve` output |
| `result.optional` | `result.saved` (`result.optional` remains as a deprecated alias) | `pdesolve` output |

Additionally, `result.solution` is now a `NamedTuple` rather than an `OrderedDict`.

#### `pdesolve`

- Keyword change: `method` was removed; use `alg = NonlinearSolve.NewtonRaphson()` or
  another compatible NonlinearSolve algorithm object such as
  `NonlinearSolve.TrustRegion()`.
- Keyword change: `iterations` was renamed to `maxiters`.
- Keyword change: `inner_iterations` was renamed to `inner_maxiters`.
- Keyword change: `maxdist` was renamed to `abstol`.
- Keyword change: `innerdist` was renamed to `inner_abstol` for time-dependent inner
  solves.
- Keyword change: `y̲` was renamed to `lower_bound`.
- Keyword change: `ȳ` was renamed to `upper_bound`.
- Removed keyword: `autodiff`; `pdesolve` uses its sparse stencil Jacobian and colored
  finite differences directly.
- Removed keyword: `reformulation`; bounded solves always use the minmax
  mixed-complementarity residual.
- Removed keyword: `autoscale`.
- Output (`EconPDEResult`): `result.zero` was renamed to `result.solution`.
- Output (`EconPDEResult`): `result.optional` was renamed to `result.saved`.
- Output (`EconPDEResult`): `result.zero` and `result.optional` remain as deprecated
  aliases.
- Output (`EconPDEResult`): `result.solution` and `result.saved` are `NamedTuple`s of arrays.
- Output (`EconPDEResult`): when the PDE saves nothing, `result.saved === NamedTuple()`.
- Output (`EconPDEResult`): time-dependent solutions and saved objects use a trailing time
  dimension, so `result.solution.v[.., i]` is the solution at `τs[i]`.
- Output (`EconPDEResult`): `converged` is a computed property using the stored solver
  tolerance. Tuple destructuring remains `solution, residual_norm, saved = result`.
- Output (`EconPDEResult`): the legacy three-argument constructor was removed.

#### `finiteschemesolve`

- Keyword change: `method` was removed; use `alg = NonlinearSolve.NewtonRaphson()` or
  another compatible NonlinearSolve algorithm object such as
  `NonlinearSolve.TrustRegion()`.
- Keyword change: `J0` was renamed to `jac_prototype`.
- Keyword change: `iterations` was renamed to `maxiters`.
- Keyword change: `inner_iterations` was renamed to `inner_maxiters`.
- Keyword change: `maxdist` was renamed to `abstol`.
- Keyword change: `innerdist` was renamed to `inner_abstol`.
- Keyword change: `y̲` was renamed to `lower_bound`.
- Keyword change: `ȳ` was renamed to `upper_bound`.
- New keyword: `jac` can provide an in-place Jacobian for the stationary residual.
- New keyword: `colorvec` can provide the column coloring of `jac_prototype`; otherwise a
  coloring is computed from the supplied sparsity pattern.
- Removed keyword: `autodiff`; choose AD/linear-solver behavior through the
  NonlinearSolve algorithm object where applicable.
- Removed keyword: `reformulation`; bounded solves always use the minmax
  mixed-complementarity residual.
- Removed keyword: `autoscale`.

#### `EconPDEs`

- `EconPDEs` no longer re-exports `OrderedDict` and no longer depends on
  OrderedCollections.

### Improvements

- `EconPDEs` now exports the `NonlinearSolve` module, so users can write
  `using EconPDEs` and then pass `NonlinearSolve.NewtonRaphson()` or any other compatible
  NonlinearSolve algorithm object.
- Sparse coloring now works for any number of state dimensions.
- `pdesolve` time grids must be strictly increasing, time-dependent PDE methods are
  detected by applicability, stationary-only pseudo-transient step controls are rejected
  when a time grid is supplied, bounds may be `NamedTuple`s keyed like `guess`, and
  convergence failures warn even with `verbose = false`.
- Sparse Jacobian coloring is computed in closed form from the stencil structure
  (coordinate mod 3 in each state dimension, crossed with the unknown index) instead of by
  greedy graph coloring of the assembled pattern.
- Residual evaluation uses a compile-once barrier when a sparsity pattern is available,
  reducing repeated model-solve latency.
- A `PrecompileTools` workload now solves a tiny model during package precompilation,
  caching the model-independent solver machinery.
- Solver output now includes a one-line problem summary, a final convergence summary, and
  clearer rejected-step markers. After a rejected step, `Δ` regrowth is capped at half the
  failed value.
- The Di Tella example no longer needs a hand-tuned initial `Δ`.

## [1.6.0] — 2026-07-03

- Add a documentation site built with Documenter and Literate, with a getting-started guide,
  a reorganized example gallery, solver-diagnostics documentation, and cross-links to
  InfinitesimalGenerators.jl.
- Rename the saved-outputs result field from `optional` to `saved`; `result.optional` remains
  as a backward-compatible alias.
- Add a risky-asset consumption-saving example.
- Allow state-grid dimensions to mix vector containers (e.g. a `range` and a `Vector`).
- Harden the monotonicity diagnostics.

## [1.5.0] — 2026-07-01

- Switch the nonlinear solver backend to `NonlinearSolve.jl` (Newton and trust-region methods).
- Add an opt-in monotonicity diagnostic (`check_monotonicity`) that flags finite-difference
  stencils with the wrong upwind sign in the assembled residual Jacobian.
- Replace the block-banded Jacobian prototypes with explicit sparse local-stencil patterns for
  1D, 2D, and 3D state grids, using FiniteDiff's colored sparse Jacobian path.
- Support bounded mixed-complementarity (optimal-stopping) solves even when no sparse Jacobian
  prototype is available.
- Remove the unused `method = :linearization` path and the direct `BlockArrays` /
  `BlockBandedMatrices` dependencies.
- Add a deterministic neoclassical growth model example and citation metadata (`CITATION.cff`).

## [1.4.0] — 2026-06-22

- Add monotone upwind stencils for second-order cross derivatives.
- Add 3D sparse Jacobian support and 3D boundary conditions.
- Refactor `differentiate` into a single N-dimensional implementation; harden tests and examples.

## [1.3.0] — 2026-03-29

- Fix bugs in the solver, 3D differentiation, and the Wachter example; clarify the sparsity code.

## [1.2.1] — 2025-10-13

- Finish removing the deprecated `SparseDiffTools` dependency.

## [1.2.0] — 2025-10-13

- Remove the deprecated `SparseDiffTools` dependency.
- Add He–Krishnamurthy and Brunnermeier–Sannikov examples and save more intermediate outputs.

## [1.1.1] — 2024-06-17

- Update `BlockBandedMatrices`; add a manual (non-`pdesolve`) example.

## [1.1.0] — 2024-05-28

- Add support for a third state dimension.

## [1.0.3] — 2023-04-02

- Maintenance release.

## [1.0.2] — 2023-03-22

- Add the (later-removed) `:linearization` method and a two-state example; clarify example papers.

## [1.0.1] — 2021-09-13

- Documentation and syntax updates for the NamedTuple interface.

## [1.0.0] — 2021-07-29

- Switch the PDE-function interface to `NamedTuple`s for states, unknowns, and outputs.
- Invert the sign convention of the time derivative and simplify upwinding.

## Earlier (0.x)

See the [git history](https://github.com/matthieugomez/EconPDEs.jl/commits/main) for releases
prior to 1.0.0.
