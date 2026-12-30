# Solver and troubleshooting

## How `pdesolve` finds the solution

`pdesolve` first turns the PDE into a finite system. It stacks the values of the unknown
functions on the grid into a vector `y`, and replaces derivatives by finite differences.
Evaluating the time-dependent equation at every grid point then gives a system of ordinary
differential equations

```math
\dot y = F(y).
```

Time here is time-to-go, so ``F`` is `RHS - ρv`. The PDE function returns the derivative with
respect to calendar time, which has the opposite sign: `vt = -(RHS - ρv)`.

A stationary solution satisfies ``F(y) = 0``. `pdesolve` finds it by taking implicit time steps
from the initial guess,

```math
\frac{y_{n+1} - y_n}{\Delta} = F(y_{n+1}).
```

Each step is a nonlinear equation in ``y_{n+1}``, solved by Newton's method by default (the
*inner* solve). Equations marked as algebraic, e.g. `is_algebraic = (; p = true)`, have no time-step
term. In a stationary problem, this is equivalent to setting `Δ = Inf` for that unknown.

The step size `Δ` sets how cautious the iteration is. When `Δ` is small, ``y_{n+1}`` stays close
to ``y_n``: the step is safe, but progress is slow. When `Δ` is large, the time-step term becomes
negligible, and the step solves the stationary equation ``F(y) = 0`` directly. `pdesolve`
therefore adapts `Δ` as it goes:

1. Solve one implicit step of size `Δ`.
2. If the inner solve converges, accept the step. Increase `Δ` if the residual falls, and
   decrease it if the residual rises.
3. If the inner solve fails, or if the residual grows by more than a factor
   `max_residual_growth`, reject the step and retry with `Δ/10`. The step after that is capped at
   half of the failed `Δ`, and the cap relaxes with each accepted step.
4. Stop when the residual norm falls below `abstol`.

This scheme comes from computational fluid dynamics, where it is called *pseudo-transient
continuation*; [Kelley and Keyes (1998)](https://doi.org/10.1137/S0036142996304796) give formal
conditions for convergence.

The residual norm in step 4 is the largest residual (in absolute value) across grid points and
unknowns, so that no equation is left unsolved. This norm is also the one printed and returned.
Steps 2 and 3 use the root mean square of the residual instead, because the largest residual can
rise at a single grid point while the solution improves everywhere else. With `lower_bound` or
`upper_bound`, an equation whose bound binds counts as solved.

## Reading the output

With `verbose = true` (the default), `pdesolve` prints the problem, one line per time step, and a
summary. For instance, for the [habit-formation model](examples/asset_pricing/campbell_cochrane.md):

```
Solving for 1 unknown (p) on grid s = 998
Iter TimeStep Residual
---- -------- --------
   1 1.00e+00 1.00e+00
   2 1.12e+01 8.95e-01
   3 2.32e+03 1.03e-02
   4 3.49e+08 5.29e-10
Converged after 4 time steps (91ms)
```

`TimeStep` is the current `Δ`, and `Residual` is the norm of the stationary residual after the
step. When a solve goes well, `Δ` grows geometrically and the residual collapses in the last few
steps.

A `✗` in place of the residual means that the step was **rejected** and is retried with `Δ/10`.
The usual reason is that the inner solve did not converge. Other reasons are given in
parentheses: the model returned `NaN` or left its domain (e.g., the log of a negative number), the
Jacobian is singular, or the residual grew too much. For example, in two different solves:

```
   9 2.00e+00        ✗
   6 4.21e+00        ✗ (residual grew 14.5× > max_residual_growth)
```

With `verbose = false`, a successful solve prints nothing, but a failure still gives a warning with
its likely cause. You can therefore call `pdesolve` inside a loop (e.g., an estimation) without
missing failures. The result also records whether the solve converged:

```
julia> result
EconPDEResult
  solution:      p (998)
  residual_norm: 5.29e-10
  converged:     true (tolerance 1.49e-08)
```

## Why the method works

This section explains what an implicit step does in a linear problem, in an HJB equation, and in an
equilibrium system.

### Upwinding gives a Markov chain

With upwinding, the discretized equation at a grid point is

```math
\rho v_i = u_i + \lambda_i^+ (v_{i+1} - v_i) + \lambda_i^- (v_{i-1} - v_i),
\qquad \lambda_i^\pm = \frac{\mu_i^\pm}{\Delta x} + \frac{\sigma_i^2}{2\Delta x^2} \ge 0.
```

This is the valuation equation of a continuous-time Markov chain on the grid. The drift becomes a
jump intensity in one direction, and the variance a jump intensity in both directions. With a
derivative taken from the wrong side, some ``\lambda`` can be negative, as if a probability were
negative, and the iteration can explode. [The monotonicity diagnostic](#The-monotonicity-diagnostic)
detects this problem.

In numerical analysis, this nonnegativity is called *monotonicity*. A scheme that is monotone,
consistent, and stable converges to the (viscosity) solution of the PDE as the grid is refined
([Barles and Souganidis, 1991](https://doi.org/10.3233/ASY-1991-4305)). The construction of the
chain is the Markov chain approximation method of
[Kushner and Dupuis (2001)](https://doi.org/10.1007/978-1-4613-0007-6).

### Linear problems

Suppose first that the law of motion, the payoff, and the discount rate are given. Then
``F(y) = u + Ay - \rho y``, where ``A`` is the matrix of transition intensities, and an implicit
step is a linear system. Its solution has an exact probabilistic meaning:

```math
y_{n+1}(x) = \mathbb{E}\left[\int_0^T e^{-\rho t}\, u(X_t)\, dt \;+\; e^{-\rho T} y_n(X_T)
\;\middle|\; X_0 = x\right], \qquad T \sim \text{Exponential}(1/\Delta).
```

One step values the payoffs exactly up to a random date with mean `Δ`, and uses the previous iterate
as the continuation value. Each step therefore reduces the error by the average discount factor
``\mathbb{E}[e^{-\rho T}] = 1/(1+\rho\Delta)``, as in value function iteration. The step is stable
for *any* `Δ`, because its matrix is an M-matrix (nonpositive off-diagonal entries and a dominant
diagonal).

An explicit step, ``y_n + \Delta F(y_n)``, is instead one round of value function iteration with a
period of length `Δ`. The grid limits this period (``\Delta \lesssim \Delta x^2/\sigma^2``, the CFL
condition), so convergence is very slow on fine grids.

### HJB equations

An HJB equation adds a policy ``c`` to the linear problem. Let ``A(c)`` denote the matrix of
transition intensities for a given policy. Starting from the value ``V_n``, the implicit step solves
for the new value ``W``:

```math
\frac{W - V_n}{\Delta} =
\max_c \left\{u(c) + A(c)W - \rho W\right\}.
```

This equation is nonlinear because the optimal policy depends on ``W``. Newton's method solves it by
policy iteration. At iterate ``W_k``, let ``c_k`` be the policy that is optimal for ``W_k``. By the
envelope theorem, the derivative of ``c_k`` with respect to ``W_k`` drops from the Jacobian. The
Newton step therefore holds the policy fixed and solves the linear system

```math
\frac{W_{k+1} - V_n}{\Delta} =
u(c_k) + A(c_k) W_{k+1} - \rho W_{k+1}.
```

The policy is then recomputed at ``W_{k+1}``, and so on until convergence.

The semi-implicit method of [Achdou et al. (2022)](https://doi.org/10.1093/restud/rdab002) takes only
the first of these Newton steps: it computes the policy from the old value ``V_n`` and solves one
linear system. `pdesolve` iterates until the policy is optimal for the new value, which can make it
more forgiving with poor guesses or a large `Δ`. The gain in robustness is larger for the
equilibrium systems below.

### Equilibrium systems

In asset-pricing and general-equilibrium models, the equations also involve prices, risk premia,
volatilities, and market clearing. The envelope theorem does not apply to these objects, because they
do not maximize the value function. Holding them fixed within a step would therefore give a
fixed-point iteration rather than Newton's method. `pdesolve` instead differentiates the whole system
and solves all the equations jointly.

These models can be written in two ways. When the interest rate and the prices of risk have simple
closed forms, it is often best to substitute them into the HJB equation and solve the smaller system.
But when prices feed back into drifts, volatilities, or upwind directions, this substitution can make
the PDE much more nonlinear. In that case, keep the prices as unknown functions and add the
market-clearing conditions as equations:

```math
0 = H(V, r, \kappa), \qquad
0 = r - R(V, \partial V), \qquad
0 = \kappa - K(V, \partial V).
```

Market clearing can then hold exactly at every step (`is_algebraic`), or prices can adjust
gradually, which helps when they feed back strongly into values. For a gradual adjustment, write the
price equation as `rt = r - r_implied`, and give one time step per unknown, large for the value
functions and small for the prices, e.g. `Δ = (; v = 100.0, r = 1.0)`. Each step then solves for the
values almost exactly at the current prices, while the prices move only part of the way toward their
implied values.

Two examples use this method:
[Gârleanu–Panageas with long-run risk](examples/asset_pricing/garleanu_panageas_long_run_risk.md),
for the interest rate and three prices of risk, and
[Brunnermeier–Sannikov](examples/asset_pricing/brunnermeier_sannikov.md), for the price of capital.
Simpler one-state models usually do not need it.

### The role of the time step

As `Δ` grows, the solver moves from a stable but slow iteration to a fast local one. In an HJB
equation, a small `Δ` resembles value function iteration, an intermediate `Δ` modified policy
iteration, and `Δ = Inf` is Howard policy iteration. In an equilibrium system, `Δ = Inf` is Newton's
method on the stationary equations.

The same ideas have different names across fields:

| ingredient here | numerical analysis / CFD | discrete-time dynamic programming |
|---|---|---|
| upwind differences | monotone scheme | Markov chain approximation |
| explicit step | forward Euler (CFL-capped) | value function iteration |
| implicit step | backward Euler (stable for all `Δ`) | valuation to a random horizon of mean `Δ` |
| `Δ = Inf` | stationary nonlinear solve (Newton by default) | Howard policy iteration for HJBs; stationary equilibrium equations |
| adaptive `Δ` | pseudo-transient continuation | value iteration morphing into policy iteration or Newton |

The method note in the repository,
[`examples/details.pdf`](https://github.com/matthieugomez/EconPDEs.jl/blob/main/examples/details.pdf),
gives more details and references.

## The Jacobian and the nonlinear solver

Newton's method is affordable here because the Jacobian is sparse. `pdesolve` builds its sparsity
pattern from the finite-difference stencil and computes it by colored central differences. The exact
Newton direction allows much larger steps, so it improves speed as well as robustness.

The inner solves use NLsolve's Newton method by default (`alg = :newton`). The option
`alg = :trust_region` selects its trust-region method, which can help with harder systems.
NonlinearSolve.jl is an optional alternative: load it and pass one of its algorithms, for example:

```julia
using NonlinearSolve
using EconPDEs

result = pdesolve(pde, grid, guess; alg = NonlinearSolve.TrustRegion())
```

The lower-level function [`finiteschemesolve`](api.md) also lets you supply the Jacobian yourself,
through `jac`, `jac_prototype`, and `colorvec`.

## Solver options

For stationary problems, `pdesolve` accepts these keyword arguments (most are passed on to
[`finiteschemesolve`](api.md)). With a time grid `τs`, the spacing of `τs` is the time step,
so `Δ`, `scale`, `minΔ`, `maxΔ`, and `max_residual_growth` are rejected.

| Keyword | Default | Meaning |
|---|---|---|
| `Δ` | `1.0` | initial pseudo-time step; `Inf` = stationary nonlinear solve, no continuation. A `NamedTuple` sets one step per unknown (negative = marched forward) |
| `scale` | `10.0` | growth factor of `Δ` after a successful step |
| `minΔ`, `maxΔ` | `1e-9`, `Inf` | bounds on `Δ`; the solve aborts when `Δ < minΔ` |
| `max_residual_growth` | `10.0` | reject a step that multiplies the root mean square of the residual by more than this factor |
| `maxiters` | `100` | maximum outer iterations |
| `abstol` | `sqrt(eps())` | convergence tolerance on the residual norm (the largest residual in absolute value) |
| `inner_maxiters` | `10` | nonlinear-solver iterations per implicit time step |
| `inner_abstol` | `min(abstol, sqrt(eps()))` | tolerance of the inner nonlinear solve |
| `alg` | `:newton` | NLsolve method (`:newton` or `:trust_region`); after loading NonlinearSolve, its algorithm objects are also accepted |
| `verbose` | `true` | print the problem summary, the iteration table, and a convergence summary; failures warn even when `false` |
| `warn` | `true` | warn when the solve does not converge; pass `false` if you check `result.converged` yourself |
| `lower_bound`, `upper_bound` | `-Inf`, `Inf` | bounds for variational inequalities (see [Optimal stopping](boundary_conditions.md#Optimal-stopping-(free-boundaries))) |
| `is_algebraic` | all `false` | mark equations with no time derivative (static/algebraic conditions), e.g. `(; p = true)` |

## When a solve fails

The usual problems are, roughly in order of likelihood:

1. **The solve diverges immediately (the residual grows from the first step).** Check the
   sign convention: the PDE function must return `vt = -(RHS - ρv)`. `pdesolve` usually
   detects this error and warns. See
   [Writing the PDE function](pde_function.md#The-return-value:-one-time-derivative-per-unknown).
2. **`NaN` or `Inf` at the initial guess.** `pdesolve` throws
   `ArgumentError: the PDE function returns NaN or Inf at the initial guess`, followed by
   the equations and grid points concerned. The PDE function hit an invalid operation, such
   as a division by zero or a marginal value of zero raised to a negative power. (A negative
   marginal value raised to a fractional power throws a `DomainError` instead.) Protect the
   first-order condition against nonpositive derivatives, as the examples do with `cmax`,
   and check that the guess is in the domain of the function.
3. **The residual stalls and `Δ` shrinks until `minΔ`.** This is the typical symptom of a
   non-monotone scheme: an upwind direction chosen with the wrong sign, or a missing
   directional cross derivative. Run with `check_monotonicity = true` (see below). If the
   scheme is monotone, improve the initial guess; the closed form of a simpler model (no
   risk, log utility, no constraint) is usually enough.
4. **The inner solve keeps failing (many `✗` lines).** Try a smaller initial `Δ` (e.g.,
   `1e-2` for systems with several coupled unknowns), a larger `inner_maxiters`, or
   `alg = NonlinearSolve.TrustRegion()` after loading NonlinearSolve.
5. **The solve converges to something economically wrong.** Check that the solution is
   stable when you refine the grid. Then look at the policies at the boundaries, where a
   wrong boundary condition shows up first.
6. **The solve is slow.** With two or more states, most of the time goes into computing and
   factorizing the Jacobian. A better guess reduces the number of steps: solve on a coarse
   grid first, and interpolate the solution onto the fine one. When the guess is already
   close, pass `Δ = Inf` to solve the stationary equation directly.

## The monotonicity diagnostic

With `check_monotonicity = true`, `pdesolve` checks that the assembled scheme is monotone:

```julia
pdesolve(pde, grid, guess; check_monotonicity = true)
```

The check looks at the weights on neighboring grid points in the fully assembled equation,
after policies, risk adjustments, and nonlinear terms are included. Under the
`vt = -(RHS - ρv)` convention, a positive derivative of one equation with respect to a
neighboring value of the same unknown usually means that an `_up` or `_down` derivative was
chosen with the wrong sign. The warning names the unknown, the grid point, the neighbor, and
the derivative that most likely caused it. For an unknown with a negative `Δ`, the wrong
sign is negative; algebraic equations are not checked.

Treat the diagnostic as a debugging aid. In transformed equations or in problems with
endogenous controls, a warning does not prove that the upwind direction is wrong. The
options `monotonicity_tol` (default `1e-6`) and `monotonicity_max_warnings` (default `5`)
set the tolerance and the number of warnings.

A related check always runs, and detects a flipped sign convention. With `vt = -(RHS - ρv)`,
the diagonal of the residual Jacobian is positive: it is the discount rate plus the rates at
which the state leaves the grid point. A diagonal that is negative at **every** grid point
therefore means that the function returned `RHS - ρv`, and `pdesolve` warns on the first
iteration. The check is skipped when `Δ = Inf`, because either sign is then valid.
