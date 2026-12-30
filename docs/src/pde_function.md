# Writing the PDE function

The PDE function encodes the equation at one grid point, and `pdesolve` assembles these
equations into one nonlinear system. This page is the reference for writing it;
[Getting started](getting_started.md) shows the same conventions on a first model.

Everything in `EconPDEs.jl` is keyed by names. You choose the names of the state variables
and of the unknown functions once, in the grid and the guess. They determine the fields of
`u`, the names of the returned derivatives, and the keys of the result.

## Grids and guesses

The state grid is a `NamedTuple` that maps each state variable to a strictly increasing
`AbstractVector`. The guess is a `NamedTuple` that maps each unknown function to an array of
starting values, with the same shape as the grid:

```julia
stategrid = (; y = range(0.5, 1.5, length = 10), a = range(0.0, 100.0, length = 500))
guess = (; v = [initial_value(y, a) for y in stategrid[:y], a in stategrid[:a]])
```

The vectors of the grid can have different types: for example, one can be a `range` and
another a `Vector`. With `N` state variables, each guess is an `N`-dimensional array, and so
is each solved unknown.

Use the `(; name = value)` form; an `OrderedDict` is also accepted. A plain `Dict` is
rejected because its order is arbitrary, whereas the order of the names determines the
layout of the solution (the first state is the first dimension of the arrays, and so on).

## The function signature

The PDE function must have the form

```julia
pde(state::NamedTuple, u::NamedTuple) -> NamedTuple
```

or `pde(state, u, t)` for a time-dependent equation (see
[Time-dependent problems](time_dependent.md)). The argument `state` gives the current grid
point, with one entry per state variable. The argument `u` gives the value of each unknown
at that point and all the finite-difference derivatives the equation may need. The function
chooses which of these derivatives to use, usually by the sign of a drift (see
[Upwinding](#Upwinding)).

## Derivative naming

The field names of `u` concatenate the name of the unknown, the names of the states, and a
direction where one is needed. If the unknown is `v` and the states are `k` and `l`, then
`u` contains:

| Field | Meaning |
|---|---|
| `v` | value of the unknown at this grid point |
| `vk_up`, `vk_down` | forward and backward first derivatives in `k` |
| `vl_up`, `vl_down` | forward and backward first derivatives in `l` |
| `vkk`, `vll` | own second derivatives (central) |
| `vkl_up`, `vkl_down` | directional cross derivatives, for positive and negative cross-diffusion terms |

There is *no* plain `vk`, because the package never chooses the direction of a first
derivative for you. Cross derivatives use the states in the order of the grid (`vkl_up`, not
`vlk_up`).

With several unknowns, the same rule applies to each one: unknowns `v` and `w` on states `k`
and `l` give fields such as `v`, `vk_up`, `vkl_up`, `w`, `wk_up`, and `wkl_up`.

The examples typically unpack the fields they need at the top of the function:

```julia
(; v, vk_up, vk_down, vkk) = u
```

This syntax is shorthand for `v = u.v; vk_up = u.vk_up; …`. It also unpacks the current grid
point (`(; k, l) = state`) and, when the model is a struct, its parameters (`(; ρ, γ) = m`).
Writing `u.vk_up` directly, as in [Getting started](getting_started.md), is equivalent.

Because names are formed by concatenation, some combinations are ambiguous: states `(k, a)`
with unknowns `(v, vk)` would both generate a field `vka_up`. In this case, `pdesolve`
throws an error asking you to rename.

The derivatives are computed before your function runs. `pdesolve` reads the names of the
states and of the unknowns, and generates a function that fills `u` at every grid point:
one-sided differences for `_up` and `_down`, central differences for second derivatives, and
values just outside the grid at the boundaries (see
[Boundary conditions](boundary_conditions.md)). Your function receives `u` as an ordinary
`NamedTuple` of numbers and picks the ones it needs.

## The return value: one time derivative per unknown

The PDE function must return one *time derivative* per unknown, named `Symbol(unknown, :t)`:
`(; vt)` for one unknown, `(; pAt, pBt)` for two. Write the stationary equation as
`0 = RHS - ρ v` and return `vt = -(RHS - ρ v)`:

```julia
vt = -(c^(1 - γ) / (1 - γ) + μk * vk - ρ * u.v)
return (; vt)
```

The minus sign is the core convention of the package. `pdesolve` finds the stationary
solution by solving the *time-dependent* equation ``\partial_t v = \text{vt}`` backward in
time until the solution stops changing (a *false transient*), and this iteration is stable
only with this sign. If the sign is flipped, the iteration diverges. `pdesolve` detects this
error, because the diagonal of the residual Jacobian is then negative at every grid point,
and warns on the first iteration.

The same convention lets a single PDE function serve both stationary and
[time-dependent problems](time_dependent.md).

## Saving intermediate outputs

To store objects computed inside the PDE function (policies, drifts, prices of risk),
return a second `NamedTuple`:

```julia
return (; vt), (; c, μa, r)
```

Each object in the second `NamedTuple` is evaluated at every grid point and stored in
`result.saved`, as an array with the same shape as the grid.

## The result

`pdesolve` returns an [`EconPDEResult`](api.md) with these fields:

- `solution`: the solved unknowns, a `NamedTuple` of arrays (`result.solution.v`);
- `converged`: whether the residual norm is below the tolerance;
- `residual_norm`: the largest residual (in absolute value) at the solution;
- `saved`: the saved objects, together with the solved unknowns for convenience, or an empty
  `NamedTuple` if the PDE saves nothing.

For a time-dependent problem each array gains a trailing time dimension
(`result.solution.v[.., i]` is the solution at time `τs[i]`), and `residual_norm` is a
vector with one residual norm per time (zero at the terminal time, where the solution is
given).

## Upwinding

For each unknown and each state, `u` gives a forward first derivative (`vk_up`) and a
backward one (`vk_down`). This section explains how to choose between them, and gives three
patterns that cover almost every model.

### Why upwind at all

A finite-difference scheme for an HJB equation converges to the correct (viscosity) solution
when it is *monotone*
([Barles and Souganidis, 1991](https://doi.org/10.3233/ASY-1991-4305)). Loosely, the value
at a grid point must be a weighted average of the values at its neighbors, with nonnegative
weights. For the drift term, this requires taking the derivative *in the direction in which
the state moves*:

- if the drift ``\mu`` is positive, use the forward difference (`_up`);
- if the drift ``\mu`` is negative, use the backward difference (`_down`).

The wrong direction can put a negative weight on a neighbor. The iterates then oscillate,
the residual stalls, or the time step collapses (see
[Solver and troubleshooting](solver.md)). There is only one second derivative `vkk`, because
the weights of a central second difference are always positive.

Monotonicity also has a probabilistic meaning: the weights of a monotone scheme are the jump
rates of a Markov chain on the grid.
[InfinitesimalGenerators.jl](https://matthieugomez.github.io/InfinitesimalGenerators.jl/dev/processes/)
builds this chain, so its [distributions and expectations](infinitesimal_generators.md) are
consistent with the solution.

### Pattern 1: exogenous drift

Upwinding takes one line when the drift does not depend on the solution. For example, for an
income process with drift ``\mu_y = \kappa(\bar y - y)``:

```julia
μy = κ * (ybar - y)
vy = (μy >= 0) ? u.vy_up : u.vy_down
```

### Pattern 2: endogenous drift (consumption-saving)

In a consumption–saving problem, the drift of assets ``\mu_a = y + ra - c`` depends on
consumption. Consumption comes from the first-order condition
``c = (\partial_a v)^{-1/\gamma}``, so it depends on the derivative you are choosing. The
standard solution is to try each direction and to keep the one consistent with its own
drift:

1. Compute `c` from `va_up`. If the implied drift is positive, keep the forward difference.
2. Otherwise, compute `c` from `va_down`. If the implied drift is negative, keep the
   backward difference.
3. Otherwise, the state does not move. Set ``\mu_a = 0``, so that the household consumes
   ``c = y + ra``, and obtain the marginal value from the first-order condition,
   ``v_a = c^{-\gamma}``. This case also applies when the borrowing constraint binds at the
   bottom of the grid.

```julia
c_up = va_up > 0 ? min(va_up^(-1 / γ), cmax) : cmax
μa_up = y + r * a - c_up
if μa_up >= 0
    va, c, μa = va_up, c_up, μa_up
else
    c_down = va_down > 0 ? min(va_down^(-1 / γ), cmax) : cmax
    μa_down = y + r * a - c_down
    if (μa_down <= 0) && (a > amin)
        va, c, μa = va_down, c_down, μa_down
    else
        c = y + r * a
        va, μa = c^(-γ), 0.0
    end
end
```

The code contains two guards:

- `cmax` caps consumption when the marginal value is nonpositive. Newton iterates can take
  such values on the way to the solution. The cap keeps the first-order condition well
  defined there, and it does not affect the solution.
- The condition `a > amin` imposes the **borrowing constraint**. At the limit, a household
  that would like to dissave has a drift of zero (case 3), so no separate boundary condition
  is needed (see [Boundary conditions](boundary_conditions.md)).

The
[consumption–saving examples](examples/consumption_saving/consumption_saving_diffusion_income.md)
use this block.

### Pattern 3: general equilibrium (recompute the direction)

In general-equilibrium models, the drift of the state depends on prices and volatilities,
which themselves depend on the derivatives of the unknowns. The logic is the same as in
Pattern 2, but switching direction now means recomputing the whole block of equilibrium
objects. Compute everything with the `_up` derivatives first; if the resulting drift is
negative, recompute once with the `_down` derivatives:

```julia
pAx, pBx = u.pAx_up, u.pBx_up
iter = 0
@label start
# ... compute σx, prices, and finally the drift μx from pAx, pBx ...
if (iter == 0) && (μx <= 0)
    iter += 1
    pAx, pBx = u.pAx_down, u.pBx_down
    @goto start
end
```

See [Gârleanu–Panageas](examples/asset_pricing/garleanu_panageas.md) for an example.

### Cross derivatives

With two or more states and correlated shocks, the same logic applies to the cross
derivative. `u` gives two versions, `vkl_up` and `vkl_down`. Choose between them by the sign
of the term that multiplies the cross derivative, which is the instantaneous covariance of
the two states:

```julia
vkl = (σk * σl >= 0) ? u.vkl_up : u.vkl_down
```

### Checking your upwinding

Choosing the direction by the sign of the drift guarantees a monotone scheme only for terms
that are linear in the derivative. To check the assembled scheme, pass
`check_monotonicity = true`: `pdesolve` then warns about neighbor weights with the wrong
sign (see [the monotonicity diagnostic](solver.md#The-monotonicity-diagnostic)).
