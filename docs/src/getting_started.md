# Getting started

This page solves a first model from beginning to end with the main function of the package,
[`pdesolve`](api.md). A stationary problem needs three ingredients: a **state grid**, an
**initial guess**, and a **PDE function** that encodes the equation at one grid point.

## A first model

The first model is the deterministic neoclassical growth model,

```math
\rho v(k) = \max_c \left\{ \frac{c^{1-\gamma}}{1-\gamma}
    + v'(k) \left(A k^\alpha - \delta k - c\right) \right\},
```

whose first-order condition is ``c = v'(k)^{-1/\gamma}``.

### The state grid and the guess

We start with the grid and the guess, because their names determine the names used
everywhere else. The grid is a `NamedTuple` whose keys are the state variables (here, `k`).
The guess is a `NamedTuple` whose keys are the unknown functions (here, `v`), with one
starting value per grid point. [Grids and guesses](pde_function.md#Grids-and-guesses) gives
the full rules.

```julia
using EconPDEs

const A = 0.5
const α = 0.3
const δ = 0.05
const ρ = 0.05
const γ = 2.0

# Steady-state capital satisfies α A k^(α - 1) = ρ + δ.
kbar = (α * A / (ρ + δ))^(1 / (1 - α))
stategrid = (; k = range(0.1 * kbar, 5.0 * kbar, length = 200))

guess = (; v = [(A * k^α)^(1 - γ) / (1 - γ) / ρ for k in stategrid[:k]])
```

### The PDE function

The PDE function receives the current grid point `state` and a `NamedTuple` `u`, which holds
each unknown and its finite-difference derivatives at that point. The names of the
derivatives combine the unknown, the state, and a direction: `u.vk_up` and `u.vk_down` are
the forward and backward first derivatives of `v` in `k` (see
[Derivative naming](pde_function.md#Derivative-naming)).

The function chooses between these two derivatives by the sign of the drift, which is called
*upwinding*. Here the drift depends on consumption, and consumption depends on the
derivative through the first-order condition. The code therefore tries each direction and
keeps the one whose drift has the matching sign; if neither does, it sets the drift to zero.
The cap `cmax` keeps the first-order condition well defined when a Newton iterate has a
nonpositive marginal value. [Upwinding](pde_function.md#Upwinding) explains why the
direction matters and gives the patterns that cover most models.

```julia
function pde(state::NamedTuple, u::NamedTuple)
    k = state.k
    cmax = 10 * A * k^α

    c_up = u.vk_up > 0 ? min(u.vk_up^(-1 / γ), cmax) : cmax
    μk_up = A * k^α - δ * k - c_up

    if μk_up >= 0
        c, vk, μk = c_up, u.vk_up, μk_up
    else
        c_down = u.vk_down > 0 ? min(u.vk_down^(-1 / γ), cmax) : cmax
        μk_down = A * k^α - δ * k - c_down
        if μk_down <= 0
            c, vk, μk = c_down, u.vk_down, μk_down
        else
            c = A * k^α - δ * k
            vk, μk = c^(-γ), 0.0
        end
    end

    vt = -(c^(1 - γ) / (1 - γ) + μk * vk - ρ * u.v)
    return (; vt)
end
```

The function returns one *time derivative* per unknown, named `Symbol(unknown, :t)` (here,
`vt`). For a stationary equation written as `0 = RHS - ρv`, return `vt = -(RHS - ρv)`. The
minus sign matters, because the iteration diverges with the opposite sign;
[The return value](pde_function.md#The-return-value:-one-time-derivative-per-unknown)
explains why.

### Solving

```julia
result = pdesolve(pde, stategrid, guess)
result.solution.v          # the solved value function, on the grid
result.converged           # whether the solve converged
result.residual_norm       # the largest residual, ≈ 0
```

`pdesolve` returns an [`EconPDEResult`](api.md), with the solved unknowns in
`result.solution`, a `NamedTuple` of arrays. Check `result.converged` before using the
output. [The result](pde_function.md#The-result) describes all the fields.

## Exploring the solution

`result.solution` only holds the solved unknowns. To also store objects computed inside the
PDE function, such as a policy, a drift, or an interest rate, return them in a *second*
`NamedTuple`:

```julia
function pde(state::NamedTuple, u::NamedTuple)
    # ... as above ...
    vt = -(c^(1 - γ) / (1 - γ) + μk * vk - ρ * u.v)
    return (; vt), (; c, μk)
end

result = pdesolve(pde, stategrid, guess)
consumption = result.saved[:c]     # same shape as the grid
```

Each saved object has the same shape as the state grid, so it can be plotted directly
against it. The drift is often the most useful object to save, because it shows where the
state moves and where it stops:

```julia
using Plots
plot(stategrid[:k], result.saved[:c]; xlabel = "k", ylabel = "consumption")
plot(stategrid[:k], result.saved[:μk]; xlabel = "k", ylabel = "capital drift")
```

The saved drift also determines the stationary distribution, because it gives the law of
motion of the state under the optimal policy. The companion package
[InfinitesimalGenerators.jl](https://github.com/matthieugomez/InfinitesimalGenerators.jl)
computes stationary distributions and expectations from this law of motion; see
[InfinitesimalGenerators](infinitesimal_generators.md).

## Where to go next

- [Writing the PDE function](pde_function.md) is the reference for the naming conventions,
  the sign of the return value, and the upwinding patterns.
- [Boundary conditions](boundary_conditions.md),
  [Time-dependent problems](time_dependent.md), and [Solver and troubleshooting](solver.md)
  cover the questions that usually come up after the first model works.
- The **Examples** in the sidebar each solve a model, plot the solution, and explain it
  economically. The first one, [Neoclassical growth](examples/neoclassical_growth.md), is
  the model of this page, written like the other examples.
