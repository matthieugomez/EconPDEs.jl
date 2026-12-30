# Time-dependent problems

For a time-dependent problem (a transition path, a finite horizon, or a deterministic change
in parameters), pass a strictly increasing time grid as the fourth positional argument:

```julia
τs = range(0, 100, length = 50)
result = pdesolve(pde, stategrid, guess, τs)
```

`pdesolve` solves *backward* over this grid: `guess` is the terminal value at `τs[end]`, and
each interval of `τs` is one implicit time step. The equation and its sign convention are
the same as for a stationary problem (see
[Writing the PDE function](pde_function.md#The-return-value:-one-time-derivative-per-unknown)).

Each solution array gains a trailing time dimension: `result.solution.v[.., i]` is the value
function at time `τs[i]`. Similarly, `result.residual_norm[i]` is the residual of the step
that solves for time `τs[i]` (zero at the terminal time, which is given).

The intervals in `τs` set the time steps, so the options `Δ`, `scale`, `minΔ`, `maxΔ`, and
`max_residual_growth` of stationary problems are not accepted. The options of the inner
nonlinear solve (`inner_maxiters`, `inner_abstol`, and `inner_verbose`) still apply; the
first two default to `maxiters` and `abstol`.

## Time-varying equations

If the equation itself depends on time, define the PDE function with a third argument. For
example, with a deterministic path for productivity:

```julia
function pde(state::NamedTuple, u::NamedTuple, t)
    A_t = A * (1 + 0.1 * exp(-0.05 * t))
    # ... same as the stationary function, with A_t in place of A ...
    return (; vt)
end
```

A PDE function with two arguments applies the same equation at every time. `pdesolve`
detects the three-argument form by checking whether the function accepts the first grid
point and the terminal time, so an annotation such as `t::Float64` works as long as the time
grid contains `Float64` values. A third argument always receives the time, even when it has
a default value (`pdesolve` warns in that case).

## Typical uses

- **Finite-horizon problems.** The terminal value is known (e.g., zero, or a bequest value),
  and the object of interest is the whole path. See
  [Tuckman–Vila](examples/asset_pricing/tuckman_vila.md).
- **Transition dynamics.** Solve the stationary problem first, then use its solution as the
  terminal value of a long time grid.
- **Hard stationary problems.** When the stationary solve fails from a poor guess, solving
  the time-dependent equation over a long horizon can reach the stationary solution more
  gradually.
