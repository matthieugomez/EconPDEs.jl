# Boundary conditions

Some finite-difference derivatives at the boundary use a *ghost node*, a value just outside
the grid. Second derivatives use one whenever the volatility of the state is nonzero at the
boundary, cross derivatives when the states are also correlated, and first derivatives when
the drift points toward the boundary. This page covers the default value, the `bc` keyword,
and two types of boundaries that are part of the economics: state constraints and free
(optimal-stopping) boundaries.

## The default: reflecting boundaries

By default, the ghost node takes the value of the boundary node, so the first derivative is
zero beyond the boundary (a reflecting boundary). This choice is exact when the state
reflects at the boundary. It is also the natural choice when the boundary is far enough out
that little probability mass reaches it, for instance at the top of an asset grid.

`pdesolve` still applies the *full PDE* at the boundary node, and uses the ghost node only
to build the derivatives. This is noticeably more accurate on coarse grids than replacing
the PDE by the boundary condition.

## The `bc` keyword

To impose a different boundary derivative, pass `bc`, a `NamedTuple` that maps
`Symbol(unknown, state)` to a `(lower, upper)` tuple. The two entries give the value of
`∂v/∂state` at the lower and upper ends of the grid. Both are derivatives with respect to an
increasing state, so the lower entry is *not* the derivative along the outward normal:

```julia
pdesolve(pde, grid, guess; bc = (; va = (0.0, 1.0)))
```

A scalar applies to the whole boundary. With several states, an entry can also be an array
with one derivative per grid point of the boundary (a vector in 2D). You can give entries
for any subset of (unknown, state) pairs, and the others keep the reflecting default. These
boundary derivatives enter the first, second, and cross derivatives of the unknown at the
boundary.

A degenerate boundary needs no condition at all. When the diffusion vanishes and the drift
points inward, as for a square-root process at zero, the PDE at the boundary node only uses
the one-sided derivative toward the interior.

## State constraints (borrowing limits)

Borrowing constraints and other state constraints are usually *part of the PDE* rather than
a `bc` entry. Put the constrained quantity on the state grid, compute the policy inside the
PDE function, and impose the constraint on the drift. At the lower bound, a household that
would like to dissave past the limit has a drift of zero and consumes its income. This is
case 3 of the endogenous-drift pattern in
[Writing the PDE function](pde_function.md#Pattern-2:-endogenous-drift-(consumption-saving)).

Some models instead imply a known derivative at the constraint, for instance from the
first-order condition at zero saving. This derivative can be imposed through `bc`.

See the
[consumption–saving examples](examples/consumption_saving/consumption_saving_diffusion_income.md)
and [Wang–Wang–Yang](examples/consumption_saving/wang_wang_yang.md).

## Optimal stopping (free boundaries)

Optimal stopping problems, such as default, exercise, or exit, are HJB *variational
inequalities*. For a stopping payoff ``S(x)``:

```math
\min\left\{
    \rho v(x) - f(x) - \mu(x) v'(x) - \tfrac{1}{2}\sigma^2(x) v''(x),\;
    v(x) - S(x)
\right\} = 0.
```

Pass the stopping payoff as a *lower bound* on the unknown with the `lower_bound` keyword
(`upper_bound` for upper bounds in minimization problems):

```julia
result = pdesolve(pde, grid, guess; lower_bound = vec(payoff_on_grid))
```

For several unknowns, pass a `NamedTuple` keyed like the initial guess, for example
`lower_bound = (; v = payoff_on_grid, q = -Inf)`. Scalar entries apply to the whole grid;
array entries must match the state-grid shape.

The free boundary is then part of the solution: the bound binds in the stopping region, and
value matching and smooth pasting hold automatically at its edge. Internally, `pdesolve`
solves these problems as mixed complementarity problems, with a min-max reformulation.

See [Leland](examples/corporate_finance/leland.md) for an example (optimal default), and Ben
Moll's [notes on stopping-time problems](https://benjaminmoll.com/codes/) for background.
