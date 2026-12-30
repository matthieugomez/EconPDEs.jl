# InfinitesimalGenerators

`EconPDEs.jl` and
[`InfinitesimalGenerators.jl`](https://github.com/matthieugomez/InfinitesimalGenerators.jl)
are complementary. `EconPDEs.jl` solves *nonlinear* problems, in which drifts, volatilities,
or the upwind direction depend on the unknown solution (optimal policies, equilibrium
prices). `InfinitesimalGenerators.jl` solves *linear* problems (stationary distributions,
expectations, tail indices): given a known Markov process, it builds the generator matrix
and works with it directly.

There are two ways to combine them:

1. **After `pdesolve`.** Once the nonlinear problem is solved, the states follow a *known*
   Markov process, given by the optimal policies. `InfinitesimalGenerators.jl` computes its
   stationary distribution and expectations.
2. **Instead of `pdesolve`.** You can use the derivatives of `InfinitesimalGenerators.jl` to
   write the nonlinear finite-difference scheme yourself, and call the underlying solver
   directly.

This page shows both on the
[consumption–saving model with two income states](examples/consumption_saving/consumption_saving_two_income.md).
The
[HJB tutorial in the InfinitesimalGenerators documentation](https://matthieugomez.github.io/InfinitesimalGenerators.jl/dev/hjb/)
solves the same model with the same parameters in the opposite order: it first builds the
implicit finite-difference method from generator matrices, and ends with `pdesolve`.

## From `pdesolve` to a Markov process

In the two-income model, a household saves in a riskless asset ``a``, and its labor income
switches between ``y_l`` and ``y_h`` as a two-state Poisson process. The model, the grid,
and the guess are those of the
[example page](examples/consumption_saving/consumption_saving_two_income.md). The PDE
function returns the asset drifts `μla` and `μha` as
[saved objects](pde_function.md#Saving-intermediate-outputs), so `pdesolve` saves them on
the grid:

```@setup infinitesimal_generators
import EconPDEs
include(joinpath(pkgdir(EconPDEs), "examples", "consumption_saving", "consumption_saving_two_income.jl"))
```

```@example infinitesimal_generators
using EconPDEs
using InfinitesimalGenerators

result = pdesolve(m, stategrid, guess; verbose = false)
@assert result.residual_norm <= 1e-6 # hide

as = stategrid[:a]
μla = result.saved[:μla]
μha = result.saved[:μha]
nothing # hide
```

The solved model is a Markov process on `(a, y)`: income is a two-state Markov chain, and,
within each income state, assets drift deterministically at the rate implied by the optimal
policy. A `SwitchingProcess` represents such a process. It combines a
`ContinuousTimeMarkovChain` with one continuous process per income state, here two
`DiffusionProcess`es with zero volatility:

```@example infinitesimal_generators
Z = ContinuousTimeMarkovChain([m.yl, m.yh], [-m.λlh m.λlh; m.λhl -m.λhl])
Xl = DiffusionProcess(as, μla, zeros(length(as)))
Xh = DiffusionProcess(as, μha, zeros(length(as)))
X = SwitchingProcess(Z, [Xl, Xh])
size(X)
```

`generator(X)` is the matrix of transition rates of the discretized process. It uses the
same [upwinding](pde_function.md#Upwinding) as the PDE function (forward differences where
the drift is positive, backward differences where it is negative) and the same default
[reflecting boundaries](boundary_conditions.md) as `pdesolve`.

### Stationary distribution

The stationary distribution solves the Kolmogorov forward equation, so it is the left null
vector of the generator. `stationary_distribution` returns the probability mass at each grid
point, in an array with the shape of the state space:

```@example infinitesimal_generators
g = stationary_distribution(X)
size(g)
```

The first column is the distribution of assets among low-income households, and the second
among high-income households. Dividing the masses by the width of each cell gives a density:

```@example infinitesimal_generators
using Plots

Δa = (as[[2:end; end]] .- as[[1; 1:(end - 1)]]) ./ 2
idx = as .<= 10
plot(as[idx], (g ./ Δa)[idx, :];
    label = ["low income" "high income"], xlabel = "assets a", ylabel = "stationary density")
```

Low-income households dissave toward the borrowing limit, whereas high-income households
accumulate assets. Any moment of the stationary distribution is now a weighted sum:

```@example infinitesimal_generators
cl = result.saved[:cl]
ch = result.saved[:ch]
mean_assets = sum(g .* as)
share_borrowers = sum(g[as .< 0, :])
aggregate_consumption = sum(g .* [cl ch])
aggregate_income = sum(g .* [fill(m.yl, length(as)) fill(m.yh, length(as))]) + m.r * mean_assets
(; mean_assets, share_borrowers, aggregate_consumption, aggregate_income)
```

Aggregate consumption equals aggregate income to machine precision, because average saving
``E[y + ra - c]`` is zero in the stationary distribution. This identity holds exactly,
rather than up to a discretization error, because the distribution comes from the same
discretized generator as the solution of the HJB equation.

```@example infinitesimal_generators
@assert abs(sum(g) - 1) <= sqrt(eps()) # hide
@assert abs(aggregate_consumption - aggregate_income) <= 1e-6 # hide
nothing # hide
```

`InfinitesimalGenerators.jl` also computes expectations under the solved law of motion, such
as forecasts and present values, with `feynman_kac` (see the
[expectations tutorial](https://matthieugomez.github.io/InfinitesimalGenerators.jl/dev/expectations/)).

## Writing the nonlinear finite scheme yourself

`pdesolve` creates the bundle of derivatives `u`, applies the boundary conditions, assembles
the residual, builds the sparsity pattern of the Jacobian, and passes the resulting system
to [`finiteschemesolve`](api.md). You can instead construct each derivative yourself, with
`FirstDerivative` from `InfinitesimalGenerators.jl`, and write directly into the residual
array.

Here is this construction for the same two-income model, with the two value functions stored
as the columns of a matrix. (The
[HJB tutorial](https://matthieugomez.github.io/InfinitesimalGenerators.jl/dev/hjb/) in the
InfinitesimalGenerators documentation uses it with the fixed-``\Delta`` linear iteration of
Achdou et al. (2022) instead of `finiteschemesolve`.)

```@example infinitesimal_generators
function two_income_residual!(vt, m, as, v)
    (; yl, yh, λlh, λhl, r, ρ, γ, amin) = m
    for (j, y, λ) in ((1, yl, λlh), (2, yh, λhl))
        k = 3 - j
        va_up = FirstDerivative(as, view(v, :, j); direction = :forward, bc = (0, 0))
        va_down = FirstDerivative(as, view(v, :, j); direction = :backward, bc = (0, 0))
        for i in eachindex(as)
            a = as[i]
            # Guard the policy implied by the FOC; Newton can try nonpositive marginal values.
            cmax = 100.0 * (y + r * max(a, 0.0))
            c_up = va_up[i] > 0 ? min(va_up[i]^(-1 / γ), cmax) : cmax
            μa_up = y + r * a - c_up
            if μa_up >= 0.0
                va, c, μa = va_up[i], c_up, μa_up
            else
                c_down = va_down[i] > 0 ? min(va_down[i]^(-1 / γ), cmax) : cmax
                μa_down = y + r * a - c_down
                if μa_down <= 0.0 && a > amin
                    va, c, μa = va_down[i], c_down, μa_down
                else
                    c = y + r * a          # borrowing constraint binds: drift is zero
                    μa = 0.0
                    va = c^(-γ)
                end
            end
            vt[i, j] = -(c^(1 - γ) / (1 - γ) + μa * va + λ * (v[i, k] - v[i, j]) - ρ * v[i, j])
        end
    end
    return vt
end
nothing # hide
```

[`finiteschemesolve`](api.md) is the nonlinear solver underneath `pdesolve` (see
[How `pdesolve` finds the solution](solver.md#How-pdesolve-finds-the-solution)). It takes a
function that fills in the time derivative of the system, with the same sign as in
`pdesolve` (`vt = -(RHS - ρv)`), and finds the array `y` at which this derivative is zero.
Here `y` is the matrix whose columns are the two value functions. The solution is the same
as with `pdesolve`:

```@example infinitesimal_generators
v, residual_norm = finiteschemesolve(
    (ydot, y) -> two_income_residual!(ydot, m, as, y),
    [guess.vl guess.vh];
    verbose = false,
)

maximum(abs, v .- [result.solution.vl result.solution.vh])
```

```@example infinitesimal_generators
@assert residual_norm <= 1e-6 # hide
@assert maximum(abs, v .- [result.solution.vl result.solution.vh]) <= 1e-6 # hide
nothing # hide
```

This version gives you full control over each derivative. In exchange, you lose the named
derivatives, the automatic saving of outputs, the stencils for several states, and the
sparsity pattern of the Jacobian. To supply the Jacobian yourself, use the options `jac`,
`jac_prototype`, and `colorvec` of `finiteschemesolve`.
