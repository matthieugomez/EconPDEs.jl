# InfinitesimalGenerators

`EconPDEs.jl` and
[`InfinitesimalGenerators.jl`](https://github.com/matthieugomez/InfinitesimalGenerators.jl)
are complementary. `EconPDEs.jl` solves *nonlinear* problems — optimal policies,
equilibrium prices: equations in which drifts, volatilities, or the upwind direction itself
depend on the unknown solution. `InfinitesimalGenerators.jl` solves *linear* problems —
stationary distributions, expectations, tail indices: given a known Markov process, it
builds the generator matrix and works with it directly.

That gives two ways to combine them:

1. **After `pdesolve`.** Once the nonlinear problem is solved, the model reduces to a
   *known* Markov process — the states follow the policy-implied law of motion — and
   `InfinitesimalGenerators.jl` turns it into stationary distributions and expectations.
2. **Instead of `pdesolve`.** Skip the high-level interface and use
   `InfinitesimalGenerators.jl`'s derivative objects to write the nonlinear finite scheme
   yourself, calling the underlying solver directly.

This page shows both on the
[consumption–saving model with two income states](examples/consumption_saving/consumption_saving_two_income.md). The
[HJB tutorial in the InfinitesimalGenerators documentation](https://matthieugomez.github.io/InfinitesimalGenerators.jl/dev/hjb/)
solves the *same model with the same parameters* from the opposite direction — building the
implicit finite-difference method by hand from generator matrices, and ending with
`pdesolve` — so the two pages can be read as mirrors of each other.

## From `pdesolve` to a Markov process

In the two-income model, a household saves in a riskless asset ``a`` while its labor income
switches between ``y_l`` and ``y_h`` as a two-state Poisson process. The model, the grid,
the guess, and the solve are exactly those of the
[example page](examples/consumption_saving/consumption_saving_two_income.md) and are not
repeated here; the only thing that matters is that the equation returns the policy-implied
asset drifts `μla` and `μha` as
[saved objects](pde_function.md#Saving-intermediate-outputs), so that `pdesolve` saves
them on the grid:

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

The solved model is a Markov process on `(a, y)`: income is a two-state Markov chain, and
within each income state assets drift deterministically at the policy-implied rate. This is
exactly what `SwitchingProcess` represents — a `ContinuousTimeMarkovChain` plus one continuous process per
income state, here two `DiffusionProcess`es with zero volatility:

```@example infinitesimal_generators
Z = ContinuousTimeMarkovChain([m.yl, m.yh], [-m.λlh m.λlh; m.λhl -m.λhl])
Xl = DiffusionProcess(as, μla, zeros(length(as)))
Xh = DiffusionProcess(as, μha, zeros(length(as)))
X = SwitchingProcess(Z, [Xl, Xh])
size(X)
```

`generator(X)` is the transition-rate matrix of the discretized process, built with the same
[upwind convention](pde_function.md#Upwinding) `pdesolve` uses (forward differences where
the drift is positive, backward where it is negative, with the same default
[reflecting boundaries](boundary_conditions.md)). That consistency matters below.

### Stationary distribution

The stationary distribution solves the Kolmogorov forward equation — the left null vector of
the generator. `stationary_distribution` returns the probability mass at each grid point,
shaped like the state space:

```@example infinitesimal_generators
g = stationary_distribution(X)
size(g)
```

Column 1 is the distribution of assets among low-income households, column 2 among
high-income households. Dividing the masses by the cell widths gives a density:

```@example infinitesimal_generators
using Plots

Δa = (as[[2:end; end]] .- as[[1; 1:(end - 1)]]) ./ 2
idx = as .<= 10
plot(as[idx], (g ./ Δa)[idx, :];
    label = ["low income" "high income"], xlabel = "assets a", ylabel = "stationary density")
```

Low-income households dissave toward the borrowing limit; high-income households accumulate.
Any moment of the stationary distribution is now a weighted sum:

```@example infinitesimal_generators
cl = result.saved[:cl]
ch = result.saved[:ch]
mean_assets = sum(g .* as)
share_borrowers = sum(g[as .< 0, :])
aggregate_consumption = sum(g .* [cl ch])
aggregate_income = sum(g .* [fill(m.yl, length(as)) fill(m.yh, length(as))]) + m.r * mean_assets
(; mean_assets, share_borrowers, aggregate_consumption, aggregate_income)
```

Aggregate consumption equals aggregate income to machine precision: in the stationary
distribution, average saving ``E[y + ra - c]`` is zero. Getting this identity for free —
rather than up to discretization error — is a consequence of computing the distribution from
the same discretized generator that solved the HJB.

```@example infinitesimal_generators
@assert abs(sum(g) - 1) <= sqrt(eps()) # hide
@assert abs(aggregate_consumption - aggregate_income) <= 1e-6 # hide
nothing # hide
```

The division of labor is deliberate: `EconPDEs.jl` solves the nonlinear policy problem;
`InfinitesimalGenerators.jl` turns the solved law of motion into a linear generator and
computes distributions and expectations under it (see the
[expectations tutorial](https://matthieugomez.github.io/InfinitesimalGenerators.jl/dev/expectations/)
for `feynman_kac`: forecasts, present values, state-dependent discounting).

## Writing the nonlinear finite scheme yourself

`pdesolve` is the high-level interface. It creates the derivative bundle `u`, applies
boundary conditions, assembles the vector residual, builds a sparse Jacobian pattern, and
hands the resulting nonlinear system to [`finiteschemesolve`](api.md). If you
want a lower-level version, you can skip `pdesolve` and construct each derivative yourself
with `InfinitesimalGenerators.jl`'s `FirstDerivative`, writing directly into the residual
array — here for the same two-income model, with the two value functions stored as the
columns of a matrix. (The
[HJB tutorial](https://matthieugomez.github.io/InfinitesimalGenerators.jl/dev/hjb/) in the
InfinitesimalGenerators documentation shows the same construction driving the classic
fixed-``\Delta`` linear iteration of Achdou et al. instead of `finiteschemesolve`.)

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

[`finiteschemesolve`](api.md) is the nonlinear solver underneath `pdesolve`: it takes a
function that fills in the time derivative of the stacked system, with the same sign as in
`pdesolve` (`vt = -(RHS - ρv)`) — here `y` is the matrix whose columns are the two value
functions — and finds the `y` at which it is zero by Newton's method with pseudo-transient
continuation, the algorithm described in
[How `pdesolve` finds the solution](solver.md#How-pdesolve-finds-the-solution). Called on
the hand-written residual, it converges to the same fixed point as the `pdesolve` version:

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

The tradeoff is transparency for bookkeeping: you choose how to construct each derivative
and write directly into the residual array, but you also lose the named derivative bundle,
automatic saving of outputs, multidimensional stencil assembly, and the sparse Jacobian
pattern that `pdesolve` constructs from the local stencil. If you call
`finiteschemesolve` directly, `jac`, `jac_prototype`, and `colorvec` are the lower-level
hooks for supplying the residual Jacobian data yourself.
