# # Tuckman–Vila (1992): arbitrage with holding costs
#
# In Tuckman and Vila (1992), an arbitrageur faces holding costs over a finite horizon
# ``[0, T]``. Unlike the other examples, this one is **time-dependent**: the value function
# ``F(z, \tau)`` depends on calendar time. `pdesolve` takes a time grid `τs` as a fourth
# argument and solves **backward** from a terminal condition, and the PDE function takes a
# third argument `τ`:
#
# ```math
# \partial_\tau F + \max_i\Bigl\{ (\mu + \sigma^2 F_z)\, a i - \tfrac12 \sigma^2 (a i)^2 \Bigr\}
#   - \rho z F_z + \tfrac12 \sigma^2 (F_{zz} - F_z^2) = 0.
# ```

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Plots

Base.@kwdef struct TuckmanVilaModel
    ## Annual values in the 1991 working paper; ρ and σ are estimated on monthly data (Table II)
    c::Float64 = 0.006    # holding cost per unit of time
    r::Float64 = 0.09     # risk-free rate
    ρ::Float64 = 5.42     # mean-reversion speed of the state z
    σ::Float64 = 0.88     # volatility of the state z
    a::Float64 = 1.0      # absolute risk aversion of the arbitrageur
    T::Float64 = 5.0      # horizon (maturity of the bonds)
end

# We solve the model at its default parameters:

m = TuckmanVilaModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the state variable ``z``, a mean-reverting
# Gaussian process. It extends 30 stationary standard deviations on each side of zero. The
# value function grows with ``|z|``, so the default reflecting boundaries are wrong there.
# But when the arbitrageur holds a position, the drift that multiplies ``F_z``,
# ``\mu - \rho z``, points inward for large ``|z|``, so boundaries this far out do not
# affect the solution near zero.
#
# We also build a time grid `τs` over ``[0, T]``, along which `pdesolve` solves backward.

function initialize_stategrid(m::TuckmanVilaModel; zn = 401)
    zmax = 30 * sqrt(m.σ^2 / (2 * m.ρ))
    (; z = range(-zmax, zmax, length = zn))
end

# ## Defining an initial guess
#
# We define the guess, a `NamedTuple` keyed by the unknown ``F``. In a time-dependent
# problem, it is the terminal condition at `τs[end]`. The PDE function below refers to ``F``
# and its finite differences by these names (for instance, `Fz_up`). We then build the grid,
# the guess, and the time grid from the model:

function initialize_guess(m::TuckmanVilaModel, stategrid)
    zn = length(stategrid[:z])
    (; F = zeros(zn))
end

stategrid = initialize_stategrid(m)
guess = initialize_guess(m, stategrid)
τs = range(0, m.T, length = 200)

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown. Since the problem is time-dependent, it also
# takes the time `τ`.
#
# The drift that multiplies ``F_z`` depends on the position: it is ``\mu - \rho z`` at the
# optimal position, and ``-\rho z`` without a position. Each case is upwinded on the sign of
# its own drift.

function (m::TuckmanVilaModel)(state::NamedTuple, u::NamedTuple, τ::Number)
    (; c, r, ρ, σ, a, T) = m
    (; z) = state
    (; F, Fz_up, Fz_down, Fzz) = u
    ϕ = z * (1 + z^2)^(-1 / 2)
    ϕz = (1 + z^2)^(-3 / 2)
    ϕzz = -3 * z * (1 + z^2)^(-5 / 2)
    sτ = c / r * (1 - exp(-r * (T - τ)))
    μL = ρ * z - 0.5 * σ^2 * ϕzz / ϕz + c / sτ * (ϕ - 1) / ϕz
    FzL = (μL - ρ * z >= 0) ? Fz_up : Fz_down
    iL = 1 / a * (μL / σ^2 + FzL)
    μS = ρ * z - 0.5 * σ^2 * ϕzz / ϕz + c / sτ * (ϕ + 1) / ϕz
    FzS = (μS - ρ * z >= 0) ? Fz_up : Fz_down
    iS = 1 / a * (μS / σ^2 + FzS)
    μ, i, Fz = 0.0, 0.0, (z <= 0) ? Fz_up : Fz_down
    if iL > 0
        i, μ, Fz = iL, μL, FzL
    elseif iS < 0
        i, μ, Fz = iS, μS, FzS
    end
    Ft = -((μ + σ^2 * Fz) * a * i - 0.5 * σ^2 * (a * i)^2 - ρ * z * Fz + 0.5 * σ^2 * (Fzz - Fz^2))
    return (; Ft)
end

# ## Solving the model
#
# `pdesolve` takes the time grid `τs` as a fourth argument, and solves backward from the
# terminal condition (`verbose = false` skips the printout, one line per date):

result = pdesolve(m, stategrid, guess, τs; verbose = false)

# ## The solution
#
# Each solution array has a trailing time dimension: `result.solution.F[:, i]` is the
# solution at time `τs[i]`, and `result.solution.F[:, end]` is the terminal condition. We
# plot the value near ``z = 0`` over time. It falls to the terminal value ``F = 0`` as
# ``\tau`` approaches ``T``.

zs = stategrid[:z]
z0_index = argmin(abs.(zs))
F_at_z0 = result.solution.F[z0_index, :]
plot(τs, F_at_z0; xlabel = "time τ", ylabel = "value F(z ≈ 0, τ)", legend = false)
