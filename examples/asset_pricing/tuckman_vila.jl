# # Tuckman–Vila (1992): a finite-horizon problem
#
# So far every model has been stationary. Tuckman–Vila is **time-dependent**: an arbitrageur
# faces holding costs over a finite horizon ``[0, T]``, so the value function ``F(z, \tau)``
# depends on calendar time. `pdesolve` handles this by taking a time grid `τs` as a fourth
# argument and solving **backward** from a terminal condition. The PDE function then takes a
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
# We define the grid, a `NamedTuple` whose key is the state variable (`z`). The grid extends 30
# stationary standard deviations of ``z`` (a mean-reverting Gaussian) on each side of zero. The
# value function grows with ``|z|``, so the default reflecting boundaries are wrong there, but the
# drift ``\mu - \rho z`` that multiplies ``F_z`` when the arbitrageur holds a position points
# inward for large ``|z|``, so boundaries this far out do not affect the solution near zero.
# Because the problem is finite-horizon, we also build a time grid `τs` over ``[0, T]``, which
# `pdesolve` will march backward along.

function initialize_stategrid(m::TuckmanVilaModel; zn = 401)
    zmax = 30 * sqrt(m.σ^2 / (2 * m.ρ))
    (; z = range(-zmax, zmax, length = zn))
end

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` whose key is the unknown function (`F`), which here
# doubles as the terminal condition at `τs[end]`. These names (and the finite differences of
# ``F``, such as `Fz_up`) are what reappear in the equation below. We then build the grid, guess,
# and time grid from the model:

function initialize_guess(m::TuckmanVilaModel, stategrid)
    zn = length(stategrid[:z])
    (; F = zeros(zn))
end

stategrid = initialize_stategrid(m)
guess = initialize_guess(m, stategrid)
τs = range(0, m.T, length = 200)

# ## Defining the PDE
#
# We now write the function encoding the HJB equation. Following the package convention, it
# takes the current `state` (a grid point) and `u` (each unknown together with its
# finite-difference derivatives there) and returns the time derivative of each unknown. Because
# the problem is time-dependent, it also takes a third argument, the time `τ`.
#
# The drift that multiplies ``F_z`` depends on the position: it is ``\mu - \rho z`` once the
# optimal position is substituted in, and ``-\rho z`` without a position. Each case is upwinded on
# the sign of its own drift.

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
# `pdesolve` takes the time grid `τs` as a fourth argument and marches backward from the terminal
# condition (`verbose = false` skips the printout, one line per date):

result = pdesolve(m, stategrid, guess, τs; verbose = false)

# ## The solution
#
# For a time-dependent problem each solution array has a trailing time dimension:
# `result.solution.F[:, i]` is the solution at time `τs[i]` (so `result.solution.F[:, end]`
# is the terminal condition). To make the backward time dimension visible, we fix a
# representative state near ``z = 0`` and plot its value over calendar time. The value
# falls to the terminal condition ``F = 0`` as ``\tau`` approaches ``T``.

zs = stategrid[:z]
z0_index = argmin(abs.(zs))
F_at_z0 = result.solution.F[z0_index, :]
plot(τs, F_at_z0; xlabel = "time τ", ylabel = "value F(z ≈ 0, τ)", legend = false)
