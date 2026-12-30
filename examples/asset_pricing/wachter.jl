# # Wachter (2013): time-varying rare-disaster risk
#
# Wachter (2013) asks whether a time-varying probability of rare consumption disasters can
# explain the high mean and volatility of the equity premium. Consumption usually grows
# smoothly, but disasters arrive at the Poisson rate ``\lambda_t`` and multiply consumption
# by a random factor ``e^{Z}`` (with ``Z<0``). The single state is the disaster intensity
# ``\lambda_t``, which follows a mean-reverting square-root process:
#
# ```math
# d\lambda_t = \kappa_\lambda(\bar\lambda - \lambda_t)\,dt + \nu_\lambda\sqrt{\lambda_t}\,dB_t.
# ```
#
# The unknown is the wealth–consumption ratio ``p(\lambda)`` under Epstein–Zin preferences.
# Risk premia and valuations move with ``\lambda``, even though consumption is smooth
# outside disasters.

# ## Defining the model
#
# The size of disasters follows the declines in consumption observed across 22 countries
# between 1870 and 2006 (Barro and Ursúa, 2008). We read their frequencies off Figure 7
# (panel A) of Wachter (2013):

using EconPDEs, Distributions, Plots

declines = range(0.114, 0.669, length = 20)
frequencies = [20, 14, 16, 9, 6, 3, 4, 2, 1, 1, 2, 3, 1, 0, 1, 1, 1, 0, 1, 1]

# The parameters live in a `struct`. They are the annual values of Table I in Wachter (2013), except
# for ``\psi``:

Base.@kwdef struct WachterModel{T<: Distribution}
    ## consumption process parameters
    μ::Float64 = 0.0252     # expected consumption growth outside disasters
    σ::Float64 = 0.02       # volatility of consumption growth

    ## disaster process parameters
    λbar::Float64 = 0.0355  # long-run mean disaster intensity
    κλ::Float64 = 0.08      # mean-reversion speed of disaster intensity
    νλ::Float64 = 0.067     # volatility of disaster intensity
    ZDistribution::T = DiscreteNonParametric(log.(1 .- declines), frequencies ./ sum(frequencies)) # distribution of disaster jump size Z (log consumption drop)

    ## utility parameters
    ρ::Float64 = 0.012      # discount rate
    γ::Float64 = 3.0        # relative risk aversion
    ψ::Float64 = 1.1        # elasticity of intertemporal substitution (the paper uses 1, which makes p constant)
end

# We solve the model at its default parameters:

m = WachterModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the disaster intensity ``\lambda``. It runs
# from zero to far above the long-run mean ``\bar\lambda``, because valuations near
# ``\bar\lambda`` depend on states with a much higher intensity: a shorter grid would
# overstate them. Squaring the grid puts more points near zero. No boundary condition is
# needed at ``\lambda = 0``, where the volatility ``\sqrt\lambda`` vanishes.

function initialize_stategrid(m::WachterModel; λn = 200)
  (; λ = range(0.0, sqrt(2.0), length = λn).^2)
end

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the wealth–consumption ratio ``p``,
# with one value per grid point. The PDE function below refers to ``p`` and its finite
# differences by these names (for instance, `pλ_up`). We then build the grid and the guess
# from the model:

function initialize_guess(m::WachterModel, stategrid)
    λn = length(stategrid[:λ])
    (; p = ones(λn))
end

stategrid = initialize_stategrid(m)
guess = initialize_guess(m, stategrid)

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.

function (m::WachterModel)(state::NamedTuple, u::NamedTuple)
    (; μ, σ, λbar, κλ, νλ, ZDistribution, ρ, γ, ψ) = m
    (; λ) = state
    (; p, pλ_up, pλ_down, pλλ) = u

    ## drift and volatility of λ and p
    μλ = κλ * (λbar - λ)
    σλ = νλ * sqrt(λ)
    ## upwind on the sign of the drift of λ
    pλ = (μλ >= 0) ? pλ_up : pλ_down
    μp = pλ / p * μλ + 0.5 * pλλ / p * σλ^2
    σp_Zλ = pλ / p * σλ

    ## market prices of risk
    κ_Zc = γ * σ
    κ_Zλ = (γ * ψ - 1) / (ψ - 1) * σp_Zλ
    η =  λ * (mgf(ZDistribution, 1) - 1 + mgf(ZDistribution, -γ) - 1 - (mgf(ZDistribution, 1 - γ) - 1))

    ## interest rate
    r = ρ + μ / ψ - (1 + 1 / ψ) / 2 * γ * σ^2 - λ * (mgf(ZDistribution, -γ) - 1) + (1 / ψ - γ) / (1 - γ) * λ * (mgf(ZDistribution, 1 - γ) - 1) - (γ * ψ - 1) / (2 * (ψ - 1)) * σp_Zλ^2

    ## market pricing of the consumption claim
    pt = - p * (1 / p  + μ + μp + λ * (mgf(ZDistribution, 1) - 1) - r - κ_Zc * σ - κ_Zλ * σp_Zλ - η)

    return (; pt)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess)

# ## The solution
#
# The wealth–consumption ratio falls with the disaster intensity, from about 85 at
# ``\lambda = 0`` to 79 at ``\lambda = 0.1``, because the representative agent discounts the
# consumption claim more when a disaster is more likely. We plot the range in which
# ``\lambda`` spends most of its time.

λs = stategrid[:λ]
mask = λs .<= 0.1
plot(λs[mask], result.solution.p[mask]; xlabel = "disaster intensity λ", ylabel = "wealth–consumption ratio p", legend = false)
