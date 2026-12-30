# # Campbell–Cochrane (1999): habit formation
#
# Campbell and Cochrane (1999) explain the equity premium with an external habit. The single
# state is the log surplus consumption ratio ``s = \log\frac{C-X}{C}``, which measures how
# far consumption ``C`` is above the habit ``X``, and which reverts to ``\bar s``. The
# price–consumption ratio ``p(s)`` solves a linear second-order ODE:
#
# ```math
# 0 = 1 + \bigl(\mu + \tfrac12\sigma^2 + \mu_p(s) + \sigma_p(s)\,\sigma - r(s) - \kappa(s)\,(\sigma+\sigma_p(s))\bigr)\, p(s),
# ```
#
# where ``\mu`` is mean log consumption growth. The drift ``\mu_p`` and volatility
# ``\sigma_p`` of the price–consumption ratio, the price of risk ``\kappa``, and the
# riskless rate ``r`` all depend on ``s``.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Plots

Base.@kwdef struct CampbellCochraneModel
    ## Annual values in Table 1 of Campbell and Cochrane (1999). The persistence 0.87 and the
    ## discount factor 0.89 become the continuous-time rates κs ≈ -log(0.87) and ρ ≈ -log(0.89)
    μ::Float64 = 0.0189    # mean log consumption growth
    σ::Float64 = 0.015     # volatility of consumption growth
    γ::Float64 = 2.0       # utility curvature (relative risk aversion)
    ρ::Float64 = 0.116     # discount rate
    κs::Float64 = 0.138    # mean-reversion speed of log surplus consumption ratio
    b::Float64 = 0.0       # sensitivity of riskless rate to surplus ratio (b=0 ⇒ constant r)
end

# We solve the model at its default parameters:

m = CampbellCochraneModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the log surplus consumption ratio ``s``. The
# grid has more points near the upper bound ``s_{\max}``, and extends far into the left
# tail.

function initialize_stategrid(m::CampbellCochraneModel; sn = 1000)
    (; σ, γ, κs, b) = m
    Sbar = σ * sqrt(γ / (κs - b / γ))
    sbar = log(Sbar)
    smax = sbar + 0.5 * (1 - Sbar^2)
    shigh = log.(range(0.0, exp(smax), length = div(sn, 10)))
    slow = range(-300.0, shigh[2], length = sn - div(sn, 10))
    (; s = vcat(slow[1:(end-1)], shigh[2:end]))
end

stategrid = initialize_stategrid(m)

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the price–consumption ratio ``p``,
# with one value per grid point. The PDE function below refers to ``p`` and its finite
# differences by these names (for instance, `ps_up`).

guess = (; p = ones(length(stategrid[:s])))

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.

function (m::CampbellCochraneModel)(state::NamedTuple, u::NamedTuple)
    (; μ, σ, γ, ρ, κs, b) = m
    (; s) = state
    (; p, ps_up, ps_down, pss) = u
    Sbar = σ * sqrt(γ / (κs - b / γ))
    sbar = log(Sbar)
    λ = 1 / Sbar * sqrt(1 - 2 * (s - sbar)) - 1
    μs = -κs * (s - sbar)
    σs = λ * σ
    ## pricing uses the risk-adjusted drift of surplus consumption, not the physical one
    μs_effective = μs + σs * (σ - γ * (σ + σs))
    ps = (μs_effective >= 0) ? ps_up : ps_down
    σp = ps / p * σs
    μp = ps / p * μs + 0.5 * pss / p * σs^2
    κ = γ * (σ + σs)
    r = ρ + γ * μ - (γ * κs - b) / 2 + b * (sbar - s)
    pt = -p * (1 / p + μ + 0.5 * σ^2 + μp + σp * σ - r - κ * (σ + σp))
    return (; pt)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess)

# ## The solution
#
# The price–consumption ratio rises steeply with the surplus consumption ratio ``S = e^s``.
# In good times, consumption is far above the habit, so effective risk aversion and discount
# rates are low, and valuations are high.

Sbar = m.σ * sqrt(m.γ / (m.κs - m.b / m.γ))
sbar = log(Sbar)
ss = stategrid[:s]
mask = ss .>= (sbar - 4)
plot(exp.(ss[mask]), result.solution.p[mask]; xlabel = "surplus consumption ratio S = exp(s)", ylabel = "price–consumption ratio p", legend = false)
