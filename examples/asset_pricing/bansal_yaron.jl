# # Bansal–Yaron (2004): long-run risk (two states)
#
# The long-run-risk model of Bansal and Yaron (2004) has **two** state variables. Expected
# consumption growth ``\mu`` is persistent, and the variance of consumption growth ``v`` is
# stochastic:
#
# ```math
# d\mu = \kappa_\mu(\bar\mu - \mu)\,dt + \nu_\mu\sqrt{v}\,dW_\mu, \qquad
# dv = \kappa_v(\bar v - v)\,dt + \nu_v\sqrt{v}\,dW_v.
# ```
#
# The unknown is the wealth–consumption ratio ``p(\mu, v)`` under Epstein–Zin preferences.
# It solves a nonlinear PDE, in which the terms ``\sigma_\mu^2 p_\mu^2/p`` and
# ``\sigma_v^2 p_v^2/p`` reflect the prices of long-run risk and of variance risk.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Distributions, Plots

Base.@kwdef struct BansalYaronModel
    ## Monthly calibration of Bansal and Yaron (2004), converted to annual rates: for instance,
    ## κμ = 12 * (1 - 0.979), νμ = 12 * 0.044, vbar = 12 * 0.0078^2, and ρ = 12 * (1 - 0.998)
    μbar::Float64 = 0.018    # long-run mean of expected consumption growth
    vbar::Float64 = 0.00073  # long-run mean of consumption variance
    κμ::Float64 = 0.252      # mean-reversion speed of expected growth
    νμ::Float64 = 0.528      # volatility of expected growth
    κv::Float64 = 0.156      # mean-reversion speed of variance
    νv::Float64 = 0.00354    # volatility of variance (vol of vol)
    ρ::Float64 = 0.024       # discount rate
    γ::Float64 = 7.5         # relative risk aversion
    ψ::Float64 = 1.5         # elasticity of intertemporal substitution
end

# We solve the model at its default parameters:

m = BansalYaronModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the two state variables ``\mu`` and ``v``. It
# spans most of their stationary distributions (Normal for ``\mu``, Gamma for ``v``). No
# boundary condition is needed at ``v = 0``, where the volatility ``\sqrt v`` vanishes.

μn, vn = 30, 30
μdistribution = Normal(m.μbar, sqrt(m.νμ^2 * m.vbar / (2 * m.κμ)))
μs = range(quantile(μdistribution, 0.01), quantile(μdistribution, 0.99), length = μn)
νdistribution = Gamma(2 * m.κv * m.vbar / m.νv^2, m.νv^2 / (2 * m.κv))
vs = range(quantile(νdistribution, 0.0), quantile(νdistribution, 0.99), length = vn)
stategrid = (; μ = μs, v = vs)

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the wealth–consumption ratio ``p``, a
# matrix over the ``(\mu, v)`` grid. The PDE function below refers to ``p`` and its finite
# differences by these names (for instance, `pμ_up`).

guess = (; p = ones(μn, vn))

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.

function (m::BansalYaronModel)(state::NamedTuple, u::NamedTuple)
    (; μbar, vbar, κμ, νμ, κv, νv, ρ, γ, ψ) = m
    (; μ, v) = state
    (; p, pμ_up, pμ_down, pv_up, pv_down, pμμ, pvv) = u

    ## drifts and volatilities of consumption, μ and v
    μc = μ
    σc = sqrt(v)
    μμ = κμ * (μbar - μ)
    σμ = νμ * sqrt(v)
    μv = κv * (vbar - v)
    σv = νv * sqrt(v)

    ## upwind each first derivative on the sign of its drift
    pμ = (μμ >= 0) ? pμ_up : pμ_down
    pv = (μv >= 0) ? pv_up : pv_down

    σp_Zμ = pμ / p * σμ
    σp_Zv = pv / p * σv
    σp2 = σp_Zμ^2 + σp_Zv^2
    μp = pμ / p * μμ + pv / p * μv + 0.5 * pμμ / p * σμ^2 + 0.5 * pvv / p * σv^2

    ## market prices of risk
    κ_Zc = γ * σc
    κ_Zμ = -(1 - γ * ψ) / (ψ - 1) * σp_Zμ
    κ_Zv = -(1 - γ * ψ) / (ψ - 1) * σp_Zv

    r = ρ + μc / ψ - (1 + 1 / ψ) / 2 * γ * σc^2 - (γ * ψ - 1) / (2 * (ψ - 1)) * σp2
    pt = -p * (1 / p + μc + μp - r - κ_Zc * σc - κ_Zμ * σp_Zμ - κ_Zv * σp_Zv)
    return (; pt)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess)

# ## The solution
#
# The wealth–consumption ratio increases with expected growth ``\mu`` and falls with
# variance ``v``: investors pay more for the claim when future growth is high, and less when
# consumption is riskier. The plot shows ``p`` over the ``(\mu, v)`` plane.

p = result.solution.p
surface(vs, μs, p; xlabel = "variance v", ylabel = "growth μ", zlabel = "p", colorbar = false, size = (720, 460), left_margin = 8Plots.mm, bottom_margin = 8Plots.mm, right_margin = 6Plots.mm)
