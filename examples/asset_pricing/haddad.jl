# # Haddad: concentrated ownership and endogenous volatility
#
# This model prices aggregate consumption under Epstein–Zin preferences. Like the
# long-run-risk model, it has **two** state variables: expected consumption growth ``\mu``
# and consumption variance ``v``, which both follow mean-reverting square-root processes.
#
# Its distinctive feature is *concentrated ownership*. Active investors must hold a levered
# position ``\bar\alpha > 1`` in the risky asset; in exchange, firms pay them a fee equal to
# the productivity ``\lambda`` of active capital. Passive investors choose their risky share
# freely. Investors must be indifferent between the two roles, which determines the risky
# share of passive investors ``\alpha^\star``:
#
# ```math
# \alpha^\star = \bar\alpha - \sqrt{\dfrac{\lambda\,\bar\alpha}{\tfrac12\,\gamma\,\bigl(\sigma_c^2 + \sigma_{p,\mu}^2 + \sigma_{p,v}^2\bigr)}},
# ```
#
# where the volatilities ``\sigma_{p,\mu}`` and ``\sigma_{p,v}`` depend on the derivatives
# of the unknown price–consumption ratio ``p(\mu, v)``. Risk premia and volatility are
# therefore jointly determined: ``\alpha^\star`` determines the price of risk
# ``\kappa=\alpha^\star\gamma\sigma``, and the volatility of returns determines
# ``\alpha^\star``.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Distributions, Plots

Base.@kwdef struct HaddadModel
  ## consumption process parameters
  ## Table 1 of the August 2014 draft, converted from monthly to annual rates: for instance,
  ## κμ = 12 * 0.0212 and vbar = 12 * 0.0079^2. The loading of μ is 5.64 in the table; we read it
  ## as a percentage (νμ = 12 * 0.0564), in line with the 4.4% of Bansal and Yaron (2004).
  μbar::Float64 = 0.0156    # long-run mean of expected consumption growth μ
  vbar::Float64 = 0.00075   # long-run mean of consumption variance v
  κμ::Float64 = 0.254       # mean-reversion speed of μ
  νμ::Float64 = 0.677       # volatility loading of the μ process
  κv::Float64 = 0.157       # mean-reversion speed of v
  νv::Float64 = 0.0036      # volatility loading of the v process

  ## active capital
  αbar::Float64 = 1.2       # levered risky share required of active investors
  ## The draft sets λ to mean consumption growth, but α* is then negative at these parameters.
  ## This value reproduces its Figure 5, where α* = 0.94 at the long-run mean of variance.
  λ::Float64 = 0.00033      # productivity of active capital, equal to the fee paid to active investors

  ## utility parameters
  ρ::Float64 = 0.0156       # rate of time preference (discount rate)
  γ::Float64 = 10.0         # relative risk aversion
  ψ::Float64 = 1.5          # elasticity of intertemporal substitution
end

# We solve the model at its default parameters:

m = HaddadModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the two state variables ``\mu`` and ``v``. It
# spans most of their stationary distributions (Normal for ``\mu``, Gamma for ``v``). No
# boundary condition is needed at ``v = 0``, where the volatility ``\sqrt v`` vanishes.

σ = sqrt(m.νμ^2 * m.vbar / (2 * m.κμ))
μmin = quantile(Normal(m.μbar, σ), 0.001)
μmax = quantile(Normal(m.μbar, σ), 0.999)
μs = range(μmin,  μmax, length = 30)
α = 2 * m.κv * m.vbar / m.νv^2
β = m.νv^2 / (2 * m.κv)
vmin = quantile(Gamma(α, β), 0.001)
vmax = quantile(Gamma(α, β), 0.999)
vs = range(vmin,  vmax, length = 30)
stategrid = (; μ = μs, v = vs)

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the price–consumption ratio ``p``, a
# matrix of ones over the ``(\mu, v)`` grid. The PDE function below refers to ``p`` and its
# finite differences by these names (for instance, `pμ_up`).

guess =   (; p = ones(length(stategrid[:μ]), length(stategrid[:v])))

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.

function (m::HaddadModel)(state::NamedTuple, u::NamedTuple)
  (; μbar, vbar, κμ, νμ, κv, νv, αbar, λ, ρ, γ, ψ) = m
  (; μ, v) = state
  (; p, pμ_up, pμ_down, pv_up, pv_down, pμμ, pvv) = u

  ## drifts and volatilities of consumption, μ, and v
  μc = μ
  σc = sqrt(v)
  μμ = κμ * (μbar - μ)
  σμ = νμ * sqrt(v)
  μv = κv * (vbar - v)

  pμ = (μμ >= 0) ? pμ_up : pμ_down
  pv = (μv >= 0) ? pv_up : pv_down
  σv = νv * sqrt(v)
  σp_Zμ = pμ / p * σμ
  σp_Zv = pv / p * σv
  σp2 = σp_Zμ^2 + σp_Zv^2
  μp = pμ / p * μμ + pv / p * μv + 0.5 * pμμ / p * σμ^2 + 0.5 * pvv / p * σv^2

  ## endogenous risky share α* of passive investors
  αstar = αbar - sqrt(λ * αbar / (0.5 * γ * (σc^2 + σp_Zμ^2 + σp_Zv^2)))
  αstar = clamp(αstar, 0.0, 1.0)

  ## pricing equation for the price–consumption ratio (interest rate and prices of risk substituted out)
  pt = - p * (1 / p - ρ + (1 - 1 / ψ) * (μc - 0.5 * γ * σc^2 * (1 - (αstar - 1)^2)) + μp + (0.5 * (1 / ψ - γ) / (1 - 1 / ψ) + 0.5 * γ * (1 - 1 / ψ) * (αstar - 1)^2) * σp2)
  return (; pt), (; αstar)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess)

# ## The solution
#
# The price–consumption ratio rises with expected growth ``\mu`` and falls with consumption
# variance ``v``, holding the other state near its long-run mean. It rises with growth
# because the elasticity of intertemporal substitution is above one (``\psi>1``): investors
# pay more for the claim when future growth is high. It falls with variance because the risk
# premium rises.
#
# Concentrated ownership amplifies the effect of variance on the risk premium. When variance
# rises, fewer investors choose to be active, so passive investors must hold more of the
# risky asset: ``\alpha^\star`` (saved as `αstar`) rises from about 0.8 to 1 over the grid.
# The price of risk ``\alpha^\star\gamma\sigma`` therefore rises faster than volatility. The
# effect on valuations is small at these parameters: they stay within 0.1% of their level
# under full risk sharing (``\alpha^\star = 1``).

p = result.solution.p
iμ = argmin(abs.(stategrid[:μ] .- m.μbar))
iv = argmin(abs.(stategrid[:v] .- m.vbar))
p1 = plot(stategrid[:μ], p[:, iv]; xlabel = "expected growth μ", ylabel = "price–consumption ratio p", legend = false)
p2 = plot(stategrid[:v], p[iμ, :]; xlabel = "consumption variance v", ylabel = "price–consumption ratio p", legend = false)
plot(p1, p2; layout = (1, 2), size = (800, 300))
