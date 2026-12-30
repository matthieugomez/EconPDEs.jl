# # He–Krishnamurthy (2013): intermediary asset pricing
#
# In He and Krishnamurthy (2013), households cannot hold the risky asset directly. They
# invest through specialist intermediaries, and their equity stake in an intermediary is at
# most a multiple ``m`` of its net worth. The single state ``x`` is the wealth share of
# specialists. When ``x`` is low, the constraint binds, intermediaries can bear less risk,
# and the price of risk rises. The unknown is the wealth–consumption ratio of specialists
# ``p_S``; goods-market clearing then gives the aggregate price–consumption ratio ``p``.

# ## Defining the model
#
# The parameters:

using EconPDEs, Plots

Base.@kwdef struct HeKrishnamurthy
  ## See Table 2—Parameters and Targets
  m::Float64 = 4  # intermediation multiplier
  λ::Float64 = 0.6 # Debt/assets of intermediary sector
  g::Float64 = 0.02 # dividend growth
  σ::Float64 = 0.09 # dividend volatility
  ρ::Float64 = 0.04 # time discount rate
  γ::Float64 = 2.0 # risk aversion specialist
  l::Float64 = 1.84 # labor income ratio
end

# We solve the model at its default parameters:

m = HeKrishnamurthy()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the wealth share of specialists ``x``, on
# ``(0, 1)`` without the endpoints. Raising the grid to the power ``1.5`` puts more points
# near zero, where the intermediation constraint binds.

xn = 100
stategrid =  (; x = range(0, 1, length = xn+2)[2:(end-1)].^1.5)

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the wealth–consumption ratio of
# specialists ``p_S``, equal to one everywhere. The PDE function below refers to ``p_S`` and
# its finite differences by these names (for instance, `pSx_up`).

guess = (; pS = ones(length(stategrid[:x])))

# ## Defining the PDE
#
# We now write the equilibrium conditions as a function. It takes the current grid point
# `state` and the bundle `u` (each unknown and its finite-difference derivatives at that
# point), and it returns the time derivative of each unknown.
#
# Goods-market clearing gives the aggregate price–consumption ratio ``p`` and its
# derivatives in terms of ``p_S``. The volatility of the state ``\sigma_x`` depends on
# prices. The derivative is upwinded on the drift ``\mu_x``: forward differences first, then
# backward ones if the drift turns out to be negative.

function (model::HeKrishnamurthy)(state::NamedTuple, u::NamedTuple)
  ## `m` here is the intermediation multiplier (a model parameter), so the model instance is `model`.
  (; m, λ, g, σ, ρ, γ, l) = model
  (; pS, pSx_up, pSx_down, pSxx) = u
  (; x) = state
  iter = 0
  pSx = pSx_up
  @label start
  ## market clearing for goods gives x / pS + (1 - x) * ρ = (1 + l) / p
  ## This allows to obtain p (and its derivatives) in terms of pS (and its derivatives)
  ## cw is the aggregate consumption-wealth ratio x / pS + (1 - x) * ρ
  cw = x / pS + (1 - x) * ρ
  cwx = 1 / pS - ρ - x / pS^2 * pSx
  cwxx = - 2 / pS^2 * pSx - x / pS^2 * pSxx + 2 * x / pS^3 * pSx^2
  p = (1 + l) / cw
  px = - (1 + l) / cw^2 * cwx
  pxx = - (1 + l) / cw^2 * cwxx + 2 * (1 + l) / cw^3 * cwx^2

  αI = 1 / (1 - λ * (1 - x))
  if x * (1 + m) * αI < 1
    αI = 1 / (x * (1 + m))
  end
  ## we have the usual feedback loop between asset prices and wealth
  ## σx = x * (αI - 1) * (σ + σp)
  σx = x * (αI - 1) * σ / (1 -  x * (αI - 1) * px / p)
  σpS = pSx / pS * σx
  σp = px / p * σx
  σR = σ + σp
  κ = γ * (αI * σR - σpS)
  μx = x * (1 - x) * ((αI - (1 - αI * x) / (1-x)) * κ * σR - 1 / pS + ρ - (αI - (1 - αI * x) / (1 - x)) * σR^2 - l / ((1 - x) * p))
  if (iter == 0) && (μx < 0)
    iter += 1
    pSx = pSx_down
    @goto start
  end
  μpS = pSx / pS * μx + 0.5 * pSxx / pS * σx^2
  μp = px / p * μx + 0.5 * pxx / p * σx^2
  r = 1 / p + g + μp + σ * σp - κ * σR
  σCS = κ / γ
  μCS = (r - ρ) / γ + (1 + 1 / γ) / (2 * γ) * κ^2
  pSt = - pS * (1 / pS + μCS + μpS + σCS * σpS - r - κ * (σCS + σpS))
  μR = r + κ * σR
  σI = αI * σR
  (; pSt), (; pS, p, r, κ, σp, μR, σR, αI, μx, σx, x, px, pxx, σI)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess)

# ## The solution
#
# We saved the price of risk ``\kappa`` on the grid. It is higher when specialists have
# little wealth (low ``x``), because the intermediation constraint binds and the sector can
# absorb little risk.

xs = stategrid[:x]
plot(xs, result.saved.κ; xlabel = "specialists' wealth share x", ylabel = "price of risk κ", legend = false)
