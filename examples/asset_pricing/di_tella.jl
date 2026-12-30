# # Di Tella (2017): uncertainty shocks and balance-sheet recessions
#
# Di Tella (2017) studies how uncertainty shocks affect the balance sheets of the financial
# sector. Experts and households have recursive preferences, and moral hazard forces experts
# to bear idiosyncratic risk. There are **two** states: the wealth share of experts ``x``,
# and the level of idiosyncratic risk ``\nu``, which is hit by uncertainty shocks.
#
# Three functions are solved jointly: ``p_A`` and ``p_B``, which are the wealth–consumption
# ratios of experts and households, and the price of capital ``p``. The price has no time
# derivative in the system: it is given by market clearing, an algebraic equation
# (`is_algebraic`).

# ## Defining the model
#
# The parameters:

using EconPDEs, Plots, Printf

Base.@kwdef struct DiTellaModel
  ## Utility Function
  γ::Float64 = 5.0        # relative risk aversion
  ψ::Float64 = 2.0        # elasticity of intertemporal substitution
  ρ::Float64 = 0.0665     # rate of time preference (discount rate)
  τ::Float64 = 1.15       # transition rate between experts and households

  ## Technology
  A::Float64 = 54.0       # investment adjustment-cost parameter calibrated to the paper targets
  δ::Float64 = 0.05       # depreciation rate in the investment technology
  B::Float64 = (0.20 - A * (0.02 + δ)^2) / (0.02 + δ)  # matches i(0.02) = 0.20
  σ::Float64 = 0.0125     # aggregate (fundamental) volatility of capital

  ## MoralHazard
  ϕ::Float64 = 0.2        # moral-hazard idiosyncratic-risk retention parameter

  ## Idiosyncratic
  νbar::Float64 = 0.25    # long-run mean of idiosyncratic risk state ν
  κν::Float64 = 1.38      # mean-reversion speed of ν (uncertainty process)
  σνbar::Float64 = -0.17  # volatility loading of the ν process
end

# The parameters are those of the paper. The investment technology is
# ``i(g)=A(g+\delta)^2+B(g+\delta)`` with ``\delta=0.05``. The values of ``A`` and ``B`` are
# such that, near ``x=0.10`` and ``\nu=0.25``, the solution matches the paper's targets for
# growth, ``g \simeq 0.02``, and investment, ``i \simeq 0.20``. We solve the model at these
# parameters:

m = DiTellaModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the wealth share of experts ``x`` and
# idiosyncratic risk ``\nu``. The range of ``\nu`` is that of Figure 1 in Di Tella (2017),
# and the grid includes the values shown there: ``x=0.05,0.10,0.20`` and
# ``\nu=0.10,0.25,0.60``.

function initialize_stategrid(m::DiTellaModel; xn = 30, νn = 30)
  xs = sort(unique(vcat(collect(range(0.01, 0.99, length = xn)), [0.05, 0.10, 0.20])))
  νs = sort(unique(vcat(collect(range(0.01, 1.00, length = νn)), [0.10, 0.25, 0.60])))
  (; x = xs, ν = νs)
end

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the three unknowns ``p_A``, ``p_B``,
# and ``p``, each constant over the grid. The consumption rates of the two agents are
# `1 / pA` and `1 / pB`, and the measure of relative investment opportunities in Di Tella
# (2017) is ``Q = (p_A/p_B)^{1/(\psi-1)}``. The PDE function below refers to the unknowns
# and their finite differences by these names (for instance, `pAx_up`).

function initialize_guess(m::DiTellaModel, stategrid)
  xn = length(stategrid[:x])
  νn = length(stategrid[:ν])
  (; pA = ones(xn, νn), pB = ones(xn, νn), p = ones(xn, νn))
end

# We build the grid and the guess at these parameters:

stategrid = initialize_stategrid(m)
guess = initialize_guess(m, stategrid)

# ## Defining the PDE
#
# We now write the equilibrium conditions as a function. It takes the current grid point
# `state` and the bundle `u` (each unknown and its finite-difference derivatives at that
# point), and it returns the time derivative of each unknown.
#
# The first derivatives are upwinded on the sign of the two drifts, and the cross derivative
# on the sign of the covariance between ``x`` and ``\nu``.

function (m::DiTellaModel)(state::NamedTuple, u::NamedTuple)
  (; γ, ψ, ρ, τ, A, δ, B, σ, ϕ, νbar, κν, σνbar) = m
  (; x, ν) = state
  (; pA, pAx_up, pAx_down, pAν_up, pAν_down, pAxx, pAxν_up, pAxν_down, pAνν, pB, pBx_up, pBx_down, pBν_up, pBν_down, pBxx, pBxν_up, pBxν_down, pBνν, p, px_up, px_down, pν_up, pν_down, pxx, pxν_up, pxν_down, pνν) = u

  ## drift and volatility of state variable ν
  q = (p - B) / (2 * A)
  g = q - δ
  i = A * q^2 + B * q
  μν = κν * (νbar - ν)
  σν = σνbar * sqrt(ν)
  pAν = (μν >= 0) ? pAν_up : pAν_down
  pBν = (μν >= 0) ? pBν_up : pBν_down
  pν = (μν >= 0) ? pν_up : pν_down

  pAx, pBx, px = pAx_up, pBx_up, px_up
  h = x * (1 - x) * (1 - γ) / (γ * (ψ - 1))
  iter = 0
  @label start
  σX = h * (pAν / pA - pBν / pB) * σν / (1 - h * (pAx / pA - pBx / pB))
  σpA = pAx / pA * σX + pAν / pA * σν
  σpB = pBx / pB * σX + pBν / pB * σν
  σp = px / p * σX + pν / p * σν
  κ = (σp + σ - (1 - γ) / (γ * (ψ - 1)) * (x * σpA + (1 - x) * σpB)) / (1 / γ)
  ## κidio is the price of idiosyncratic risk (distinct from the parameter κν, the mean-reversion speed of ν).
  κidio = γ * ϕ * ν / x
  σA = κ / γ + (1 - γ) / (γ * (ψ - 1)) * σpA
  νA = κidio / γ
  σB = κ / γ + (1 - γ) / (γ * (ψ - 1)) * σpB

  ## drift of the wealth share x
  μX = x * (1 - x) * ((σA * κ + νA * κidio - 1 / pA - τ) - (σB * κ -  1 / pB + τ * x / (1 - x)) - (σA - σB) * (σ + σp))

  ## upwinding
  if (iter == 0) && (μX <= 0)
    iter += 1
    pAx, pBx, px = pAx_down, pBx_down, px_down
    @goto start
  end

  ## upwind the cross derivative on the sign of its coefficient σX * σν (the x-ν covariance)
  pAxν = (σX * σν >= 0) ? pAxν_up : pAxν_down
  pBxν = (σX * σν >= 0) ? pBxν_up : pBxν_down
  pxν = (σX * σν >= 0) ? pxν_up : pxν_down

  μpA = pAx / pA * μX + pAν / pA * μν + 0.5 * pAxx / pA * σX^2 + 0.5 * pAνν / pA * σν^2 + pAxν / pA * σX * σν
  μpB = pBx / pB * μX + pBν / pB * μν + 0.5 * pBxx / pB * σX^2 + 0.5 * pBνν / pB * σν^2 + pBxν / pB * σX * σν
  μp = px / p * μX + pν / p * μν + 0.5 * pxx / p * σX^2 + 0.5 * pνν / p * σν^2 + pxν / p * σX * σν
  ## interest rate r
  r = (1 - i) / p + g + μp + σ * σp - κ * (σ + σp) - γ / x * (ϕ * ν)^2

  ## Market Pricing
  pAt = - pA * (1 / pA  + (ψ - 1) * τ / (1 - γ) * ((pA / pB)^((1 - γ) / (1 - ψ)) - 1) - ψ * ρ + (ψ - 1) * (r + κ * σA + κidio * νA) + μpA - (ψ - 1) * γ / 2 * (σA^2 + νA^2) + (2 - ψ - γ) / (2 * (ψ - 1)) * σpA^2 + (1 - γ) * σpA * σA)
  pBt = - pB * (1 / pB - ψ * ρ + (ψ - 1) * (r + κ * σB) + μpB - (ψ - 1) * γ / 2 * σB^2 + (2 - ψ - γ) / (2 * (ψ - 1)) * σpB^2 + (1 - γ) * σpB * σB)
  ## algebraic constraint
  pt = - p * ((1 - i) / p - x / pA - (1 - x) / pB)
  Q = (pA / pB)^(1 / (ψ - 1))
  return (; pAt, pBt, pt), (; σx = σX, Q, r, κ, σp, growth = g, investment = i)
end

# ## Solving the model
#
# `pdesolve` solves the stationary system, with `p` marked as algebraic:

result = pdesolve(m, stategrid, guess; is_algebraic = (; pA = false, pB = false, p = true))

# ## The solution
#
# We reproduce the three panels of Figure 1 in Di Tella (2017): the price of capital ``p``,
# the volatility of the wealth share of experts ``\sigma_x``, and relative investment
# opportunities ``Q``. Each one is plotted against uncertainty ``\nu`` for given wealth
# shares, and against the wealth share ``x`` for given levels of uncertainty.
#
# An uncertainty shock raises the idiosyncratic risk borne by experts, which lowers the
# price of capital. The fall is larger when experts have little wealth: between
# ``\nu = 0.10`` and ``\nu = 0.60``, the price falls by about 8% at ``x = 0.05``, against 6%
# at ``x = 0.20``.

xs = stategrid[:x]
νs = stategrid[:ν]
p = result.solution.p
σx = result.saved.σx
Q = result.saved.Q
line_styles = [:solid, :dot, :dash]
x_slices = [0.05, 0.10, 0.20]
ν_slices = [0.10, 0.25, 0.60]

pν = plot(; xlabel = "risk state ν", ylabel = "capital price p",
          xlims = (0, 1), ylims = (5.6, 7.2), legend = :bottomleft)
σxν = plot(; xlabel = "risk state ν", ylabel = "volatility σx",
           xlims = (0, 1), ylims = (0, 0.01), legend = false)
Qν = plot(; xlabel = "risk state ν", ylabel = "relative opportunities Q",
          xlims = (0, 1), ylims = (1.0, 2.7), legend = false)
for (x_slice, line_style) in zip(x_slices, line_styles)
  x_index = findfirst(==(x_slice), xs)
  plot!(pν, νs, p[x_index, :]; label = @sprintf("x = %.2f", x_slice),
        color = :black, linestyle = line_style)
  plot!(σxν, νs, σx[x_index, :]; color = :black, linestyle = line_style)
  plot!(Qν, νs, Q[x_index, :]; color = :black, linestyle = line_style)
end
px = plot(; xlabel = "wealth share x", ylabel = "capital price p",
          xlims = (0, 1), ylims = (5.6, 7.2), legend = :bottomright)
σxx = plot(; xlabel = "wealth share x", ylabel = "volatility σx",
           xlims = (0, 1), ylims = (0, 0.01), legend = false)
Qx = plot(; xlabel = "wealth share x", ylabel = "relative opportunities Q",
          xlims = (0, 1), ylims = (1.0, 2.7), legend = false)
for (ν_slice, line_style) in zip(ν_slices, line_styles)
  ν_index = findfirst(==(ν_slice), νs)
  plot!(px, xs, p[:, ν_index]; label = @sprintf("ν = %.2f", ν_slice),
        color = :black, linestyle = line_style)
  plot!(σxx, xs, σx[:, ν_index]; color = :black, linestyle = line_style)
  plot!(Qx, xs, Q[:, ν_index]; color = :black, linestyle = line_style)
end
plot(pν, σxν, Qν, px, σxx, Qx; layout = (2, 3), size = (940, 560),
     left_margin = 8Plots.mm, bottom_margin = 8Plots.mm, right_margin = 4Plots.mm)
