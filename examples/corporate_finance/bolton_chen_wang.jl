# # Bolton–Chen–Wang (2009): investment with costly external finance
#
# Bolton et al. (2009) study the investment, financing, and cash management of a firm that
# faces **costly external finance**, and therefore holds cash as a buffer against shocks.
# The single state is the cash–capital ratio ``w``, and the unknown is firm value per unit
# of capital ``v(w)``. It solves the HJB equation
#
# ```math
# r\,v(w) = \max_{i}\;(i-\delta)\bigl(v - w\,v'\bigr) + \bigl((r-\lambda)w + A - i - \tfrac{\theta}{2}i^2\bigr)v' + \tfrac{\sigma^2}{2}v'',
# ```
#
# with optimal investment ``i = \tfrac{1}{\theta}\!\left(\tfrac{v}{v'} - w - 1\right)``. Two
# endogenous boundaries close the model. At the *payout* boundary, the marginal value of
# cash ``v'`` falls to one. At the *refinancing* boundary, the firm issues equity at
# marginal cost ``\gamma`` and fixed cost ``\phi``.

# ## Defining the model
#
# The parameters:

using EconPDEs, NLsolve, Plots

Base.@kwdef struct BoltonChenWangModel
  ## Baseline calibration of the 2009 working paper, in annual terms
  r::Float64 = 0.06       # risk-free rate
  δ::Float64 = 0.10       # depreciation rate of capital
  A::Float64 = 0.18       # productivity (expected profitability per unit capital)
  σ::Float64 = 0.09       # cash-flow (capital) volatility
  θ::Float64 = 1.5        # investment adjustment-cost parameter
  λ::Float64 = 0.01       # carrying cost of holding cash
  l::Float64 = 0.9        # liquidation value of capital
  γ::Float64 = 0.06       # marginal (proportional) cost of external finance
  ϕ::Float64 = 0.01       # fixed cost of external finance
end

# We solve the model at its default parameters:

m = BoltonChenWangModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the cash–capital ratio ``w``.

stategrid = (; w = range(0.0, 0.3, length = 100))

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the unknown ``v``, with one value per
# grid point. We use the cash ratio ``w`` itself. The PDE function below refers to ``v`` and
# its finite differences by these names (for instance, `vw_up`).

guess = (; v = stategrid[:w])

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.
#
# The drift of cash ``\mu_w`` can have either sign, so the derivative is upwinded: forward
# (`vw_up`) where the drift is positive, and backward (`vw_down`) where it is negative.

function (m::BoltonChenWangModel)(state::NamedTuple, u::NamedTuple)
  (; r, δ, A, σ, θ, λ) = m
  (; w) = state
  (; v, vw_up, vw_down, vww) = u
  vw = vw_up
  iter = 0
  @label start
  i = 1 / θ * (v / vw - w - 1)
  μw = (r - λ) * w + A - i - θ * i^2 / 2 - (i - δ) * w
  if (iter == 0) && (μw <= 0)
    iter += 1
    vw = vw_down
    @goto start
  end
  vt = - ((i - δ) * (v - vw * w) + ((r - λ) * w + A - i - θ * i^2 / 2) * vw + σ^2 / 2 * vww - r * v)
  return (; vt), (; v, vw, vww, w)
end

# ## Solving the model
#
# We first solve the HJB equation with guesses for the marginal value of cash at the two
# boundaries:

result = pdesolve(m, stategrid, guess; bc = (; vw = (1.5, 1.0)))

# We then use `NLsolve` to find the two slopes that satisfy the boundary conditions of
# Bolton et al. (2009). At the refinancing boundary ``w = 0``, the firm raises cash up to
# the ratio at which its marginal value is ``1+\gamma``, and firm value before and after the
# issuance must match. At the payout boundary, the marginal value of cash reaches its
# minimum, one. We solve the equation again with these slopes:

function f(m, x, stategrid, y)
  result = pdesolve(m, stategrid, y; bc = (; vw = (x[1], x[2])), verbose = false)
  v, vw, w = result.saved.v, result.saved.vw, result.saved.w
  out = zeros(2)
  ## interpolate the point where vw = 1 + γ, so that the conditions vary smoothly with the slopes
  mi = findfirst(<=(1 + m.γ), vw)
  weight = (vw[mi - 1] - (1 + m.γ)) / (vw[mi - 1] - vw[mi])
  wm = (1 - weight) * w[mi - 1] + weight * w[mi]
  vm = (1 - weight) * v[mi - 1] + weight * v[mi]
  out[1] = vm - m.ϕ - (1 + m.γ) * wm - v[1]
  out[2] = minimum(vw) - 1
  return out
end

newsol = nlsolve(x -> f(m, x, stategrid, guess), [1.5,  1.0])
@assert converged(newsol)
result = pdesolve(m, stategrid, guess; bc = (; vw = (newsol.zero[1], newsol.zero[2])))

# ## The solution
#
# Firm value ``v(w)`` is increasing and concave in the cash–capital ratio. An extra dollar
# of cash is worth more than one dollar (``v'(w)>1``) because external finance is costly,
# and this marginal value declines as the firm holds more cash. Investment ``i(w)`` rises
# with cash, so a firm with little cash underinvests. Both panels stop at the payout
# boundary, beyond which the firm pays out any extra cash.

payout = argmin(result.saved.vw)
ws = stategrid[:w][1:payout]
v = result.saved.v[1:payout]
vw = result.saved.vw[1:payout]
i = (v ./ vw .- ws .- 1) ./ m.θ
p1 = plot(ws, v; xlabel = "cash–capital ratio w", ylabel = "firm value v(w)", legend = false)
p2 = plot(ws, i; xlabel = "cash–capital ratio w", ylabel = "investment rate i(w)", legend = false)
plot(p1, p2; layout = (1, 2), size = (800, 300))
