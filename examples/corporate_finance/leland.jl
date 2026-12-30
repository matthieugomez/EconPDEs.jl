# # Leland (1994): optimal default
#
# Leland (1994) studies the value of risky debt and the capital structure of a firm. This
# example isolates the default decision of equity holders, a classic optimal-stopping
# problem.
#
# The cash flow ``\delta`` follows a geometric Brownian motion
# ``d\delta = \mu\delta\,dt + \sigma\delta\,dW``. The firm has issued perpetual debt with
# coupon ``C``, which is deductible at the tax rate ``\tau``. Equity holders receive the
# flow ``\delta-(1-\tau)C``, but can **default** whenever they choose. The value of equity
# ``E(\delta)`` solves the HJB variational inequality
#
# ```math
# \min\Bigl\{\, r E - \bigl(\delta-(1-\tau)C\bigr) - \mu\delta\,E'(\delta) - \tfrac12\sigma^2\delta^2 E''(\delta),\;\; E(\delta)\,\Bigr\} = 0,
# ```
#
# in which the payoff from default is zero because of limited liability. At the endogenous
# default threshold ``\delta^*``, the solution satisfies the value-matching condition
# ``E(\delta^*)=0`` and the smooth-pasting condition ``E'(\delta^*)=0``.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Plots, Printf

Base.@kwdef struct LelandModel
    r::Float64 = 0.02    # risk-free rate
    μ::Float64 = 0.0     # growth rate of cash flow
    σ::Float64 = 0.1     # volatility of cash flow
    C::Float64 = 0.05    # coupon rate
    τ::Float64 = 0.2     # tax rate
end

# We solve the model at its default parameters:

m = LelandModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the cash flow ``δ``.

stategrid = (; δ = range(0, 0.2, step = 0.005))

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the value of equity ``E``, with one
# value per grid point. We use the value of the cash flow net of the after-tax coupon,
# floored at zero. The PDE function below refers to ``E`` and its finite differences by
# these names (for instance, `Eδ_up`).

guess = (; E = max.(stategrid[:δ] ./ (m.r - m.μ) .- (1 .- m.τ) .* m.C ./ m.r, 0.0))

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.

function (m::LelandModel)(state::NamedTuple, u::NamedTuple)
    (; r, μ, σ, C, τ) = m
    (; δ) = state
    (; E, Eδ_up, Eδ_down, Eδδ) = u
    μδ, σδ = μ * δ, σ * δ
    Eδ = (μδ >= 0) ? Eδ_up : Eδ_down
    f = δ - (1 - τ) * C
    Et = -(f + Eδ * μδ + 0.5 * Eδδ * σδ^2 - r * E)
    return (; Et)
end

# ## Solving the model
#
# We impose the option to default by passing zero as `lower_bound`, since the value of
# equity cannot be negative. We also set the slope at the top of the grid to that of a firm
# without debt, ``1/(r-\mu)``:

lower_bound = zeros(length(stategrid[:δ]))
bc = (; Eδ = (0.0, 1 / (m.r - m.μ)))
result = pdesolve(m, stategrid, guess; lower_bound = lower_bound, bc = bc)

# ## The solution
#
# Equity is worth zero below the default threshold ``\delta^*``, and its value rises
# smoothly above it. In this model, the threshold has a closed form. Let ``\beta < 0`` be
# the negative root of
#
# ```math
# \tfrac12\sigma^2\beta(\beta-1) + \mu\beta - r = 0,
# ```
#
# Then
#
# ```math
# \delta^* =
# \frac{\beta}{\beta-1}\,(r-\mu)\,\frac{(1-\tau)C}{r}.
# ```
#
# The numerical solution gives the same threshold, up to the spacing of the grid. In the
# plot, the red dotted line is the closed form, and the gray dashed line is the first grid
# point at which the value of equity is positive.

δs = stategrid[:δ]
E = result.solution.E
## Default boundary δ*: the first grid point where equity lifts off the E = 0 lower bound of the variational inequality.
δstar_grid = δs[findfirst(>(1e-8), E)]
root_a = 0.5 * m.σ^2
root_b = m.μ - 0.5 * m.σ^2
root_c = -m.r
β = min((-root_b + sqrt(root_b^2 - 4 * root_a * root_c)) / (2 * root_a),
        (-root_b - sqrt(root_b^2 - 4 * root_a * root_c)) / (2 * root_a))
δstar = β / (β - 1) * (m.r - m.μ) * (1 - m.τ) * m.C / m.r
claim_slope = 1 / (m.r - m.μ)
coupon_value = (1 - m.τ) * m.C / m.r
option_loading = -claim_slope * δstar^(1 - β) / β
continuation = δs .>= δstar_grid
E_closed = zeros(length(δs))
E_closed[continuation] .= claim_slope .* δs[continuation] .- coupon_value .+
                          option_loading .* δs[continuation].^β
@printf("closed-form default threshold δ* = %.4f; grid lift-off = %.4f\n",
        δstar, δstar_grid)
@printf("maximum equity-value error on the continuation grid = %.2e\n",
        maximum(abs.(E[continuation] .- E_closed[continuation])))
plot(δs, E; xlabel = "cash flow δ", ylabel = "equity value E(δ)",
     label = "finite difference", legend = :topleft)
plot!(δs[continuation], E_closed[continuation]; color = :black, linestyle = :dash,
      label = "closed form")
vline!([δstar]; color = :red, linestyle = :dot, label = "closed-form δ*")
vline!([δstar_grid]; color = :gray, linestyle = :dash, label = "grid lift-off")
