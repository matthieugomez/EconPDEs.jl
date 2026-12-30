# # Consumption–saving with diffusion income (Achdou et al., 2022)
#
# This is the consumption–saving problem of Achdou et al. (2022), the standard building
# block of heterogeneous-agent models in continuous time, with an income that follows a
# diffusion. A household earns stochastic labor income ``y``, saves in a riskless asset
# ``a`` at rate ``r``, and cannot borrow past a limit ``a \ge a_{\min}``. Income is
# mean-reverting, and the value function ``v(y, a)`` solves the Hamilton–Jacobi–Bellman
# equation
#
# ```math
# \rho\, v = \max_{c}\; \frac{c^{1-\gamma}}{1-\gamma}
#   + \partial_a v\,\bigl(y + r a - c\bigr)
#   + \partial_y v\,\kappa_y(\bar y - y)
#   + \tfrac12 \sigma_y^2\, \partial_{yy} v,
# ```
#
# with first-order condition ``c = (\partial_a v)^{-1/\gamma}``. The borrowing constraint
# ``a \ge a_{\min}`` is a state constraint: saving cannot be negative at the limit.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Distributions, Plots

Base.@kwdef struct AchdouHanLasryLionsMollModel_Diffusion
    κy::Float64 = 0.1      # income mean-reversion speed
    ybar::Float64 = 1.0    # mean income level
    σy::Float64 = 0.07     # income volatility
    r::Float64 = 0.03      # risk-free rate
    ρ::Float64 = 0.05      # discount rate
    γ::Float64 = 2.0       # relative risk aversion
    amin::Float64 = 0.0    # borrowing limit
    amax::Float64 = 100.0  # top of the asset grid
end

# We solve the model at its default parameters:

m = AchdouHanLasryLionsMollModel_Diffusion()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the state variables ``y`` and ``a``. Income
# spans most of its stationary (normal) distribution, and assets run from the borrowing
# limit ``a_{\min}`` to ``a_{\max}``.

distribution = Normal(m.ybar, m.σy / sqrt(2 * m.κy))
stategrid = (; y = range(quantile(distribution, 0.001), quantile(distribution, 0.999), length = 10),
                        a =  range(m.amin, m.amax, length = 1000)
                        )

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the unknown ``v``, with one value per
# grid point. We use the value function of a household whose income is constant and who can
# borrow against it. The PDE function below refers to ``v`` and its finite differences by
# these names (for instance, `va_up`).

guess = (; v = [(m.ρ / m.γ + (1 - 1 / m.γ) * m.r)^(-m.γ) * (a + y / m.r)^(1 - m.γ) / (1 - m.γ) for y in stategrid[:y], a in stategrid[:a]])

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.
#
# The drift of income is exogenous, so its derivative is upwinded on the sign of ``\mu_y``.
# The drift of assets ``\mu_a = y + r a - c`` is endogenous. We try the forward derivative,
# then the backward one. If neither is consistent with its own drift, or if the borrowing
# constraint binds, we set ``\mu_a = 0`` and the household consumes its income and interest.
# We save the drift ``\mu_a`` and consumption ``c`` on the grid.

function (m::AchdouHanLasryLionsMollModel_Diffusion)(state::NamedTuple, u::NamedTuple)
    (; κy, σy, ybar, r, ρ, γ, amin) = m
    (; y, a) = state
    (; v, vy_up, vy_down, va_up, va_down, vyy) = u
    μy = κy * (ybar - y)
    ## Newton can try negative marginal values, so cap implied consumption instead of flooring derivatives.
    cmax = 100.0 * (y + r * max(a, 0.0))

    ## upwinding for income direction (easy because exogenous income drift)
    vy = (μy >= 0) ? vy_up : vy_down

    ## upwinding for asset direction (harder because endogeneous asset drift)
    c_up = va_up > 0 ? min(va_up^(-1 / γ), cmax) : cmax
    μa_up = y + r * a - c_up
    if μa_up >= 0.0
        va = va_up
        c = c_up
        μa = μa_up
    else
        c_down = va_down > 0 ? min(va_down^(-1 / γ), cmax) : cmax
        μa_down = y + r * a - c_down
        if (μa_down <= 0.0) && (a > amin)
            va = va_down
            c = c_down
            μa = μa_down
        else
            ## If the two candidates straddle zero OR drift is negative at minimum asset threshold
            ## (i.e. borrowing constraint), then, we must have drift μa = 0.
            c = y + r * a
            va = c^(-γ)
            μa = 0.0
        end
    end
    vt = - (c^(1 - γ) / (1 - γ) + μa * va + μy * vy + 0.5 * vyy * σy^2 - ρ * v)
    return (; vt), (; μa, c)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess, Δ = Inf)

# ## The solution
#
# We plot policies against assets for three income levels (low, median, high).

as = stategrid[:a]
ys = stategrid[:y]
idx = 1:div(length(as), 3)          # left third of the asset grid, where the curvature is
iys = round.(Int, range(1, length(ys), length = 3))
μa = result.saved.μa
c = result.saved.c

p1 = plot(xlabel = "assets a", ylabel = "consumption c")
for iy in iys
    plot!(p1, as[idx], c[iy, idx], label = "y = $(round(ys[iy], digits = 2))")
end
p2 = plot(xlabel = "assets a", ylabel = "saving μa")
for iy in iys
    plot!(p2, as[idx], μa[iy, idx], label = "y = $(round(ys[iy], digits = 2))")
end
hline!(p2, [0.0]; color = :gray, linestyle = :dash, label = "")
plot(p1, p2; layout = (1, 2), size = (800, 300))

# Consumption rises with both assets and income (left). The drift of assets (right) shows
# the effect of the borrowing constraint: at the limit ``a = a_{\min}``, a low-income
# household would like to borrow but cannot, so its saving is zero and it consumes all of
# its income and interest.
#
# Saving turns negative at high wealth because households are impatient relative to the
# interest rate (``\rho > r``). At every income level, there is therefore a finite level of
# assets above which the household dissaves, which keeps the stationary wealth distribution
# bounded.
