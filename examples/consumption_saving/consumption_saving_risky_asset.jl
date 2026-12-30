# # Consumption–saving with a risky asset (Achdou et al., 2022)
#
# This example adds a portfolio choice to the consumption–saving problem of Achdou et al.
# (2022). A household with wealth ``a`` chooses consumption ``c`` and the amount ``k`` to
# hold in a risky asset (return ``\mu_R``, volatility ``\sigma_R``) rather than in a
# riskless asset (return ``r``). It can neither sell the risky asset short nor use leverage
# (``0 \le k \le a - a_{\min}``). Labor income ``y`` follows the same mean-reverting
# diffusion as in the one-asset model.
#
# Wealth evolves as ``da = \bigl(y + r a + (\mu_R - r) k - c\bigr)dt + \sigma_R k\, dW``,
# and the value function ``v(y, a)`` solves
#
# ```math
# \rho\, v = \max_{c,\,k}\; \frac{c^{1-\gamma}}{1-\gamma}
#   + \partial_a v\,\bigl(y + r a + (\mu_R - r) k - c\bigr)
#   + \tfrac12 \sigma_R^2 k^2\, \partial_{aa} v
#   + \partial_y v\,\kappa_y(\bar y - y)
#   + \tfrac12 \sigma_y^2\, \partial_{yy} v.
# ```
#
# The first-order conditions are ``c = (\partial_a v)^{-1/\gamma}`` for consumption and the
# Merton rule ``k = -\tfrac{\mu_R - r}{\sigma_R^2}\,\partial_a v / \partial_{aa} v`` for the
# risky asset, clamped to ``[0, a - a_{\min}]``. These formulas only apply when the
# derivatives make the Hamiltonian concave in the control; otherwise, the code maximizes the
# bounded Hamiltonian directly.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Distributions, Plots

Base.@kwdef struct AchdouHanLasryLionsMollModel_RiskyAsset
    κy::Float64 = 0.1        # mean-reversion speed of labor income
    ybar::Float64 = 1.0      # long-run mean of labor income
    σy::Float64 = 0.07       # volatility of labor income

    r::Float64 = 0.03        # risk-free rate
    μR::Float64 = 0.04       # expected return on the risky asset
    σR::Float64 = 0.1        # volatility of the risky asset

    ρ::Float64 = 0.05        # discount rate
    γ::Float64 = 2.0         # relative risk aversion

    amin::Float64 = 0.0      # borrowing limit (minimum wealth)
    amax::Float64 = 300.0    # maximum wealth (grid upper bound)
end

# We solve the model at its default parameters:

m = AchdouHanLasryLionsMollModel_RiskyAsset()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by income ``y`` and wealth ``a``. Income spans
# most of its stationary (normal) distribution. The wealth grid is finer near the borrowing
# constraint, where the value function has most of its curvature.

distribution = Normal(m.ybar, m.σy / sqrt(2 * m.κy))
ys = collect(range(quantile(distribution, 0.001), quantile(distribution, 0.999), length = 5))
as = m.amin .+ (m.amax - m.amin) .* collect(range(0.0, 1.0, length = 150)).^2
stategrid = (; y = ys, a = as)

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the unknown ``v``, with one value per
# grid point. We use the value of the Merton problem with total wealth ``a + y/r``
# (financial plus human wealth). The PDE function below refers to ``v`` and its finite
# differences by these names (for instance, `va_up`).

## Merton consumption rate
cshare = (m.ρ - m.r) / m.γ + m.r - (1 - m.γ) * (m.μR - m.r)^2 / (2 * m.γ^2 * m.σR^2)
guess = (; v = [cshare^(-m.γ) * (a + y / m.r)^(1 - m.γ) / (1 - m.γ) for y in stategrid[:y], a in stategrid[:a]])

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.
#
# As in the one-asset model, the derivative in income is upwinded on ``\mu_y``, and the
# derivative in wealth is the one consistent with the sign of its own drift. For each
# candidate, we use the first-order conditions when they apply, and otherwise maximize the
# bounded Hamiltonian.
#
# The boundaries are treated separately. We impose the borrowing constraint at ``a_{\min}``,
# and a homothetic value function at ``a_{\max}``. We save consumption ``c``, the risky
# holding ``k``, and the drift of wealth ``\mu_a`` on the grid.

function (m::AchdouHanLasryLionsMollModel_RiskyAsset)(state::NamedTuple, u::NamedTuple)
    (; κy, σy, ybar, r, μR, σR, ρ, γ, amin, amax) = m
    (; y, a) = state
    (; v, vy_up, vy_down, va_up, va_down, vyy, vaa) = u
    μy = κy * (ybar - y)
    cash = y + r * a
    prem = μR - r
    kmax = a - amin
    ## Newton can try negative marginal values, so cap implied consumption instead of flooring derivatives.
    cmax = 100.0 * (y + r * max(a, 0.0))

    if (a ≈ amax)
        ## homothetic tail in total wealth a + y / r
        vaa = - γ * va_down / (a + y / r)
    end

    ## upwinding for income direction (easy because exogenous income drift)
    vy = (μy >= 0) ? vy_up : vy_down

    function policy_candidate(va_candidate)
        c_candidate = va_candidate > 0.0 ? min(va_candidate^(-1 / γ), cmax) : cmax
        if vaa < 0.0
            ## Concave in k: the Merton point, clamped to the portfolio constraints, is optimal.
            k_candidate = clamp(-prem * va_candidate / (σR^2 * vaa), 0.0, kmax)
        else
            ## Convex in k: one of the two portfolio constraints is optimal.
            k_candidate = prem * va_candidate + 0.5 * vaa * σR^2 * kmax > 0.0 ? kmax : 0.0
        end
        μa_candidate = cash + prem * k_candidate - c_candidate
        return c_candidate, k_candidate, μa_candidate
    end

    ## upwinding for asset direction (harder because endogeneous asset drift)
    c_up, k_up, μa_up = policy_candidate(va_up)
    if μa_up >= 0.0
        va = va_up
        c = c_up
        k = k_up
        μa = μa_up
    else
        c_down, k_down, μa_down = policy_candidate(va_down)
        if (μa_down <= 0.0) && (a > amin)
            va = va_down
            c = c_down
            k = k_down
            μa = μa_down
        else
            ## If the two candidates straddle zero OR drift is negative at minimum asset threshold
            ## (i.e. borrowing constraint), then, we must have drift μa = 0, so c = cash + prem * k.
            ## We solve the first-order condition for k by bisection on [0, kmax].
            dh(k) = prem * (cash + prem * k)^(-γ) + vaa * σR^2 * k
            if dh(kmax) >= 0.0
                k = kmax
            else
                lo, hi = 0.0, kmax
                for _ in 1:40
                    mid = (lo + hi) / 2.0
                    if dh(mid) > 0.0
                        lo = mid
                    else
                        hi = mid
                    end
                end
                k = (lo + hi) / 2.0
            end
            c = cash + prem * k
            va = c^(-γ)
            μa = 0.0
        end
    end
    σa = k * σR
    vt = - (c^(1 - γ) / (1 - γ) + va * μa + 0.5 * vaa * σa^2 + vy * μy + 0.5 * vyy * σy^2 - ρ * v)
    return (; vt), (; c, k, μa)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system. The
# homothetic condition at the top of the grid matters because, with a risky asset, the
# volatility of wealth is nonzero there.

result = pdesolve(m, stategrid, guess)

# ## The solution
#
# We plot the two policies against wealth for three income levels (low, median, high).

as = stategrid[:a]
ys = stategrid[:y]
idx = 1:div(length(as), 3)          # left third of the wealth grid, where the curvature is
iys = round.(Int, range(1, length(ys), length = 3))

p1 = plot(xlabel = "wealth a", ylabel = "consumption c")
for iy in iys
    plot!(p1, as[idx], result.saved.c[iy, idx], label = "y = $(round(ys[iy], digits = 2))")
end
p2 = plot(xlabel = "wealth a", ylabel = "saving μa")
for iy in iys
    plot!(p2, as[idx], result.saved.μa[iy, idx], label = "y = $(round(ys[iy], digits = 2))")
end
hline!(p2, [0.0]; color = :gray, linestyle = :dash, label = "")
plot(p1, p2; layout = (1, 2), size = (800, 300))

# Consumption rises with both wealth and income (left). The drift of wealth (right) is
# highest for poor households, and turns negative as households approach their target
# wealth.
#
# The portfolio is not shown. Away from the constraint, the household holds roughly the
# Merton fraction ``(\mu_R - r)/(\gamma\sigma_R^2)`` of its total wealth ``a + y/r`` in the
# risky asset. As a share of financial wealth ``a``, this amount is larger for poorer
# households; near the constraint, where they cannot use leverage, they hold all of their
# wealth in the risky asset.
