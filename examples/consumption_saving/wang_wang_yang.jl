# # Wang–Wang–Yang (2016): consumption and saving with recursive utility
#
# Wang et al. (2016) study optimal consumption and saving when labor income follows a
# geometric Brownian motion, ``dY = \mu Y\,dt + \sigma Y\,dZ``, and the household has
# recursive (Epstein–Zin) preferences with elasticity of intertemporal substitution ``\psi``
# and risk aversion ``\gamma``. Wealth accumulates as ``dX = (r X + Y - C)\,dt``, subject to
# a borrowing limit.
#
# The value function is homogeneous, because preferences are homothetic and income is a
# geometric Brownian motion. The problem therefore reduces to a single ODE in the
# wealth-to-income ratio ``w = X/Y``. Let ``p(w)`` denote the certainty-equivalent wealth
# (financial plus human) per unit of income. It solves
#
# ```math
# 0 = \left(\frac{(r + \psi(\rho - r))\,p'^{\,1-\psi} - \psi\rho}{\psi - 1} + \mu - \tfrac{\gamma\sigma^2}{2}\right) p
#   + \bigl((r - \mu + \gamma\sigma^2)\,w + 1\bigr)\, p'
#   + \tfrac12 \sigma^2 w^2\left(p'' - \gamma\,\frac{p'^{\,2}}{p}\right),
# ```
#
# and the consumption–income ratio is ``c = (r + \psi(\rho - r))\, p\, p'^{-\psi}``.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Plots, Printf

Base.@kwdef struct WangWangYangModel
    μ::Float64 = 0.015       # expected growth rate of labor income
    σ::Float64 = 0.1         # volatility of labor income
    r::Float64 = 0.035       # risk-free rate
    ρ::Float64 = 0.04        # discount rate
    γ::Float64 = 3.0         # relative risk aversion
    ψ::Float64 = 1.1         # elasticity of intertemporal substitution
    wmin::Float64 = 0.0      # borrowing limit (minimum wealth-income ratio)
    wmax::Float64 = 1000.0   # maximum wealth-income ratio (grid upper bound)
end

# We solve the model at its default parameters:

m = WangWangYangModel()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the wealth-to-income ratio ``w``. It is
# linear, and runs from the borrowing limit to a large upper bound.

stategrid = (; w = range(m.wmin, m.wmax, length = 1001))

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the unknown ``p``, with one value per
# grid point. The guess ``p = 1 + w`` sets human wealth to one unit of income. The PDE
# function below refers to ``p`` and its finite differences by these names (for instance,
# `pw_up`).

guess = (; p = 1 .+ stategrid[:w])

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.
#
# The derivative is upwinded on the sign of ``\mu_w``, the drift of the wealth-to-income
# ratio. The drift is set to zero when the borrowing constraint binds.

function (m::WangWangYangModel)(state::NamedTuple, u::NamedTuple)
    (; μ, σ, r, ρ, γ, ψ, wmin) = m
    (; w) = state
    (; p, pw_up, pw_down, pww) = u
    mstar = r + ψ * (ρ - r)
    p_for_trial = max(p, eps())
    ## Newton can try negative marginal values, so cap implied consumption instead of flooring derivatives.
    cmax = 100.0 * (1 + max((r - μ + σ^2) * w, 0.0))

    ## Upwind on the physical wealth drift of the controlled state process.
    c_up = pw_up > 0 ? min(mstar * p * pw_up^(-ψ), cmax) : cmax
    μw_up = (r - μ + σ^2) * w + 1 - c_up
    if μw_up >= 0
        ## Keep the branch condition about upwinding. If a Newton trial made the selected
        ## marginal value nonpositive, use the marginal value implied by capped consumption
        ## only to keep the residual's fractional power well-defined.
        pw = pw_up > 0 ? pw_up : (c_up / (mstar * p_for_trial))^(-1 / ψ)
        c = c_up
        μw = μw_up
    else
        c_down = pw_down > 0 ? min(mstar * p * pw_down^(-ψ), cmax) : cmax
        μw_down = (r - μ + σ^2) * w + 1 - c_down
        if (μw_down <= 0) && (w > wmin)
            pw = pw_down > 0 ? pw_down : (c_down / (mstar * p_for_trial))^(-1 / ψ)
            c = c_down
            μw = μw_down
        else
            ## If the two candidates straddle zero OR drift is negative at minimum asset threshold
            ## we impose drift μw = 0.
            μw = 0.0
            c = 1 + (r - μ + σ^2) * w
            pw = (c / (mstar * p_for_trial))^(-1 / ψ)
        end
    end
    ## At the top, we use the solution of the unconstrained problem, i.e. pw = 1 (a reflecting boundary would also work but is less elegant).
    pt = - ((((r + ψ * (ρ - r)) * pw^(1 - ψ) - ψ * ρ) / (ψ - 1) + μ - γ * σ^2 / 2) * p + ((r - μ + γ * σ^2) * w + 1) * pw + σ^2 * w^2 / 2  * (pww - γ * pw^2 / p))
    return (; pt), (; c, μw)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system. The
# `bc` entry gives the derivative of ``p`` just outside the grid. At the upper end, it
# imposes the complete-markets value ``p'(w) \to 1``. At the borrowing limit, the PDE uses
# the derivative toward the interior when the drift is positive, so ``p'(0)`` is determined
# by the solution rather than by `bc`.

result = pdesolve(m, stategrid, guess, bc = (; pw = (1.0, 1.0)))

# ## The solution
#
# We plot the solution against the complete-markets benchmarks ``p^*(w) = w + h`` and
# ``c^*(w) = m^* (w + h)``, with finite-difference slopes for ``p'(w)``. The paper reports
# the solution on ``w \in [0,20]``. We keep this range for ``p'(w)``, but plot ``p`` and
# ``c`` on ``w \in [0,100]`` to show the convergence toward the benchmarks.

ws = stategrid[:w]
p = result.solution.p
c = result.saved.c
h = 1 / (m.r - m.μ)
mstar = m.r + m.ψ * (m.ρ - m.r)
wmid = (ws[1:(end - 1)] .+ ws[2:end]) ./ 2
pprime = diff(p) ./ diff(ws)

p0 = p[1]
pprime0 = pprime[1]
@printf("p(0) = %.2f, versus complete-markets p*(0) = %.2f; p(0)/p*(0) = %.1f%%\n",
        p0, h, 100 * p0 / h)
@printf("p'(0) = %.2f, so one dollar of liquid wealth is worth %.1f%% more than its accounting value at the constraint\n",
        pprime0, 100 * (pprime0 - 1))

wideidx = ws .<= 100
didx = wmid .<= 20
p1 = plot(ws[wideidx], p[wideidx]; xlabel = "wealth-income ratio w", ylabel = "p(w)",
          label = "model", xlims = (0, 100), ylims = (20, 160))
plot!(p1, ws[wideidx], ws[wideidx] .+ h; label = "complete markets", linestyle = :dash)
p2 = plot(wmid[didx], pprime[didx]; xlabel = "wealth-income ratio w", ylabel = "p'(w)",
          label = "model", xlims = (0, 20), ylims = (1.0, 1.5))
hline!(p2, [1.0]; label = "complete markets", linestyle = :dash)
p3 = plot(ws[wideidx], c[wideidx]; xlabel = "wealth-income ratio w", ylabel = "c(w)",
          label = "model", xlims = (0, 100), ylims = (0.5, 6.5))
plot!(p3, ws[wideidx], mstar .* (ws[wideidx] .+ h); label = "complete markets", linestyle = :dash)
plot(p1, p2, p3; layout = (1, 3), size = (900, 420),
     left_margin = 5Plots.mm, bottom_margin = 8Plots.mm)

# The level ``p(0)`` is the certainty-equivalent wealth, in units of current income, of an
# agent who has no liquid wealth but still receives labor income. The gap between
# ``p^*(0) = h`` and ``p(0)`` is the welfare cost of incomplete markets and of the borrowing
# constraint.
#
# The slope ``p'(0)`` is the value of one more dollar of liquid wealth at the constraint,
# and a value above one is a liquidity premium. As wealth rises, self-insurance becomes more
# effective: ``p'(w)`` falls toward one, its complete-markets value, and ``p(w)`` approaches
# ``w + h``.
