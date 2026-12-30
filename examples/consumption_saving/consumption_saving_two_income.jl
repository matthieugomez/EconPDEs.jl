# # Consumption–saving with two income states (Achdou et al., 2022)
#
# This is the consumption–saving problem of Achdou et al. (2022) with two income states. A
# household saves in a riskless asset ``a`` at rate ``r``, and its labor income switches
# between a low value ``y_l`` and a high value ``y_h`` as a Poisson process (with
# intensities ``\lambda_{lh}`` and ``\lambda_{hl}``). There is **one** continuous state,
# assets ``a``, but **two** value functions ``v_l(a)`` and ``v_h(a)``, one per income state,
# coupled by the income transitions:
#
# ```math
# \rho\, v_j(a) = \max_c \frac{c^{1-\gamma}}{1-\gamma} + v_j'(a)\,(y_j + r a - c) + \lambda_{jk}\,\bigl(v_k(a)-v_j(a)\bigr), \qquad j \ne k.
# ```
#
# The household also faces a **borrowing constraint** ``a \ge \underline a``: the drift of
# assets cannot be negative at the lower bound.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Plots

Base.@kwdef mutable struct AchdouHanLasryLionsMollModel_TwoStates
    yl::Float64 = 0.5        # low income state
    yh::Float64 = 1.5        # high income state
    λlh::Float64 = 0.2       # low → high transition intensity
    λhl::Float64 = 0.2       # high → low transition intensity
    r::Float64 = 0.03        # risk-free rate
    ρ::Float64 = 0.04        # discount rate
    γ::Float64 = 2.0         # relative risk aversion
    amin::Float64 = -yl / r  # borrowing limit (natural limit)
    amax::Float64 = 50.0     # top of the asset grid
end

# We solve the model at its default parameters:

m = AchdouHanLasryLionsMollModel_TwoStates()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the continuous state ``a``. The grid is finer
# near the borrowing limit, where consumption has the most curvature. The borrowing limit is
# slightly above the natural limit ``-y_l/r``, so that consumption stays strictly positive
# there.

m.amin += 0.001
stategrid = (; a = m.amin .+ range(0, (m.amax - m.amin)^(1 / 2), length = 200) .^ 2)

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the two unknown value functions
# ``v_l`` and ``v_h``, with one value per grid point. We use the value function of a
# household whose income is constant and who can borrow against it. The PDE function below
# refers to ``v_l`` and ``v_h`` and their finite differences by these names (for instance,
# `vla_up`).

guess = (;
    vl = (m.ρ ./ m.γ .+ (1 .- 1 / m.γ) .* m.r)^(-m.γ) .* (stategrid[:a] .+ m.yl ./ m.r) .^ (1 - m.γ) ./ (1 - m.γ),
    vh = (m.ρ ./ m.γ .+ (1 .- 1 / m.γ) .* m.r)^(-m.γ) .* (stategrid[:a] .+ m.yh ./ m.r) .^ (1 - m.γ) ./ (1 - m.γ),
)

# ## Defining the PDE
#
# We now write the equation as a function. It takes the current grid point `state` and the
# bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.
#
# In each income state, the derivative is upwinded on the sign of the asset drift, and the
# drift is set to zero when the borrowing constraint binds. We cap consumption because
# Newton iterates can take negative marginal values. We save consumption and the asset drift
# to plot them.

function (m::AchdouHanLasryLionsMollModel_TwoStates)(state::NamedTuple, u::NamedTuple)
    (; yl, yh, λlh, λhl, r, ρ, γ, amin) = m
    (; a) = state
    (; vl, vla_up, vla_down, vh, vha_up, vha_down) = u
    clmax = 100.0 * (yl + r * max(a, 0.0))
    chmax = 100.0 * (yh + r * max(a, 0.0))

    ## upwind the low-income value function
    cl_up = vla_up > 0 ? min(vla_up^(-1 / γ), clmax) : clmax
    μla_up = yl + r * a - cl_up
    if μla_up >= 0.0
        vla, cl, μla = vla_up, cl_up, μla_up
    else
        cl_down = vla_down > 0 ? min(vla_down^(-1 / γ), clmax) : clmax
        μla_down = yl + r * a - cl_down
        if μla_down <= 0.0 && a > amin
            vla, cl, μla = vla_down, cl_down, μla_down
        else
            cl = yl + r * a          # borrowing constraint binds: drift is zero
            μla = 0.0
            vla = cl^(-γ)
        end
    end
    vlt = -(cl^(1 - γ) / (1 - γ) + μla * vla + λlh * (vh - vl) - ρ * vl)

    ## upwind the high-income value function
    ch_up = vha_up > 0 ? min(vha_up^(-1 / γ), chmax) : chmax
    μha_up = yh + r * a - ch_up
    if μha_up >= 0.0
        vha, ch, μha = vha_up, ch_up, μha_up
    else
        ch_down = vha_down > 0 ? min(vha_down^(-1 / γ), chmax) : chmax
        μha_down = yh + r * a - ch_down
        if μha_down <= 0.0 && a > amin
            vha, ch, μha = vha_down, ch_down, μha_down
        else
            ch = yh + r * a
            μha = 0.0
            vha = ch^(-γ)
        end
    end
    vht = -(ch^(1 - γ) / (1 - γ) + μha * vha + λhl * (vl - vh) - ρ * vh)

    return (; vlt, vht), (; cl, ch, μla, μha)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess)

# ## The solution
#
# Consumption rises with wealth in both income states, and is higher when income is high
# (left). The drift of assets (right) is positive when income is high and negative when
# income is low, so households save in good times and run down their wealth in bad times. At
# the borrowing limit, the low-income household consumes its income ``y_l + r a`` and its
# drift is zero.

as = stategrid[:a]
idx = 1:div(length(as), 3)          # left third of the asset grid, where the curvature is
p1 = plot(as[idx], [result.saved.cl[idx] result.saved.ch[idx]]; label = ["low income" "high income"], xlabel = "assets a", ylabel = "consumption c(a)", legend = :bottomright)
p2 = plot(as[idx], [result.saved.μla[idx] result.saved.μha[idx]]; label = ["low income" "high income"], xlabel = "assets a", ylabel = "saving μa(a)", legend = :topright)
hline!(p2, [0.0]; color = :gray, linestyle = :dash, label = "")
plot(p1, p2; layout = (1, 2), size = (800, 300))
