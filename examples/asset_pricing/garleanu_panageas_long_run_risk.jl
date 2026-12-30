# # Gârleanu–Panageas with long-run risk
#
# This example solves the heterogeneous-agent economy of Gârleanu and Panageas (2015) with
# long-run risk in the aggregate endowment. There are now three state variables: `x`, the
# consumption share of type A; `μ`, expected endowment growth; and `v`, the variance of
# endowment growth. To my knowledge, this model has not been studied before, in part because
# models with three state variables are hard to solve.
#
# The example also illustrates a useful way to write general-equilibrium models. Rather than
# expressing the interest rate and the prices of risk as functions of the value functions,
# we keep them as unknown functions on the grid. The unknowns are
#
#     (pA, pB, ϕ1, ϕ2, r, κC, κM, κV)
#
# where the first four are valuation functions and the last four are equilibrium prices. The
# equations for the prices are market-clearing conditions: at each grid point, `r`, `κC`,
# `κM`, and `κV` must equal the values implied by market clearing.
#
# The system is larger, but it is often easier to solve. In a model with one state,
# substituting the equilibrium prices into the HJB equation can simplify the system. With
# several states and several prices of risk, the same substitution makes the PDE much more
# nonlinear, because prices affect the volatility of consumption, the drift of the
# consumption share, the upwind directions, and the cross derivatives.
#
# The same approach can help in other models in which prices, risk premia, or volatilities
# feed back strongly into the law of motion. It is not needed when the equilibrium prices
# have simple closed forms and the substituted equation is easy to solve.

using EconPDEs
using Distributions
using Plots

struct GarleanuPanageasLongRunRiskModel
    γA::Float64
    ψA::Float64
    γB::Float64
    ψB::Float64
    ρ::Float64
    δ::Float64
    νA::Float64
    μbar::Float64
    vbar::Float64
    κμ::Float64
    νμ::Float64
    κv::Float64
    νv::Float64
    B1::Float64
    δ1::Float64
    B2::Float64
    δ2::Float64
    ω::Float64
end

# Preferences, demographics, and labor income are calibrated as in Gârleanu and Panageas (2015).
# The processes for expected growth and variance are those of Bansal and Yaron (2004), converted
# to annual rates.

function GarleanuPanageasLongRunRiskModel(;
        γA = 1.5, ψA = 0.7, γB = 10.0, ψB = 0.05, ρ = 0.001,
        δ = 0.02, νA = 0.01, μbar = 0.018, vbar = 0.00073,
        κμ = 0.252, νμ = 0.528, κv = 0.156, νv = 0.00354,
        B1 = 30.72, δ1 = 0.0525, B2 = -30.29, δ2 = 0.0611,
        ω = 0.92)

    scale = δ / (δ + δ1) * B1 + δ / (δ + δ2) * B2
    return GarleanuPanageasLongRunRiskModel(γA, ψA, γB, ψB, ρ, δ,
        νA, μbar, vbar, κμ, νμ, κv, νv, B1 / scale, δ1, B2 / scale, δ2, ω)
end

function (model::GarleanuPanageasLongRunRiskModel)(state::NamedTuple, u::NamedTuple)
    (; γA, ψA, γB, ψB, ρ, δ, νA, μbar, vbar, κμ, νμ, κv, νv, B1, δ1, B2, δ2, ω) = model
    (; x, μ, v) = state

    pA, pB, ϕ1, ϕ2 = u.pA, u.pB, u.ϕ1, u.ϕ2
    r, κC, κM, κV = u.r, u.κC, u.κM, u.κV

    σc = sqrt(v)
    μμ = κμ * (μbar - μ)
    σμ = νμ * sqrt(v)
    μv = κv * (vbar - v)
    σv = νv * sqrt(v)

    pAμ = (μμ >= 0) ? u.pAμ_up : u.pAμ_down
    pBμ = (μμ >= 0) ? u.pBμ_up : u.pBμ_down
    ϕ1μ = (μμ >= 0) ? u.ϕ1μ_up : u.ϕ1μ_down
    ϕ2μ = (μμ >= 0) ? u.ϕ2μ_up : u.ϕ2μ_down
    pAv = (μv >= 0) ? u.pAv_up : u.pAv_down
    pBv = (μv >= 0) ? u.pBv_up : u.pBv_down
    ϕ1v = (μv >= 0) ? u.ϕ1v_up : u.ϕ1v_down
    ϕ2v = (μv >= 0) ? u.ϕ2v_up : u.ϕ2v_down

    pAx, pBx, ϕ1x, ϕ2x = u.pAx_up, u.pBx_up, u.ϕ1x_up, u.ϕ2x_up
    iter = 0
    @label start

    Γ = 1 / (x / γA + (1 - x) / γB)
    aA = (1 - γA * ψA) / (γA * (ψA - 1))
    aB = (1 - γB * ψB) / (γB * (ψB - 1))

    pAx_pA = pAx / pA
    pBx_pB = pBx / pB
    pAμ_pA = pAμ / pA
    pBμ_pB = pBμ / pB
    pAv_pA = pAv / pA
    pBv_pB = pBv / pB

    denom = 1 - x * aA * pAx_pA
    σxC = x * (κC / γA - σc) / denom
    σxM = x * (κM / γA + aA * pAμ_pA * σμ) / denom
    σxV = x * (κV / γA + aA * pAv_pA * σv) / denom
    σx2 = σxC^2 + σxM^2 + σxV^2

    σpA_C = pAx_pA * σxC
    σpA_M = pAx_pA * σxM + pAμ_pA * σμ
    σpA_V = pAx_pA * σxV + pAv_pA * σv
    σpB_C = pBx_pB * σxC
    σpB_M = pBx_pB * σxM + pBμ_pB * σμ
    σpB_V = pBx_pB * σxV + pBv_pB * σv

    σCA_C = κC / γA + aA * σpA_C
    σCA_M = κM / γA + aA * σpA_M
    σCA_V = κV / γA + aA * σpA_V
    σCB_C = κC / γB + aB * σpB_C
    σCB_M = κM / γB + aB * σpB_M
    σCB_V = κV / γB + aB * σpB_V

    κ2 = κC^2 + κM^2 + κV^2
    σpA2 = σpA_C^2 + σpA_M^2 + σpA_V^2
    σpB2 = σpB_C^2 + σpB_M^2 + σpB_V^2
    κσpA = κC * σpA_C + κM * σpA_M + κV * σpA_V
    κσpB = κC * σpB_C + κM * σpB_M + κV * σpB_V
    mcA = (1 + ψA) / (2 * γA) * κ2 + aA * κσpA - 0.5 * aA * σpA2
    mcB = (1 + ψB) / (2 * γB) * κ2 + aB * κσpB - 0.5 * aB * σpB2

    human_capital = ω * (B1 * ϕ1 + B2 * ϕ2)
    μCA = ψA * (r - ρ) + mcA
    μCB = ψB * (r - ρ) + mcB
    μx = x * (μCA - μ) + δ * (νA / pA * human_capital - x) - σc * σxC

    if (iter == 0) && (μx <= 0)
        iter += 1
        pAx, pBx, ϕ1x, ϕ2x = u.pAx_down, u.pBx_down, u.ϕ1x_down, u.ϕ2x_down
        @goto start
    end

    pAxμ = (σxM * σμ >= 0) ? u.pAxμ_up : u.pAxμ_down
    pBxμ = (σxM * σμ >= 0) ? u.pBxμ_up : u.pBxμ_down
    ϕ1xμ = (σxM * σμ >= 0) ? u.ϕ1xμ_up : u.ϕ1xμ_down
    ϕ2xμ = (σxM * σμ >= 0) ? u.ϕ2xμ_up : u.ϕ2xμ_down
    pAxv = (σxV * σv >= 0) ? u.pAxv_up : u.pAxv_down
    pBxv = (σxV * σv >= 0) ? u.pBxv_up : u.pBxv_down
    ϕ1xv = (σxV * σv >= 0) ? u.ϕ1xv_up : u.ϕ1xv_down
    ϕ2xv = (σxV * σv >= 0) ? u.ϕ2xv_up : u.ϕ2xv_down

    ϕ1x_ϕ1 = ϕ1x / ϕ1
    ϕ2x_ϕ2 = ϕ2x / ϕ2
    ϕ1μ_ϕ1 = ϕ1μ / ϕ1
    ϕ2μ_ϕ2 = ϕ2μ / ϕ2
    ϕ1v_ϕ1 = ϕ1v / ϕ1
    ϕ2v_ϕ2 = ϕ2v / ϕ2

    σϕ1_C = ϕ1x_ϕ1 * σxC
    σϕ1_M = ϕ1x_ϕ1 * σxM + ϕ1μ_ϕ1 * σμ
    σϕ1_V = ϕ1x_ϕ1 * σxV + ϕ1v_ϕ1 * σv
    σϕ2_C = ϕ2x_ϕ2 * σxC
    σϕ2_M = ϕ2x_ϕ2 * σxM + ϕ2μ_ϕ2 * σμ
    σϕ2_V = ϕ2x_ϕ2 * σxV + ϕ2v_ϕ2 * σv

    μpA = pAx_pA * μx + pAμ_pA * μμ + pAv_pA * μv +
          0.5 * u.pAxx / pA * σx2 + 0.5 * u.pAμμ / pA * σμ^2 +
          0.5 * u.pAvv / pA * σv^2 + pAxμ / pA * σxM * σμ +
          pAxv / pA * σxV * σv
    μpB = pBx_pB * μx + pBμ_pB * μμ + pBv_pB * μv +
          0.5 * u.pBxx / pB * σx2 + 0.5 * u.pBμμ / pB * σμ^2 +
          0.5 * u.pBvv / pB * σv^2 + pBxμ / pB * σxM * σμ +
          pBxv / pB * σxV * σv
    μϕ1 = ϕ1x_ϕ1 * μx + ϕ1μ_ϕ1 * μμ + ϕ1v_ϕ1 * μv +
          0.5 * u.ϕ1xx / ϕ1 * σx2 + 0.5 * u.ϕ1μμ / ϕ1 * σμ^2 +
          0.5 * u.ϕ1vv / ϕ1 * σv^2 + ϕ1xμ / ϕ1 * σxM * σμ +
          ϕ1xv / ϕ1 * σxV * σv
    μϕ2 = ϕ2x_ϕ2 * μx + ϕ2μ_ϕ2 * μμ + ϕ2v_ϕ2 * μv +
          0.5 * u.ϕ2xx / ϕ2 * σx2 + 0.5 * u.ϕ2μμ / ϕ2 * σμ^2 +
          0.5 * u.ϕ2vv / ϕ2 * σv^2 + ϕ2xμ / ϕ2 * σxM * σμ +
          ϕ2xv / ϕ2 * σxV * σv

    σCAσpA = σCA_C * σpA_C + σCA_M * σpA_M + σCA_V * σpA_V
    σCBσpB = σCB_C * σpB_C + σCB_M * σpB_M + σCB_V * σpB_V
    κσpA_CA = κC * (σpA_C + σCA_C) + κM * (σpA_M + σCA_M) +
              κV * (σpA_V + σCA_V)
    κσpB_CB = κC * (σpB_C + σCB_C) + κM * (σpB_M + σCB_M) +
              κV * (σpB_V + σCB_V)

    pAt = -pA * (1 / pA + μCA + μpA + σCAσpA - r - δ - κσpA_CA)
    pBt = -pB * (1 / pB + μCB + μpB + σCBσpB - r - δ - κσpB_CB)

    κσϕ1_Y = κC * (σϕ1_C + σc) + κM * σϕ1_M + κV * σϕ1_V
    κσϕ2_Y = κC * (σϕ2_C + σc) + κM * σϕ2_M + κV * σϕ2_V
    ϕ1t = -ϕ1 * (1 / ϕ1 + μ - δ - δ1 + μϕ1 + σc * σϕ1_C - r - κσϕ1_Y)
    ϕ2t = -ϕ2 * (1 / ϕ2 + μ - δ - δ2 + μϕ2 + σc * σϕ2_C - r - κσϕ2_Y)

    κC_implied = Γ * (σc - x * aA * σpA_C - (1 - x) * aB * σpB_C)
    κM_implied = Γ * (0.0 - x * aA * σpA_M - (1 - x) * aB * σpB_M)
    κV_implied = Γ * (0.0 - x * aA * σpA_V - (1 - x) * aB * σpB_V)
    r_implied = ρ + (μ - x * mcA - (1 - x) * mcB -
                δ * ((νA / pA + (1 - νA) / pB) * human_capital - 1)) /
                (ψA * x + ψB * (1 - x))

    ## The market-clearing equations are written in their natural forward (tâtonnement)
    ## direction: the residual is positive when the implied price exceeds the current
    ## guess, so the price converges by marching *forward* in pseudo-time. The valuation
    ## equations above are backward equations instead (hence their leading minus). The
    ## signed `Δ` passed to `pdesolve` below encodes this per unknown: negative time
    ## steps for the price functions, positive for the valuation functions.
    rt = r_implied - r
    κCt = κC_implied - κC
    κMt = κM_implied - κM
    κVt = κV_implied - κV

    return (; pAt, pBt, ϕ1t, ϕ2t, rt, κCt, κMt, κVt), (; κ = sqrt(κ2))
end

# We define the state grid and the initial guess for the value functions and the prices.
function initialize_stategrid(m::GarleanuPanageasLongRunRiskModel;
        xn = 20, μn = 5, vn = 5)
    μsd = sqrt(m.νμ^2 * m.vbar / (2 * m.κμ))
    μdistribution = Normal(m.μbar, μsd)
    vdistribution = Gamma(2 * m.κv * m.vbar / m.νv^2, m.νv^2 / (2 * m.κv))
    return (; x = collect(range(0.0, 1.0, length = xn).^2),
            μ = collect(range(quantile(μdistribution, 0.10),
                              quantile(μdistribution, 0.90), length = μn)),
            v = collect(range(quantile(vdistribution, 0.10),
                              quantile(vdistribution, 0.90), length = vn)))
end

function initialize_guess(m::GarleanuPanageasLongRunRiskModel, stategrid)
    gridsize = map(length, values(stategrid))
    pA = ones(gridsize...)
    pB = ones(gridsize...)
    ϕ1 = ones(gridsize...)
    ϕ2 = ones(gridsize...)
    r = zeros(gridsize...)
    κC = zeros(gridsize...)
    κM = zeros(gridsize...)
    κV = zeros(gridsize...)
    human_capital = m.ω * (m.B1 + m.B2)
    for (ix, x) in pairs(stategrid.x), (iμ, μ) in pairs(stategrid.μ), (iv, v) in pairs(stategrid.v)
        σc = sqrt(v)
        Γ = 1 / (x / m.γA + (1 - x) / m.γB)
        κC[ix, iμ, iv] = Γ * σc
        κ2 = κC[ix, iμ, iv]^2
        mcA = (1 + m.ψA) / (2 * m.γA) * κ2
        mcB = (1 + m.ψB) / (2 * m.γB) * κ2
        r[ix, iμ, iv] = m.ρ + (μ - x * mcA - (1 - x) * mcB -
                          m.δ * (human_capital - 1)) / (m.ψA * x + m.ψB * (1 - x))
    end
    return (; pA, pB, ϕ1, ϕ2, r, κC, κM, κV)
end

m = GarleanuPanageasLongRunRiskModel()
stategrid = initialize_stategrid(m)
guess = initialize_guess(m, stategrid)

# ## Solving the model
#
# The eight equations are of two types. The four valuation equations are solved *backward*
# in time, the usual convention of the package, hence the minus sign in `pAt`, `pBt`, `ϕ1t`,
# and `ϕ2t`. The four market-clearing equations are written as `rt = r_implied - r`: the
# price adjusts *forward* toward the value implied by market clearing (a *tâtonnement*).
#
# We therefore give `pdesolve` one time step `Δ` per unknown. The sign of each entry sets
# the direction, positive for backward and negative for forward, and its magnitude sets the
# relative speed. The magnitudes reflect two facts:
#
# * Prices must adjust gradually. The prices of risk affect the volatility of the
#   consumption share, which affects the volatility of the valuation ratios, which in turn
#   affects the prices of risk. This feedback is strong because type-B agents are very risk
#   averse, so an immediate adjustment overshoots. With `Δ = -1`, each price moves halfway
#   toward its implied value at every step.
# * Values can adjust much faster. Given prices, the valuation equations are well behaved,
#   so their time step is 100 times larger. Each step then solves them almost exactly at the
#   current prices.
#
# These entries set relative speeds, and `pdesolve` scales all of them by a common factor.
# By default, this factor grows after every successful step, so prices end up adjusting
# immediately. On fine grids (around `xn = 50` in this model), this happens too early: steps
# far from the solution fail, and the solver wastes dozens of iterations. We therefore solve
# in two stages:
#
# 1. **Gradual adjustment** (`maxΔ = 3`). The factor cannot grow beyond 3, so prices adjust
#    gradually throughout. This stage converges reliably but only linearly, so we stop at a
#    loose tolerance, `abstol = 1e-5`.
# 2. **Newton's method** (`Δ = Inf`), starting from the result of the first stage. This
#    stage converges in a few iterations.
#
# The exact time steps matter little: value steps from 10 to 1000, price steps from -0.1 to
# -10, and caps from 1 to 10 all converge, on grids from 10×5×5 to 100×5×5. The tolerance of
# the first stage matters more: with a much looser one (say, 1e-2), the second stage
# diverges.

Δprofile = (; pA = 100.0, pB = 100.0, ϕ1 = 100.0, ϕ2 = 100.0,
            r = -1.0, κC = -1.0, κM = -1.0, κV = -1.0)

## stage 1: gradual adjustment of prices
stage1 = pdesolve(m, stategrid, guess; Δ = Δprofile, maxΔ = 3.0,
                  abstol = 1e-5, maxiters = 100)

## stage 2: Newton's method
result = pdesolve(m, stategrid, stage1.solution; Δ = Inf, maxiters = 100)

# ## The solution
#
# Since the model has three state variables, we plot equilibrium prices along one dimension
# at a time: first for different values of expected growth ``\mu``, with variance at the
# middle of the grid, and then for different values of variance ``v``, with expected growth
# at the middle of the grid. The total price of risk is
# ``\kappa = \sqrt{\kappa_C^2 + \kappa_\mu^2 + \kappa_v^2}``.

xgrid = stategrid.x
μ_mid_index = cld(length(stategrid.μ), 2)
v_mid_index = cld(length(stategrid.v), 2)
μ_indices = unique([1, μ_mid_index, length(stategrid.μ)])
v_indices = unique([1, v_mid_index, length(stategrid.v)])

r_by_μ = plot(; xlabel = "type-A consumption share x", ylabel = "interest rate r")
κ_by_μ = plot(; xlabel = "type-A consumption share x", ylabel = "total price of risk κ")
for iμ in μ_indices
    label = "μ = $(round(stategrid.μ[iμ]; digits = 3))"
    plot!(r_by_μ, xgrid, result.solution.r[:, iμ, v_mid_index]; label)
    plot!(κ_by_μ, xgrid, result.saved.κ[:, iμ, v_mid_index]; label)
end
plot(r_by_μ, κ_by_μ; layout = (1, 2), size = (820, 300))

r_by_v = plot(; xlabel = "type-A consumption share x", ylabel = "interest rate r")
κ_by_v = plot(; xlabel = "type-A consumption share x", ylabel = "total price of risk κ")
for iv in v_indices
    label = "v = $(round(stategrid.v[iv]; sigdigits = 3))"
    plot!(r_by_v, xgrid, result.solution.r[:, μ_mid_index, iv]; label)
    plot!(κ_by_v, xgrid, result.saved.κ[:, μ_mid_index, iv]; label)
end
plot(r_by_v, κ_by_v; layout = (1, 2), size = (820, 300))
