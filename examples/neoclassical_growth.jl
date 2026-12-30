# # Neoclassical growth model
#
# The deterministic neoclassical (Ramsey–Cass–Koopmans) growth model is the simplest
# example, with one state variable and one value function. A representative household
# chooses consumption to solve
#
# ```math
# \max_{c} \int_0^\infty e^{-\rho t}\, \frac{c^{1-\gamma}}{1-\gamma}\, dt
# \qquad \text{subject to} \qquad \dot k = A k^\alpha - \delta k - c,
# ```
#
# and the value function ``v(k)`` solves the Hamilton–Jacobi–Bellman equation
#
# ```math
# \rho\, v(k) = \max_{c}\; \frac{c^{1-\gamma}}{1-\gamma} + v'(k)\,\bigl(A k^\alpha - \delta k - c\bigr),
# ```
#
# with first-order condition ``c = v'(k)^{-1/\gamma}``.
#
# [Getting started](../getting_started.md) solves this model step by step. Here it is
# written like the other examples, with the parameters in a `struct` and the equation as a
# method of this `struct`, and the solution is compared with a closed form.

# ## Defining the model
#
# The parameters live in a `struct`:

using EconPDEs, Plots, Printf

Base.@kwdef struct NeoclassicalGrowthModel
    A::Float64 = 0.5     # productivity
    α::Float64 = 0.3     # capital share
    δ::Float64 = 0.05    # depreciation
    ρ::Float64 = 0.05    # discount rate
    γ::Float64 = 2.0     # relative risk aversion
end

# The default parameters are those of Getting started:

m = NeoclassicalGrowthModel()

# To check the numerical solution, we also build a second instance, with parameters for
# which the model has a closed form:
#
# ```math
# \rho = \delta(\alpha \gamma - 1), \qquad \alpha\gamma > 1.
# ```
#
# Under this restriction, the optimal policy and the value function are
#
# ```math
# c(k) = \phi A k^\alpha, \qquad
# v(k) = \frac{(\phi A)^{-\gamma} k^{1-\alpha\gamma}}{1-\alpha\gamma},
# \qquad \phi = 1 - \frac{1}{\gamma}.
# ```
#
# We solve this second instance below, and compare the solution with the closed form.

γ_benchmark = 4.0
m_benchmark = NeoclassicalGrowthModel(;
    γ = γ_benchmark,
    ρ = m.δ * (m.α * γ_benchmark - 1),
)

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by capital ``k``. It runs from ``0.1\bar k`` to
# ``5\bar k``, where ``\bar k`` is the steady state, given by
# ``\alpha A \bar k^{\alpha-1} = \rho + \delta``.

(; A, α, δ, ρ, γ) = m_benchmark
φ = 1 - 1 / γ
k̄ = (α * A / (ρ + δ))^(1 / (1 - α))
stategrid = (; k = range(0.1 * k̄, 5 * k̄, length = 1000))

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the unknown ``v``, with one value per
# grid point. We use the value of consuming gross output forever. The PDE function below
# refers to ``v`` and its finite differences by these names (for instance, `vk_up`).

guess = (; v = [(A * k^α)^(1 - γ) / (1 - γ) / ρ for k in stategrid[:k]])

# We also define the closed-form policy and value function, to check the solution below:

closed_form_consumption(k) = φ * A * k^α
closed_form_value(k) = (φ * A)^(-γ) * k^(1 - α * γ) / (1 - α * γ)

# ## Defining the PDE
#
# We now write the HJB equation as a function. It takes the current grid point `state` and
# the bundle `u` (each unknown and its finite-difference derivatives at that point), and it
# returns the time derivative of each unknown.
#
# The drift of capital ``\dot k`` can have either sign, so the first derivative is
# *upwinded*: forward (`vk_up`) where the implied drift is positive, and backward
# (`vk_down`) where it is negative. If neither direction is consistent with its own drift,
# as can happen near the steady state, consumption is such that the drift is zero. A second
# `NamedTuple` saves consumption `c` and the drift `μk` on the grid.
#
# The return value follows the sign convention of the package: `vt = -(RHS - ρv)` is the
# time derivative in the *time-dependent* equation ``\rho v = \text{RHS} + \partial_t v``.
# The iteration converges to the stationary solution with this sign, and diverges with the
# opposite one.

function (m::NeoclassicalGrowthModel)(state::NamedTuple, u::NamedTuple)
    (; A, α, δ, ρ, γ) = m
    (; k) = state
    (; v, vk_up, vk_down) = u
    c_up = vk_up >= 0 ? min(vk_up^(-1 / γ), 10 * A * k^α) : 10 * A * k^α
    μk_up = A * k^α - δ * k - c_up
    if μk_up > 0
        c, vk, μk = c_up, vk_up, μk_up
    else
        c_down = vk_down >= 0 ? min(vk_down^(-1 / γ), 10 * A * k^α) : 10 * A * k^α
        μk_down = A * k^α - δ * k - c_down
        if μk_down < 0
            c, vk, μk = c_down, vk_down, μk_down
        else
            μk = 0.0
            c = A * k^α - δ * k
            vk = c^(-γ)
        end
    end
    vt = -(c^(1 - γ) / (1 - γ) + μk * vk - ρ * v)
    return (; vt), (; c, μk)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m_benchmark, stategrid, guess)

# ## The solution
#
# This calibration has a closed form, so we can check the whole policy and value function
# rather than only the steady state. The errors come from the finite-difference grid: they
# should be small, and shrink as the grid is refined.

ks = stategrid[:k]
c_closed = closed_form_consumption.(ks)
v_closed = closed_form_value.(ks)

policy_error = maximum(abs.(result.saved.c .- c_closed) ./ c_closed)
value_error = maximum(abs.(result.solution.v .- v_closed) ./ abs.(v_closed))
@printf("maximum relative policy error: %.2e\n", policy_error)
@printf("maximum relative value error: %.2e\n", value_error)

plot(ks, result.solution.v; xlabel = "capital k", ylabel = "value v(k)",
     label = "numerical")
plot!(ks, v_closed; linestyle = :dash, label = "closed form")

# Consumption rises with capital (left). The drift of capital ``\mu_k`` (right) is positive
# below the steady state ``\bar k`` and negative above it, so capital converges to
# ``\bar k``.

p1 = plot(ks, result.saved.c; xlabel = "capital k", ylabel = "consumption c(k)",
          label = "numerical")
plot!(p1, ks, c_closed; linestyle = :dash, label = "closed form")
p2 = plot(ks, result.saved.μk; xlabel = "capital k", ylabel = "capital drift μk", legend = false)
hline!(p2, [0.0]; color = :gray, linestyle = :dash)
vline!(p2, [k̄]; color = :red, linestyle = :dot)
plot(p1, p2; layout = (1, 2), size = (800, 300))
