# # Brunnermeier–Sannikov (2014): a macroeconomic model with a financial sector
#
# In Brunnermeier and Sannikov (2014), experts and households both hold capital. Experts are
# more productive, but they can issue equity only if they retain at least a fraction
# ``\chi`` of it. The single state ``x`` is the wealth share of experts.
#
# Let ``\Psi`` denote the share of capital operated by experts. The model has a **crisis
# region**, in which experts have too little wealth to operate all of the capital
# (``\Psi < 1``), and a **normal region** (``\Psi = 1``). Since experts retain a fraction
# ``\chi`` of the capital they operate, they hold ``\alpha_E = \chi\Psi/x`` of capital per
# unit of wealth. The volatility of the return on capital is ``\sigma + \sigma_q``, where
# ``\sigma_q`` is the volatility of the price of capital.
#
# Three functions are solved jointly: the wealth–consumption ratios ``p_E`` and ``p_H`` of
# experts and households, and the price of capital ``q``, which is determined by the
# allocation of capital between the two.

# ## Defining the model
#
# The parameters:

using EconPDEs, Plots

Base.@kwdef struct BrunnermeierSannikov
  ## Calibration uses Section 3.6 of the textbook chapter (the paper's r here appears to be a typo for ρH)
  ρE::Float64 = 0.06      # experts' rate of time preference (discount rate)
  ρH::Float64 = 0.05      # households' rate of time preference (discount rate)
  γ::Float64 = 2.0        # relative risk aversion
  ψ::Float64 = 0.5        # elasticity of intertemporal substitution
  δ::Float64 = 0.05       # depreciation rate of capital
  σ::Float64 = 0.1        # calibrated fundamental volatility of capital
  κ::Float64 = 10.0       # investment adjustment-cost parameter
  a::Float64 = 0.11       # experts' productivity (output per unit capital)
  alow::Float64 = 0.03    # households' productivity (output per unit capital)
  χlow::Float64 = 0.5     # minimum equity retention (skin-in-the-game floor)
end

# We solve the model at its default parameters:

m = BrunnermeierSannikov()

# ## Defining the grid
#
# We define the grid, a `NamedTuple` keyed by the wealth share of experts ``x``. It has 200
# points inside ``(0, 1)``, without the two boundaries.

xn = 200
stategrid = (; x = range(0, 1, length = xn+2)[2:(end-1)])

# ## Defining an initial guess
#
# We define the initial guess, a `NamedTuple` keyed by the three unknowns ``p_E``, ``p_H``,
# and ``q``, each constant over the grid. The PDE function below refers to the unknowns and
# their finite differences by these names (for instance, `pEx_up`).

guess = (; pE = 9 .* ones(xn), pH = 10 .* ones(xn), q = ones(xn))

# ## Defining the PDE
#
# We now write the equilibrium conditions as a function. It takes the current grid point
# `state` and the bundle `u` (each unknown and its finite-difference derivatives at that
# point), and it returns the time derivative of each unknown.
#
# Given ``q``, goods-market clearing gives ``\Psi``. The equation for ``q`` is then the
# condition for the allocation of capital. Experts produce ``(a - \underline{a})/q`` more
# per unit of capital value, but they require an extra risk premium
# ``\chi(\kappa_E - \kappa_H)(\sigma + \sigma_q)`` to hold it. The two are equal in the
# crisis region, and the first is larger in the normal region. Since ``\kappa_E`` and
# ``\kappa_H`` are proportional to ``\sigma + \sigma_q``, the two sides are equal at one
# level of the return volatility:
#
# ```math
# \bar\sigma_R = \sqrt{\frac{a - \underline{a}}{q\chi(\kappa_E - \kappa_H)/(\sigma + \sigma_q)}}.
# ```
#
# The condition is therefore that either ``\Psi < 1`` and
# ``\sigma + \sigma_q = \bar\sigma_R``, or ``\Psi = 1`` and
# ``\sigma + \sigma_q \leq \bar\sigma_R``. In one equation,
#
# ```math
# \min\left\{1 - \Psi,\; \frac{\bar\sigma_R}{\sigma + \sigma_q} - 1\right\} = 0.
# ```

function (m::BrunnermeierSannikov)(state::NamedTuple, u::NamedTuple)
  (; ρE, ρH, γ, ψ, δ, σ, κ, a, alow, χlow) = m
  (; x) = state
  (; pE, pEx_up, pEx_down, pExx, pH, pHx_up, pHx_down, pHxx, q, qx_up, qx_down, qxx) = u
  χ = max(χlow, x)
  ι = (q - 1) / κ
  Φ = log(q) / κ

  ## goods-market clearing: Ψ * a + (1 - Ψ) * alow - ι = q * (x / pE + (1 - x) / pH)
  Ψ = (q * (x / pE + (1 - x) / pH) + ι - alow) / (a - alow)
  αE = χ * Ψ / x
  αH = (1 - αE * x) / (1 - x)

  ## Volatilities. The allocation condition determines q from its value at lower x, so σq uses the
  ## backward difference of q. Those of pE and pH use central differences.
  σx = x * (αE - 1) * σ / (1 - x * (αE - 1) * qx_down / q)
  σq = qx_down / q * σx
  σpE = (pEx_up + pEx_down) / 2 / pE * σx
  σpH = (pHx_up + pHx_down) / 2 / pH * σx
  σE = αE * (σ + σq)
  σH = αH * (σ + σq)
  κE = γ * (σE - (1 / γ - 1) / (ψ - 1) * σpE)
  κH = γ * (σH - (1 / γ - 1) / (ψ - 1) * σpH)

  ## Drifts, with first derivatives upwinded on the drift of x
  μx = x * (1 - x) * (κE * σE - κH * σH + 1 / pH - 1 / pE - (σE - σH) * (σ + σq))
  if μx >= 0
    pEx, pHx, qx = pEx_up, pHx_up, qx_up
  else
    pEx, pHx, qx = pEx_down, pHx_down, qx_down
  end
  μpE = pEx / pE * μx + 0.5 * pExx / pE * σx^2
  μpH = pHx / pH * μx + 0.5 * pHxx / pH * σx^2
  μq = qx / q * μx + 0.5 * qxx / q * σx^2
  r = (a - ι) / q + Φ - δ + μq + σ * σq - (χ * κE + (1 - χ) * κH) * (σ + σq)

  ## Market Pricing
  pEt = -  pE * (1 / pE - ψ * ρE + (ψ - 1) * (r + κE * σE) + μpE - (ψ - 1) * γ / 2 * σE^2 + (2 - ψ - γ) / (2 * (ψ - 1)) * σpE^2 + (1 - γ) * σpE * σE)
  pHt = -  pH * (1 / pH - ψ * ρH + (ψ - 1) * (r + κH * σH) + μpH - (ψ - 1) * γ / 2 * σH^2 + (2 - ψ - γ) / (2 * (ψ - 1)) * σpH^2 + (1 - γ) * σpH * σH)

  ## Allocation of capital. σRbar is infinite when experts bear no more risk than households. The
  ## factor σ only sets the weight of the second condition relative to the first.
  σRbar = sqrt((a - alow) / (q * χ * max((κE - κH) / (σ + σq), 0)))
  qt = - min(1 - Ψ, σ * (σRbar / (σ + σq) - 1))

  d = Ψ * a + (1 - Ψ) * alow - ι
  μR = r + (χ * κE + (1 - χ) * κH) * (σ + σq)
  (; pEt, pHt, qt), (; x, r, μx, σx, Ψ, κE, κH, σE, σH, σq, qx, qxx, μq, Φ, χ, d, μR)
end

# ## Solving the model
#
# With the grid, guess, and equation in hand, `pdesolve` solves the stationary system:

result = pdesolve(m, stategrid, guess)

# ## What matters for convergence
#
# The price of capital ``q`` is hard to solve for, because it depends on its own slope
# through ``\sigma_q`` and has a kink at the end of the crisis region. Four choices matter
# for convergence:
#
# * **Let ``q`` adjust gradually.** The allocation of capital is a static condition, but we
#   do not mark it as algebraic (`is_algebraic`). It would then hold exactly from the first
#   step, so the solver would have to find the whole price function and the end of the
#   crisis region at once, which typically fails. With a time step, both adjust gradually.
#   The stationary solution, where `qt = 0`, is the same.
# * **Write the two regions as one equation.** With the minimum above, ``q`` also adjusts
#   gradually when a grid point moves from one region to the other. Solving for ``\Psi``
#   with an `upper_bound` of one is less reliable. The likely reason is that the time step
#   does not apply where the bound binds: ``\Psi`` can jump to one in a single step, and the
#   end of the crisis region jumps with it.
# * **Compare volatilities rather than risk premia.** The premium
#   ``(\kappa_E - \kappa_H)(\sigma + \sigma_q)`` is the same for ``\sigma + \sigma_q`` and
#   its opposite. The condition on premia therefore also has spurious solutions, in which
#   ``q`` jumps and the return volatility is negative, and the solver often converges to
#   them.
# * **Use the backward difference of ``q`` in ``\sigma_q``.** This is upwinding. In the
#   crisis region, a steeper ``q`` raises ``\sigma_q``, which raises `qt`. The slope of
#   ``q`` therefore enters the equation like a negative drift, which requires the backward
#   difference. With the forward difference, the coefficient on ``q`` at the grid point has
#   the wrong sign, so the iteration is unstable and the solver fails.
#
# The choice of ``q`` rather than ``\Psi`` as the third unknown matters less: with the same
# equation and the same starting point, both converge in a similar number of steps. We use
# ``q`` because the equations involve its derivatives (through ``\sigma_q`` and ``\mu_q``),
# which `pdesolve` then provides.

# ## The solution
#
# The price of capital ``q`` is low when experts have little wealth (the crisis region). It
# rises with their wealth share until they operate all of the capital (``\Psi = 1``, around
# ``x = 0.18``). It then declines slowly, because experts consume a larger fraction of their
# wealth than households.
#
# The price has a kink where ``\Psi`` reaches one. The drift ``\mu_q`` and the interest rate
# ``r`` therefore have a downward spike there, which gets deeper and narrower as the grid
# gets finer.

xs = stategrid[:x]
plot(xs, result.solution.q; xlabel = "experts' wealth share x", ylabel = "capital price q", legend = false)
