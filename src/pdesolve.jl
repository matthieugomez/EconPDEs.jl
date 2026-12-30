function _reject_pdesolve_lower_level_keywords(kwargs)
    haskey(kwargs, :jac) && throw(ArgumentError("`jac` is only supported by `finiteschemesolve`; `pdesolve` constructs the discretized residual internally."))
    haskey(kwargs, :jac_prototype) && throw(ArgumentError("`jac_prototype` is only supported by `finiteschemesolve`; `pdesolve` builds the stencil sparsity pattern internally."))
    haskey(kwargs, :colorvec) && throw(ArgumentError("`colorvec` is only supported by `finiteschemesolve`; `pdesolve` computes the stencil coloring internally."))
    haskey(kwargs, :fdcache) && throw(ArgumentError("`fdcache` is internal and cannot be passed to `pdesolve`."))
    haskey(kwargs, :monotonicity_check) && throw(ArgumentError("`monotonicity_check` is internal; use `check_monotonicity` instead."))
    return nothing
end

function _reject_time_dependent_stationary_keywords(kwargs)
    for keyword in (:Δ, :scale, :minΔ, :maxΔ, :max_residual_growth)
        haskey(kwargs, keyword) && throw(ArgumentError("`$keyword` only applies to stationary pseudo-transient continuation; time-dependent `pdesolve(..., τs)` uses the spacing of `τs` as the time step."))
    end
    return nothing
end

"""
    pdesolve(pde, grid, guess [, τs]; kwargs...)

Solve a system of nonlinear ODEs/PDEs — typically Hamilton–Jacobi–Bellman equations —
by finite differences. Handles an arbitrary number of coupled unknown functions on a
state grid with any positive number of state variables.

### Positional arguments
* `pde`: the local equation, a function `(state, u) -> out` (or `(state, u, t) -> out` for a
  time-dependent equation), where
    - `state` is a `NamedTuple` with the current grid point (one entry per state variable),
    - `u` is a `NamedTuple` with each unknown function and its finite-difference derivatives
      at that point (e.g. `v`, `vk_up`, `vk_down`, `vkk`, …),
    - `out` is a `NamedTuple` with one time derivative per unknown (e.g. `(; vt)`).
  `pde` may also return a second `NamedTuple` of objects to save on the grid; these are
  returned in `result.saved`. In a time-dependent problem, a third positional argument
  always receives the time, even if it has a default value.
* `grid`: a `NamedTuple` (or `OrderedDict`) mapping each state variable name to a strictly
  increasing `AbstractVector` (its grid), e.g. `(; k = range(...))`.
* `guess`: a `NamedTuple` (or `OrderedDict`) mapping each unknown name to an array of initial
  values with the same shape as the grid. For a time-dependent problem, it is the terminal
  value at `τs[end]`.
* `τs` (optional): an increasing time grid. The equation is then solved backward from
  `τs[end]`, and each solution array gains a trailing time dimension:
  `result.solution.v[.., i]` is the solution at time `τs[i]`.

### Keyword arguments
* `bc`: boundary derivatives, a `NamedTuple` (or `OrderedDict`) mapping
  `Symbol(unknown, state)` to a `(lower, upper)` tuple (scalars, or arrays matching the
  boundary slice). Entries may be given for any subset of (unknown, state) pairs; omitted
  pairs default to reflecting boundaries (zero first derivative at the boundary). Both
  entries are `∂v/∂state` oriented in the increasing-state direction.
* `is_algebraic`: a `NamedTuple` (or `OrderedDict`) of `Bool`s marking equations that are
  algebraic (no time derivative) rather than PDEs, e.g. `is_algebraic = (; p = true)`.
  Omitted unknowns default to `false`. In a stationary problem, marking an equation as
  algebraic is equivalent to setting `Δ = Inf` for that unknown.
* `lower_bound`, `upper_bound`: lower/upper bounds on the unknowns for HJB variational
  inequalities (optimal stopping), solved as a mixed complementarity problem. Pass either
  arrays in the same order as the unknowns or a `NamedTuple`/`OrderedDict` with the same
  names as `guess`. Default to `-Inf`/`Inf` (unbounded).
* `alg = :newton`: NLsolve method used for each nonlinear solve; `:trust_region` is also
  supported. To use a NonlinearSolve.jl algorithm instead, load NonlinearSolve and pass
  an algorithm object, for example `alg = NonlinearSolve.TrustRegion()`.
* `abstol`: convergence tolerance on the residual norm, the largest residual (in absolute
  value) across grid points and unknowns. Defaults to `sqrt(eps())`.
* `maxiters`: maximum number of pseudo-transient iterations. Defaults to 100.
* `Δ`: initial pseudo-transient time step for stationary problems. Defaults to `1.0`;
  pass `Δ = Inf` to solve the stationary residual in one nonlinear solve, with no
  continuation. May also be a `NamedTuple`/`OrderedDict` giving one step per unknown
  (scalars or grid-sized arrays; omitted unknowns default to `1.0`). For instance, with a
  market-clearing equation `rt = r - r_implied`, `Δ = (; v = 100.0, r = 1.0)` lets the
  value function adjust faster than the interest rate. An equation written with the
  opposite sign (`rt = r_implied - r`) needs a negative step. `±Inf` entries disable
  damping for that unknown. The entries fix a relative profile; the continuation scales
  all of them by one common adaptive factor. Not accepted when a time grid `τs` is
  supplied; then the spacing of `τs` is the time step.
* `verbose`: print a one-line problem summary, convergence progress, and a final
  convergence summary. Defaults to `true`. With `verbose = false` a successful solve
  prints nothing — convergence failures are still reported with `@warn` — so `pdesolve`
  can run inside a loop (e.g. an estimation) without flooding the log.
* `warn`: report convergence failures with `@warn` even when `verbose = false`. Defaults
  to `true`. Pass `warn = false` when the caller checks `result.converged` itself and a
  failure is an expected outcome (e.g. probing whether a guess is already good enough
  for a one-shot `Δ = Inf` solve).
* Further stationary solver knobs (`scale`, `minΔ`, `maxΔ`, `max_residual_growth`) are
  forwarded to [`finiteschemesolve`](@ref). Further inner-solve knobs (`inner_maxiters`,
  `inner_abstol`, `inner_verbose`) are also accepted for time-dependent problems, where
  they default to `maxiters`, `abstol`, and `false`.
* `check_monotonicity`: if true, warn when the assembled residual Jacobian has same-variable
  spatial off-diagonal entries with the wrong monotonicity sign, given the direction of the
  unknown's `Δ`. Algebraic equations are not checked. Defaults to false. A flipped
  relaxation direction — a residual-Jacobian diagonal opposite in sign to the unknown's
  pseudo-time step at every grid point, e.g. returning `RHS - ρv` instead of `-(RHS - ρv)`
  with a positive `Δ` — is detected per unknown and warned about regardless of this option
  (whenever the unknown's `Δ` entry is finite).
* `monotonicity_tol`: tolerance for the monotonicity check. Defaults to 1e-6.
* `monotonicity_max_warnings`: maximum number of monotonicity warnings to print. Defaults to 5.

Returns an `EconPDEResult` with fields `solution` (a `NamedTuple` with the solved unknowns),
`residual_norm`, and `saved` (a `NamedTuple` with the saved objects, together with the solved
unknowns, or an empty `NamedTuple` if the PDE saves nothing). For a time-dependent problem,
`residual_norm[i]` is the residual of the implicit step that solves for time `τs[i]` (zero at
the terminal time, which is given). `result.converged` reports whether the residual met the
tolerance (across all times, for a time-dependent problem).
"""
function pdesolve(pde, @nospecialize(grid), @nospecialize(guess), τs::Union{Nothing, AbstractVector} = nothing; is_algebraic = nothing, bc = nothing, lower_bound = nothing, upper_bound = nothing, abstol = sqrt(eps()), verbose = true, warn = true, alg = :newton, maxiters = 100, check_monotonicity = false, monotonicity_tol = 1e-6, monotonicity_max_warnings = 5, kwargs...)
    _reject_removed_solver_keywords(kwargs)
    _reject_pdesolve_lower_level_keywords(kwargs)
    # `grid`, `guess`, `is_algebraic`, and `bc` may be passed either as an OrderedDict or as a
    # NamedTuple. Normalize to a NamedTuple so everything below runs on one uniform representation.
    grid = _asnamedtuple(grid)
    # The solver works in floating point, even when the guess is an array of integers.
    guess = map(v -> Float64.(v), _asnamedtuple(guess))
    _check_generated_names(collect(keys(grid)), collect(keys(guess)))
    stategrid = StateGrid(grid)
    S = size(stategrid)
    for (name, v) in pairs(guess)
        size(v) == S || throw(ArgumentError("the initial guess (e.g. terminal value) for `$name` has size $(size(v)) but the state grid has size $S"))
        all(isfinite, v) || throw(ArgumentError("the initial guess (e.g. terminal value) for `$name` contains NaN or Inf"))
    end
    is_algebraic = _fill_is_algebraic(is_algebraic, guess, S)
    # Concatenate the per-unknown arrays into one array with a trailing unknown dimension.
    guess_array = cat(values(guess)...; dims = ndims(first(values(guess))) + 1)
    is_algebraic_array = cat(values(is_algebraic)...; dims = ndims(first(values(is_algebraic))) + 1)
    bc_array = _bc_array(bc, guess, grid)
    lower_bound_array = _bound_array(lower_bound, guess, -Inf, :lower_bound)
    upper_bound_array = _bound_array(upper_bound, guess, Inf, :upper_bound)
    # create sparsity pattern and its coloring (closed-form, from the stencil structure)
    jac_prototype = sparse_jacobian(stategrid, guess)
    colorvec = stencil_colors(S, length(guess))
    # the sign-convention check runs by default; the stencil (monotonicity) warnings are opt-in
    monotonicity_check = MonotonicityChecker(stategrid, guess; tol = monotonicity_tol, max_warnings = monotonicity_max_warnings, check_stencils = check_monotonicity)
    if τs === nothing
        # a NamedTuple/OrderedDict Δ gives one pseudo-time step per unknown; expand it over
        # the grid into the flat per-equation vector understood by `finiteschemesolve`
        if haskey(kwargs, :Δ) && (kwargs[:Δ] isa Union{NamedTuple, AbstractDict})
            kwargs = merge((; kwargs...), (; Δ = vec(_delta_array(kwargs[:Δ], guess, S))))
        elseif haskey(kwargs, :Δ) && (kwargs[:Δ] isa AbstractVector) && length(kwargs[:Δ]) != prod(S) * length(guess)
            # catch the natural mistake of passing one entry per unknown before it reaches
            # `finiteschemesolve`, whose error counts flattened equations, not unknowns
            throw(ArgumentError("a vector `Δ` must have one entry per equation, i.e. length $(prod(S) * length(guess)) (grid points × unknowns): got length $(length(kwargs[:Δ])). To set one time step per unknown, pass a NamedTuple, e.g. `Δ = (; $(first(keys(guess))) = 1.0)`."))
        end
        return _solve_stationary(pde, stategrid, guess, guess_array, is_algebraic_array, bc_array, lower_bound_array, upper_bound_array, jac_prototype, colorvec, monotonicity_check; abstol = abstol, verbose = verbose, warn = warn, alg = alg, maxiters = maxiters, kwargs...)
    else
        _reject_time_dependent_stationary_keywords(kwargs)
        _check_time_grid(τs)
        return _solve_backward(pde, stategrid, guess, τs, guess_array, is_algebraic_array, bc_array, lower_bound_array, upper_bound_array, jac_prototype, colorvec, monotonicity_check; abstol = abstol, verbose = verbose, warn = warn, alg = alg, maxiters = maxiters, kwargs...)
    end
end

# Stationary problem: one pseudo-transient continuation solve of the stationary residual.
function _solve_stationary(pde, stategrid::StateGrid, @nospecialize(guess), guess_array, is_algebraic_array, bc_array, lower_bound_array, upper_bound_array, jac_prototype, colorvec, monotonicity_check; abstol, verbose, warn, alg, maxiters, kwargs...)
    ynames = tuple(keys(guess)...)
    solutionnames = Val(ynames)
    saved = _init_saved(pde, stategrid, solutionnames, ynames, guess_array, bc_array)
    _check_initial_residual(pde, stategrid, solutionnames, ynames, guess_array, bc_array, lower_bound_array, upper_bound_array, "the initial guess")
    verbose && println("Solving for ", _problem_description(guess, stategrid))
    residual! = (ydot, yvec) -> pde!(pde, stategrid, solutionnames, ydot, yvec, bc_array, size(guess_array))
    y_array, residual_norm = finiteschemesolve(ResidualWrapper(residual!), vec(guess_array); is_algebraic = vec(is_algebraic_array), jac_prototype = jac_prototype, colorvec = colorvec, lower_bound = vec(lower_bound_array), upper_bound = vec(upper_bound_array), abstol = abstol, verbose = verbose, warn = warn, alg = alg, maxiters = maxiters, monotonicity_check = monotonicity_check, kwargs...)
    y_array = reshape(y_array, size(guess_array)...)
    # split the concatenated solution array back into one named array per unknown
    solution = NamedTuple{ynames}(ntuple(k -> collect(selectdim(y_array, ndims(y_array), k)), length(ynames)))
    if saved === nothing
        saved = NamedTuple()
    else
        _fill_saved!(saved, pde, stategrid, solutionnames, y_array, bc_array)
        saved = merge(solution, saved)
    end
    return EconPDEResult(solution, residual_norm, saved, abstol)
end

# Time-dependent problem: starting from the terminal condition at τs[end], take one
# implicit time step per interval of the time grid, recording the solution at each time.
function _solve_backward(pde, stategrid::StateGrid, @nospecialize(guess), τs, guess_array, is_algebraic_array, bc_array, lower_bound_array, upper_bound_array, jac_prototype, colorvec, monotonicity_check; abstol, verbose, warn = true, alg, maxiters = 100, inner_maxiters = maxiters, inner_abstol = abstol, inner_verbose = false, kwargs...)
    ynames = tuple(keys(guess)...)
    solutionnames = Val(ynames)
    S = size(stategrid)
    N = length(S)
    # one array per unknown, with a trailing time dimension: solution.v[.., i] is the value at τs[i]
    solution = NamedTuple{ynames}(ntuple(_ -> Array{Float64}(undef, S..., length(τs)), length(ynames)))
    # the PDE function may or may not take a time argument; check once, not at every time step
    has_time = _pde_has_time_argument(pde, stategrid, solutionnames, guess_array, bc_array, τs[end]; warn = warn)
    pde_terminal = has_time ? ((state, u) -> pde(state, u, τs[end])) : pde
    _check_initial_residual(pde_terminal, stategrid, solutionnames, ynames, guess_array, bc_array, lower_bound_array, upper_bound_array, "the terminal condition (τ = $(τs[end]))")
    # scratch arrays on the state grid, refilled at each time and copied into the time slices
    saved_scratch = _init_saved(pde_terminal, stategrid, solutionnames, ynames, guess_array, bc_array)
    if saved_scratch === nothing
        saved = NamedTuple()
    else
        saved = merge(solution, map(_ -> Array{Float64}(undef, S..., length(τs)), saved_scratch))
    end
    y_array = guess_array
    # residual_norms[i] is the residual of the implicit step that solves for the time τs[i];
    # the terminal time is given, not solved for, so its entry stays at zero
    residual_norms = zeros(length(τs))
    # each step is solved to `inner_abstol`, so do not hold it to a tighter tolerance
    tolerance = max(abstol, inner_abstol)
    # the sparsity pattern is fixed, so build the coloring and Jacobian cache once
    # rather than inside every backward time step
    J0c, fdcache = _sparse_fd_setup(jac_prototype, vec(guess_array), colorvec)
    tstart = time()
    if verbose
        @printf "Solving for %s, backward from τ = %g to %g (%d steps)\n" _problem_description(guess, stategrid) τs[end] τs[1] (length(τs) - 1)
        @printf "    Time Residual\n"
        @printf "-------- --------\n"
    end
    for iτ in length(τs):(-1):1
        for (k, name) in enumerate(ynames)
            copyto!(selectdim(solution[name], N + 1, iτ), selectdim(y_array, N + 1, k))
        end
        pde_onestep = has_time ? ((state, u) -> pde(state, u, τs[iτ])) : pde
        if saved_scratch !== nothing
            _fill_saved!(saved_scratch, pde_onestep, stategrid, solutionnames, y_array, bc_array)
            for (name, v) in pairs(saved_scratch)
                copyto!(selectdim(saved[name], N + 1, iτ), v)
            end
        end
        if iτ > 1
            # the step is implicit: it evaluates the equation at the time it solves for
            pde_implicit = has_time ? ((state, u) -> pde(state, u, τs[iτ-1])) : pde
            residual! = (ydot, yvec) -> pde!(pde_implicit, stategrid, solutionnames, ydot, yvec, bc_array, size(guess_array))
            y_array, residual_norms[iτ-1] = implicit_timestep(ResidualWrapper(residual!), vec(y_array), τs[iτ] - τs[iτ-1]; is_algebraic = vec(is_algebraic_array), verbose = inner_verbose, maxiters = inner_maxiters, alg = alg, jac_prototype = J0c, fdcache = fdcache, lower_bound = vec(lower_bound_array), upper_bound = vec(upper_bound_array), abstol = inner_abstol, monotonicity_check = monotonicity_check, kwargs...)
            if verbose
                @printf "%8g %8.2e\n" τs[iτ-1] residual_norms[iτ-1]
            end
            # an unconverged step would otherwise be silently accepted and propagated
            # to all earlier times; `!(x <= tol)` also catches a NaN residual
            if warn && !(residual_norms[iτ-1] <= tolerance)
                if isnan(residual_norms[iτ-1])
                    @warn "the implicit time step at τ = $(τs[iτ-1]) failed: the PDE function returned NaN or Inf, or threw a `DomainError`, during the solve; the solution at this and earlier times may be inaccurate — try a finer time grid, and check the PDE for divisions by zero, or logs and fractional powers of nonpositive numbers"
                else
                    @warn "the implicit time step at τ = $(τs[iτ-1]) did not converge (residual norm: $(@sprintf("%.2e", residual_norms[iτ-1]))); the solution at this and earlier times may be inaccurate — try a finer time grid or more `inner_maxiters`"
                end
            end
            y_array = reshape(y_array, size(guess_array)...)
        end
    end
    if verbose
        nfailed = count(x -> !(x <= tolerance), residual_norms)
        elapsed = time() - tstart
        # Format fast solves in milliseconds so they do not display as "0.0s".
        elapsed_text = elapsed < 1 ? @sprintf("%.0fms", 1000 * elapsed) : @sprintf("%.1fs", elapsed)
        if nfailed == 0
            @printf "Completed %d time steps (%s)\n" (length(τs) - 1) elapsed_text
        else
            @printf "Completed %d time steps (%s): %d steps did not converge\n" (length(τs) - 1) elapsed_text nfailed
        end
    end
    return EconPDEResult(solution, residual_norms, saved, tolerance)
end

# Evaluate the residual once at the starting point and, if any time derivative is NaN or
# Inf, report it in the user's own vocabulary — which equation, at how many grid points, at
# which state values — instead of letting the lower-level solver fail with a message
# about the assembled residual `G!` (or NLsolve fail with raw equation indices). With
# bounds, an infinite time derivative is harmless where the bound binds.
function _check_initial_residual(pde, stategrid::StateGrid, solutionnames, ynames, y_array::AbstractArray, bc_array, lower_bound_array, upper_bound_array, description::String)
    ydot_array = similar(y_array, Float64)
    pde!(pde, stategrid, solutionnames, ydot_array, y_array, bc_array)
    _apply_minmax_mcp_residual!(ydot_array, y_array, lower_bound_array, upper_bound_array)
    all(isfinite, ydot_array) && return nothing
    io = IOBuffer()
    print(io, "the PDE function returns NaN or Inf at ", description, ":")
    N = ndims(stategrid)
    for (k, name) in enumerate(ynames)
        slice = selectdim(ydot_array, N + 1, k)
        n = count(!isfinite, slice)
        n == 0 && continue
        I = CartesianIndices(size(slice))[findfirst(!isfinite, slice)]
        state = join((_format_state_value(s, stategrid.x[d][I[d]]) for (d, s) in enumerate(keys(stategrid.x))), ", ")
        print(io, "\n  `", Symbol(name, :t), "` is ", slice[I], " at ", n, " of ", length(slice), " grid points, e.g. at (", state, ")")
    end
    print(io, "\nCheck the PDE function at these states — common causes are a division by zero, or the log or a negative power of zero, often at a grid boundary or where the initial guess is flat.")
    throw(ArgumentError(String(take!(io))))
end

function _format_state_value(name, value)
    # Real-valued states are easier to scan with compact numeric formatting.
    formatted = value isa Real ? @sprintf("%.6g", value) : sprint(show, value)
    return string(name, " = ", formatted)
end

# e.g. "2 unknowns (pA, pB) on grid x×z = 30×40" — shared by both solve paths
function _problem_description(@nospecialize(guess), stategrid::StateGrid)
    n = length(guess)
    string(n, n == 1 ? " unknown (" : " unknowns (", join(keys(guess), ", "),
           ") on grid ", join(string.(keys(stategrid.x)), "×"), " = ", join(size(stategrid), "×"))
end

function _asnamedtuple(x)
    x isa NamedTuple && return x
    # A plain Dict is rejected: its iteration order is arbitrary, and the order of names
    # determines how solution arrays are laid out.
    x isa Dict && throw(ArgumentError("pass a NamedTuple, e.g. `(; k = ...)`, or an OrderedDict — a Dict has no fixed iteration order, and the order of the names determines how arrays are laid out"))
    return NamedTuple(x)
end

function _check_time_grid(τs)
    isempty(τs) && throw(ArgumentError("the time grid `τs` must contain at least one time"))
    previous = first(τs)
    (previous isa Real && isfinite(previous)) || throw(ArgumentError("the time grid `τs` must contain finite real numbers"))
    for t in Iterators.drop(τs, 1)
        (t isa Real && isfinite(t)) || throw(ArgumentError("the time grid `τs` must contain finite real numbers"))
        t > previous || throw(ArgumentError("the time grid `τs` must be strictly increasing"))
        previous = t
    end
    return nothing
end

function _pde_has_time_argument(pde, stategrid::StateGrid, solutionnames, y_array::AbstractArray, bc_array, t; warn = true)
    i0 = first(eachindex(stategrid))
    state = stategrid[i0]
    derivatives = differentiate(solutionnames, stategrid, y_array, i0, bc_array)
    if applicable(pde, state, derivatives, t)
        # An optional third argument is ambiguous: it could be the time or a parameter.
        warn && applicable(pde, state, derivatives) && @warn "the PDE function accepts both `(state, u)` and `(state, u, t)`: its third argument is set to the time. If that argument is not the time, pass a two-argument function instead, e.g. `(state, u) -> pde(state, u)`." maxlog = 1
        return true
    elseif applicable(pde, state, derivatives)
        return false
    end
    throw(ArgumentError("the PDE function must accept either `(state, u)` or `(state, u, t)` at the supplied grid and time types"))
end

# Derivative fields are named by concatenation (unknown * state * suffix), so some
# combinations of names generate the same field twice — e.g. states `(k, a)` with
# unknowns `(v, vk)` both generate `vka_up`. Without this check, the collision surfaces
# as a lowering error inside the @generated `differentiate` with no hint that the
# user's naming choice is the cause.
function _check_generated_names(statenames::Vector{Symbol}, ynames::Vector{Symbol})
    seen = Dict{Symbol, String}()
    function register!(name::Symbol, desc::String)
        if haskey(seen, name)
            throw(ArgumentError("ambiguous names: the field `$name` would mean both $(seen[name]) and $desc. Derivative fields are named by concatenating the unknown and state names (e.g. `v` and `k` give `vk_up`); rename one of the state variables or unknown functions so the generated names are unambiguous."))
        end
        seen[name] = desc
    end
    for s in ynames
        register!(s, "the value of unknown `$s`")
        for x in statenames
            register!(Symbol(s, x, :_up), "the forward derivative of `$s` in `$x`")
            register!(Symbol(s, x, :_down), "the backward derivative of `$s` in `$x`")
            register!(Symbol(s, x, x), "the second derivative of `$s` in `$x`")
        end
        for (i1, x1) in enumerate(statenames)
            for x2 in statenames[(i1 + 1):end]
                register!(Symbol(s, x1, x2), "the cross derivative of `$s` in `$x1`, `$x2`")
                register!(Symbol(s, x1, x2, :_up), "the directional (main-diagonal) cross derivative of `$s` in `$x1`, `$x2`")
                register!(Symbol(s, x1, x2, :_down), "the directional (anti-diagonal) cross derivative of `$s` in `$x1`, `$x2`")
            end
        end
    end
    return nothing
end

function _fill_is_algebraic(is_algebraic, guess, S)
    # Defaults to all-false, one Bool per grid point, with the same names/order as `guess`.
    is_algebraic === nothing && return map(_ -> fill(false, S), guess)
    ia = _asnamedtuple(is_algebraic)
    extra = setdiff(keys(ia), keys(guess))
    isempty(extra) || throw(ArgumentError("`is_algebraic` contains names that are not in the initial guess: $(collect(extra)); valid names are $(collect(keys(guess)))"))
    # follow the order of the guess, so the flags line up with the right unknowns; omitted
    # unknowns are not algebraic
    NamedTuple{keys(guess)}(map(n -> _algebraic_array(get(ia, n, false), S, n), keys(guess)))
end

function _algebraic_array(value, S, name)
    value isa Bool && return fill(value, S)
    if value isa AbstractArray
        size(value) == S || throw(ArgumentError("`is_algebraic.$name` has size $(size(value)) but the state grid has size $S"))
        all(x -> x isa Bool, value) || throw(ArgumentError("`is_algebraic.$name` must be a Bool or an array of Bools"))
        return collect(value)
    end
    throw(ArgumentError("`is_algebraic.$name` must be a Bool or an array of Bools"))
end

function _bc_array(bc, guess, grid)
    # One array of boundary derivatives per unknown (second-to-last dimension) and state (last
    # dimension): states cannot share one, because they overlap at the corners of the grid.
    # `nothing` stands for reflecting boundaries: zero derivative for every such pair.
    bc === nothing && return nothing
    bc = _asnamedtuple(bc)
    keys_grid = collect(keys(grid))
    valid = [Symbol(yname, s) for yname in keys(guess) for s in keys_grid]
    for key in keys(bc)
        key in valid || throw(ArgumentError("unknown `bc` entry `$key`: valid entries are $(valid), i.e. Symbol(unknown, state)"))
    end
    out = zeros(size(first(values(guess)))..., length(guess), length(grid))
    for (k, yname) in enumerate(keys(guess))
        for (d, s) in enumerate(keys_grid)
            key = Symbol(yname, s)
            # entries may be given for any subset of (unknown, state) pairs;
            # omitted pairs keep the reflecting default (zero boundary derivative)
            haskey(bc, key) || continue
            lo, hi = bc[key]
            bck = selectdim(selectdim(out, ndims(out), d), ndims(out) - 1, k)
            selectdim(bck, d, 1) .= lo
            selectdim(bck, d, size(bck, d)) .= hi
        end
    end
    return out
end

function _bound_array(bound, guess, default, keyword::Symbol)
    S = size(first(values(guess)))
    F = length(guess)
    if bound === nothing
        return fill(default, S..., F)
    elseif bound isa Number
        return fill(Float64(bound), S..., F)
    elseif bound isa NamedTuple || bound isa AbstractDict
        b = _asnamedtuple(bound)
        issetequal(keys(b), keys(guess)) || throw(ArgumentError("`$keyword` must have the same names as the initial guess: got $(collect(keys(b))), expected $(collect(keys(guess)))"))
        arrays = NamedTuple{keys(guess)}(map(n -> _bound_component(b[n], S, keyword, n), keys(guess)))
        return cat(values(arrays)...; dims = length(S) + 1)
    elseif bound isa AbstractArray
        if size(bound) == (S..., F)
            return Float64.(bound)
        elseif F == 1 && size(bound) == S
            return reshape(Float64.(bound), S..., 1)
        elseif length(bound) == prod(S) * F
            return reshape(Float64.(vec(bound)), S..., F)
        else
            throw(ArgumentError("`$keyword` has size $(size(bound)) but must have size $S for one unknown, size $(tuple(S..., F)) for all unknowns, or length $(prod(S) * F) when flattened"))
        end
    end
    throw(ArgumentError("`$keyword` must be a scalar, an array, or a NamedTuple/OrderedDict with the same names as the initial guess"))
end

function _bound_component(value, S, keyword::Symbol, name)
    value isa Number && return fill(Float64(value), S)
    if value isa AbstractArray
        size(value) == S || throw(ArgumentError("`$keyword.$name` has size $(size(value)) but the state grid has size $S"))
        return Float64.(value)
    end
    throw(ArgumentError("`$keyword.$name` must be a scalar or an array with the same size as the state grid"))
end

# Expand a per-unknown Δ (NamedTuple/OrderedDict of scalars or grid-sized arrays) into one
# array of pseudo-time steps with a trailing unknown dimension, like the bound arrays.
# Omitted unknowns keep the default step 1.0; signs and ±Inf pass through (validated in
# `finiteschemesolve`).
function _delta_array(Δ, @nospecialize(guess), S)
    Δnt = _asnamedtuple(Δ)
    extra = setdiff(keys(Δnt), keys(guess))
    isempty(extra) || throw(ArgumentError("`Δ` contains names that are not in the initial guess: $(collect(extra)); valid names are $(collect(keys(guess)))"))
    out = ones(S..., length(guess))
    for (k, name) in enumerate(keys(guess))
        haskey(Δnt, name) || continue
        out_k = selectdim(out, ndims(out), k)
        value = Δnt[name]
        if value isa Number
            out_k .= Float64(value)
        elseif value isa AbstractArray && size(value) == S
            out_k .= Float64.(value)
        else
            throw(ArgumentError("`Δ.$name` must be a real number or an array with the same size as the state grid $S"))
        end
    end
    return out
end

# Call the PDE function once at the first grid point to learn whether it returns a second
# NamedTuple of objects to save on the grid; if so, allocate one array per saved object.
function _init_saved(pde, stategrid::StateGrid, solutionnames, ynames, y_array::AbstractArray, bc_array)
    i0 = first(eachindex(stategrid))
    derivatives = differentiate(solutionnames, stategrid, y_array, i0, bc_array)
    result = pde(stategrid[i0], derivatives)
    residual, optional = _split_pde_output(result)
    _check_residual_names(residual, ynames)
    optional === nothing && return nothing
    return map(_ -> Array{Float64}(undef, size(stategrid)), optional)
end

function _split_pde_output(result)
    # Single-return models give residuals; two-return models give residuals plus saved objects.
    result isa NamedTuple && return result, nothing
    result isa Tuple{<:NamedTuple, <:NamedTuple} && return result
    throw(ArgumentError("the PDE function must return a NamedTuple of time derivatives, e.g. `(; vt)`, optionally followed by a second NamedTuple of objects to save on the grid — got a value of type $(typeof(result))"))
end

function _check_residual_names(residual::NamedTuple, ynames)
    expected = map(n -> Symbol(n, :t), ynames)
    missing_names = setdiff(expected, keys(residual))
    isempty(missing_names) || throw(ArgumentError("the PDE function must return one time derivative per unknown, named `Symbol(unknown, :t)`: expected $(collect(expected)), got $(collect(keys(residual)))"))
    extra = setdiff(keys(residual), expected)
    isempty(extra) || @warn "the PDE function returns fields that do not correspond to any unknown; they are ignored (return a second NamedTuple to save objects on the grid)" ignored = collect(extra) expected = collect(expected)
    return nothing
end

# evaluate the PDE function on the whole grid and record its saved objects, matched by name:
# branches of the PDE function may return them in different orders. `saved` is not specialized
# on, because compilation then takes minutes with a dozen saved objects.
function _fill_saved!(@nospecialize(saved), pde, stategrid::StateGrid, solutionnames, y_array::AbstractArray, bc_array)
    for i in eachindex(stategrid)
        solution = differentiate(solutionnames, stategrid, y_array, i, bc_array)
        outi = pde(stategrid[i], solution)[2]
        for name in keys(saved)
            saved[name][i] = outi[name]
        end
    end
end

# create pde! that accepts and returns AbstractVector rather than AbstractArrays
function pde!(pde, stategrid::StateGrid, solutionnames, ydot::AbstractVector, y::AbstractVector, bc_array, ysize::NTuple)
    y_array = reshape(y, ysize...)
    ydot_array = reshape(ydot, ysize...)
    vec(pde!(pde, stategrid, solutionnames, ydot_array, y_array, bc_array))
end

function pde!(pde, stategrid::StateGrid, solutionnames, ydot_array::AbstractArray, y_array::AbstractArray, bc_array)
    for i in eachindex(stategrid)
        solution = differentiate(solutionnames, stategrid, y_array, i, bc_array)
        outi = pde(stategrid[i], solution)
        if isa(outi[1], Number)
            _write_residual!(ydot_array, solutionnames, outi, i)
        else
            _write_residual!(ydot_array, solutionnames, outi[1], i)
        end
    end
    return ydot_array
end

# write the returned time derivatives (`vt`, …) into slot i of each unknown's slice of ydot
@generated function _write_residual!(ydot_array::AbstractArray, ::Val{solnames}, outi::NamedTuple, i::CartesianIndex) where {solnames}
    N = length(solnames)
    quote
         $(Expr(:meta, :inline))
         $(Expr(:block, [Expr(:call, :setindex!, :ydot_array, Expr(:call, :getproperty, :outi, Meta.quot(Symbol(solnames[k], :t))), :i, k) for k in 1:N]...))
    end
end
