using Test
using Logging
using SparseArrays
using OrderedCollections: OrderedDict
using EconPDEs

# NonlinearSolve is optional: EconPDEs loads and precompiles with NLsolve alone, then the
# extension activates when a user explicitly loads NonlinearSolve.
@test Base.get_extension(EconPDEs, :EconPDEsNonlinearSolveExt) === nothing
using NonlinearSolve
@test Base.get_extension(EconPDEs, :EconPDEsNonlinearSolveExt) !== nothing

#========================================================================================
Shared model: deterministic neoclassical growth (closed-form steady state to check).
========================================================================================#

const A = 0.5
const α = 0.3
const δ = 0.05
const ρ = 0.05
const γ = 2.0
const kbar = (α * A / (ρ + δ))^(1 / (1 - α))

growth_grid(n = 200) = (; k = range(0.1 * kbar, 5.0 * kbar, length = n))
growth_guess(grid) = (; v = [(A * k^α)^(1 - γ) / (1 - γ) / ρ for k in grid[:k]])

function growth_hjb(state::NamedTuple, u::NamedTuple)
    k = state.k
    cmax = 10 * A * k^α
    c_up = u.vk_up > 0 ? min(u.vk_up^(-1 / γ), cmax) : cmax
    μ_up = A * k^α - δ * k - c_up
    c_down = u.vk_down > 0 ? min(u.vk_down^(-1 / γ), cmax) : cmax
    μ_down = A * k^α - δ * k - c_down
    if μ_up > 0
        c, vk, μk = c_up, u.vk_up, μ_up
    elseif μ_down < 0
        c, vk, μk = c_down, u.vk_down, μ_down
    else
        c = A * k^α - δ * k
        vk, μk = c^(-γ), 0.0
    end
    vt = -(c^(1 - γ) / (1 - γ) + μk * vk - ρ * u.v)
    return (; vt), (; c, μk)
end

@testset "Stationary solve (neoclassical growth)" begin
    grid = growth_grid()
    result = pdesolve(growth_hjb, grid, growth_guess(grid); verbose = false)
    @test result.residual_norm <= 1e-6

    v = result.solution.v
    c = result.saved.c
    μk = result.saved.μk
    @test result.solution isa NamedTuple
    @test result.saved isa NamedTuple
    @test size(v) == size(grid.k)
    @test size(c) == size(grid.k)
    # value increasing and concave, consumption increasing
    @test all(diff(v) .> 0)
    @test all(diff(diff(v)) .< 1e-8)
    @test all(diff(c) .> 0)
    # drift crosses zero at the closed-form steady state
    icross = findfirst(<(0), μk)
    @test icross !== nothing
    @test abs(grid.k[icross] - kbar) < 0.05 * kbar
    # saved also contains the solved unknowns
    @test result.saved.v == v
    @test :saved in propertynames(result)
    @test :tolerance in propertynames(result, true)
    zero_alias = @test_deprecated r"result\.zero" getproperty(result, :zero)
    optional_alias = @test_deprecated r"result\.optional" getproperty(result, :optional)
    @test zero_alias === result.solution
    @test optional_alias === result.saved

    # tuple destructuring
    solution, residual_norm, saved = result
    @test solution === result.solution
    @test residual_norm === result.residual_norm
    @test saved === result.saved

    # compact show: names and sizes, not the arrays
    str = sprint(show, result)
    @test occursin("EconPDEResult", str)
    @test occursin("v (200)", str)
    @test length(str) < 500
end

@testset "OrderedDict inputs and partial bc" begin
    grid = growth_grid(100)
    result = pdesolve(growth_hjb, OrderedDict(:k => grid.k),
                      OrderedDict(:v => growth_guess(grid).v); verbose = false)
    @test result.residual_norm <= 1e-6

    # bc may cover any subset of (unknown, state) pairs; here the full set for `vk`
    result_bc = pdesolve(growth_hjb, grid, growth_guess(grid);
                         bc = (; vk = (0.0, 0.0)), verbose = false)
    @test result_bc.residual_norm <= 1e-6
end

@testset "Time-dependent solve" begin
    grid = growth_grid(100)
    guess = growth_guess(grid)
    τs = range(0, 100, length = 10)

    # two-argument function: same equation at each time
    result = pdesolve(growth_hjb, grid, guess, τs; verbose = false)
    # each solution array gains a trailing time dimension
    @test size(result.solution.v) == (length(grid.k), length(τs))
    @test result.solution.v[:, end] == collect(guess.v)   # terminal condition
    @test maximum(result.residual_norm) <= 1e-6
    # one residual per solved time; the terminal time is given
    @test all(>(0), result.residual_norm[1:(end - 1)]) && result.residual_norm[end] == 0
    @test result.converged
    @test size(result.saved.c) == (length(grid.k), length(τs))

    # three-argument function: time-varying equation is detected and used
    ts_seen = Float64[]
    function hjb_t(state, u, t)
        isempty(ts_seen) || last(ts_seen) == t || push!(ts_seen, t)
        isempty(ts_seen) && push!(ts_seen, t)
        growth_hjb(state, u)
    end
    result_t = pdesolve(hjb_t, grid, guess, τs; verbose = false)
    @test maximum(result_t.residual_norm) <= 1e-6
    @test length(unique(ts_seen)) > 1

    # typed time arguments are detected from actual applicability, not a broad `Number` method
    ts_seen_float = Float64[]
    function hjb_t_float(state, u, t::Float64)
        push!(ts_seen_float, t)
        growth_hjb(state, u)
    end
    result_t_float = pdesolve(hjb_t_float, grid, guess, τs; verbose = false)
    @test maximum(result_t_float.residual_norm) <= 1e-6
    @test length(unique(ts_seen_float)) > 1

    # time-dependent solves accept the same inner-solve keywords users use for stationary solves
    result_inner = pdesolve(growth_hjb, grid, guess, τs; inner_maxiters = 20, inner_abstol = 1e-8, verbose = false)
    @test maximum(result_inner.residual_norm) <= 1e-6

    # pseudo-transient step-size controls are stationary-only; a time grid supplies the step
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess, τs; Δ = 1.0, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess, τs; scale = 2.0, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess, τs; minΔ = 1e-6, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess, τs; maxΔ = 10.0, verbose = false)

    no_saved_grid = (; x = range(0.0, 1.0, length = 5))
    no_saved_guess = (; v = zeros(5))
    no_saved_τs = range(0.0, 1.0, length = 3)
    no_saved_result = pdesolve(no_saved_grid, no_saved_guess, no_saved_τs; verbose = false) do state, u
        vt = -(u.v - state.x)
        (; vt)
    end
    @test no_saved_result.saved isa NamedTuple
    @test no_saved_result.saved == NamedTuple()

    # the step that solves for time t evaluates the equation at t, not at the later time it
    # starts from: with heavy discounting, v(t) is close to the current payoff
    stiff = pdesolve((s, u, t) -> (; vt = -(100 * t - 100 * u.v)), (; x = 0:0.5:1.0), (; v = ones(3)), range(0, 1, length = 11); verbose = false)
    @test stiff.solution.v[1, :] ≈ [t + 0.01 - 0.01 * exp(-100 * (1 - t)) for t in range(0, 1, length = 11)] atol = 1e-3

    # a failed step is reported at the time it solves for
    failed = with_logger(NullLogger()) do
        pdesolve((s, u, t) -> (; vt = t == 1.0 ? NaN : u.v - s.x), no_saved_grid, no_saved_guess, [0.0, 1.0, 2.0, 3.0]; verbose = false)
    end
    @test findall(isnan, failed.residual_norm) == [2]

    # an `inner_abstol` looser than `abstol` sets the tolerance of the solve
    @test pdesolve((s, u) -> (; vt = -(s.x - 0.1 * u.v^3 + 0.01 * u.vxx - u.v)), no_saved_grid, no_saved_guess, no_saved_τs; inner_abstol = 1e-4, verbose = false).converged

    # an optional third argument receives the time, with a warning because it may be a parameter
    optional_argument(s, u, t = 1.0) = (; vt = u.v - t * s.x)
    @test_logs (:warn, r"third argument is set to the time") pdesolve(optional_argument, no_saved_grid, no_saved_guess, no_saved_τs; verbose = false)

    # duplicate times would create a zero implicit step
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess, [0.0, 0.0, 1.0]; verbose = false)

    # an unconverged implicit step warns instead of being silently accepted
    @test_logs (:warn, r"did not converge") match_mode=:any pdesolve(growth_hjb, grid, guess, [0.0, 1.0]; maxiters = 0, verbose = false)
end

@testset "Failure reporting and verbosity" begin
    grid = growth_grid(50)
    guess = growth_guess(grid)

    # verbose = false is completely silent on success, so pdesolve can run inside
    # estimation loops without flooding the log
    result = mktemp() do path, io
        r = redirect_stdout(io) do
            pdesolve(growth_hjb, grid, guess; verbose = false)
        end
        flush(io)
        @test isempty(read(path, String))
        r
    end
    @test result.converged
    @test :converged in propertynames(result)
    @test occursin("converged:     true", sprint(show, result))
    @test EconPDEs._problem_description((; v = zeros(3)), EconPDEs.StateGrid((; k = 1:3))) ==
          "1 unknown (v) on grid k = 3"
    @test EconPDEs._problem_description((; pA = zeros(2, 3, 4), pB = zeros(2, 3, 4)),
                                        EconPDEs.StateGrid((; x = 1:2, y = 1:3, z = 1:4))) ==
          "2 unknowns (pA, pB) on grid x×y×z = 2×3×4"

    # ...but a failed solve warns even with verbose = false
    @test_logs (:warn, r"did not converge") match_mode=:any pdesolve(growth_hjb, grid, guess; maxiters = 1, verbose = false)
    result_bad = with_logger(NullLogger()) do
        pdesolve(growth_hjb, grid, guess; maxiters = 1, verbose = false)
    end
    @test !result_bad.converged
    @test occursin("converged:     false", sprint(show, result_bad))
end

@testset "Input validation" begin
    grid = growth_grid(50)
    guess = growth_guess(grid)

    # plain Dict rejected (arbitrary iteration order)
    @test_throws ArgumentError pdesolve(growth_hjb, Dict(:k => grid.k), guess; verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, Dict(:v => guess.v); verbose = false)

    # guess shape mismatch names the unknown
    err = try pdesolve(growth_hjb, grid, (; v = zeros(3)); verbose = false); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("`v`", err.msg)

    # PDE function must return `<unknown>t`
    @test_throws ArgumentError pdesolve((s, u) -> (; wrong = 0.0), grid, guess; verbose = false)
    # ... and must return a NamedTuple
    @test_throws ArgumentError pdesolve((s, u) -> (0.0,), grid, guess; verbose = false)

    # each state dimension needs at least two grid points for finite differences
    @test_throws ArgumentError pdesolve(growth_hjb, (; k = [kbar]), (; v = [0.0]); verbose = false)

    # ... and must be strictly increasing
    @test_throws ArgumentError pdesolve(growth_hjb, (; k = reverse(collect(grid.k))), guess; verbose = false)
    @test_throws ArgumentError pdesolve((s, u) -> (; vt = u.v), (; x = [0.0, 0.5, 0.5, 1.0]), (; v = zeros(4)); verbose = false)

    # an integer guess is converted to floating point
    integer_guess = pdesolve((s, u) -> (; vt = u.v - s.x), (; x = 0.0:0.25:1.0), (; v = zeros(Int, 5)); verbose = false)
    @test integer_guess.solution.v ≈ 0.0:0.25:1.0
    @test finiteschemesolve((ydot, y) -> (ydot .= y .- 2.5; nothing), [0]; verbose = false)[1] ≈ [2.5]

    # unknown bc entry
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; bc = (; vx = (0.0, 0.0)), verbose = false)

    # removed solver keyword, checked upfront
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; method = :trust_region, verbose = false)

    # is_algebraic must use the unknowns' names
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; is_algebraic = (; w = true), verbose = false)
    # ...and accepts either a scalar Bool or a Bool array on the grid
    @test pdesolve(growth_hjb, grid, guess; is_algebraic = (; v = fill(false, size(guess.v))), verbose = false).converged
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; is_algebraic = (; v = zeros(Int, size(guess.v))), verbose = false)

    # bounds may be keyed by unknown name at the pdesolve layer
    linear_grid = (; x = range(0.0, 1.0, length = 5))
    linear_guess = (; v = zeros(5))
    linear_pde = (s, u) -> (; vt = u.v - 2.0)
    bounded = pdesolve(linear_pde, linear_grid, linear_guess; Δ = Inf, lower_bound = (; v = fill(3.0, 5)), verbose = false)
    @test bounded.solution.v ≈ fill(3.0, 5)
    @test_throws ArgumentError pdesolve(linear_pde, linear_grid, linear_guess; lower_bound = (; w = zeros(5)), verbose = false)
    nlsolve_trust_region = pdesolve(linear_pde, linear_grid, linear_guess; Δ = Inf, alg = :trust_region, verbose = false)
    @test nlsolve_trust_region.solution.v ≈ fill(2.0, 5)
    nonlinear_solve_trust_region = pdesolve(linear_pde, linear_grid, linear_guess; Δ = Inf, alg = NonlinearSolve.TrustRegion(), verbose = false)
    @test nonlinear_solve_trust_region.solution.v ≈ fill(2.0, 5)
    @test_throws ArgumentError pdesolve(linear_pde, linear_grid, linear_guess; Δ = Inf, alg = :unsupported, verbose = false)

    # a NaN initial guess names the unknown
    err = try pdesolve(growth_hjb, grid, (; v = fill(NaN, size(guess.v))); verbose = false); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("initial guess", err.msg) && occursin("`v`", err.msg)

    # a PDE that evaluates to NaN at the initial guess is reported in the user's
    # vocabulary (which time derivative, at which state), not as a `G!` failure
    err = try pdesolve((s, u) -> (; vt = s.x / s.x - u.v), (; x = range(-1.0, 1.0, length = 11)), (; v = zeros(11)); verbose = false); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("`vt`", err.msg) && occursin("x = 0", err.msg) && !occursin("G!", err.msg)

    # ... and so is a PDE that evaluates to Inf
    err = try pdesolve((s, u) -> (; vt = u.v - log(s.x)), (; x = range(0.0, 1.0, length = 11)), (; v = zeros(11)); verbose = false); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("`vt` is Inf at 1 of 11 grid points, e.g. at (x = 0)", err.msg)

    # ... and at the terminal condition of a time-dependent solve
    err = try pdesolve((s, u, t) -> (; vt = s.x / s.x - u.v), (; x = range(-1.0, 1.0, length = 11)), (; v = zeros(11)), [0.0, 1.0]; verbose = false); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("terminal condition", err.msg) && occursin("`vt`", err.msg)

    # a vector Δ with one entry per unknown (instead of per equation) points to the NamedTuple form
    err = try pdesolve(growth_hjb, grid, guess; Δ = [1.0], verbose = false); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("NamedTuple", err.msg)

    # a PDE that returns NaN only at a later time degrades to a convergence warning,
    # not an escaped NLsolve exception
    result_nan = @test_logs (:warn, r"returned NaN") match_mode = :any pdesolve((s, u, t) -> (; vt = t < 0.5 ? 0 / 0 : -(s.x + 0.01 * u.vxx - u.v)), (; x = range(-1.0, 1.0, length = 11)), (; v = zeros(11)), [0.0, 0.4, 1.0]; verbose = false)
    @test !result_nan.converged

    # a model that leaves its domain mid-solve makes the time step shrink, not the solve crash
    square_root!(ydot, y) = (ydot[1] = sqrt(y[1]) - 0.5; nothing)
    y, residual_norm = finiteschemesolve(square_root!, [4.0]; Δ = 100.0, verbose = false)
    @test y ≈ [0.25] atol = 1e-6
    y, residual_norm = finiteschemesolve(square_root!, [4.0]; Δ = 100.0, alg = NonlinearSolve.NewtonRaphson(), verbose = false)
    @test y ≈ [0.25] atol = 1e-6
    # ... and is named as the cause when no step succeeds
    outside(s, u) = (; vt = u.v == 0 ? 1.0 : sqrt(-1 - abs(u.v)))
    @test_logs (:warn, r"DomainError") match_mode = :any pdesolve(outside, linear_grid, linear_guess; verbose = false)

    # ambiguous generated names: states (k, a) with unknowns (v, vk) collide on vka_up
    @test_throws ArgumentError pdesolve((s, u) -> (; vt = 0.0, vkt = 0.0),
                                        (; k = 0:0.1:1, a = 0:0.1:1),
                                        (; v = ones(11, 11), vk = ones(11, 11)); verbose = false)

    # removed 1.x keywords are rejected before reaching the nonlinear solver
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; maxdist = 1e-6, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; innerdist = 1e-6, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; autodiff = :finite, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; algorithm = NonlinearSolve.TrustRegion(), verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; iterations = 1, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; inner_iterations = 1, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; jac = (J, y) -> J, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; jac_prototype = spzeros(length(guess.v), length(guess.v)), verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; colorvec = ones(Int, length(guess.v)), verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; fdcache = nothing, verbose = false)
    @test_throws ArgumentError pdesolve(growth_hjb, grid, guess; monotonicity_check = nothing, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; method = :newton, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; autodiff = :finite, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; algorithm = NonlinearSolve.TrustRegion(), verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; iterations = 1, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; inner_iterations = 1, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; maxdist = 1e-6, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; y̲ = [0.0], verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; J0 = nothing, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; reformulation = :smooth, verbose = false)
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y), [1.0]; autoscale = false, verbose = false)
end

@testset "Mixed grid vector containers" begin
    grid = (; x = range(0.0, 1.0, length = 4),
              z = collect(range(0.0, 1.0, length = 5)))
    stategrid = EconPDEs.StateGrid(grid)
    @test size(stategrid) == (4, 5)
    @test stategrid[CartesianIndex(2, 3)] == (x = grid.x[2], z = grid.z[3])

    result = pdesolve(grid, (; v = zeros(4, 5)); Δ = Inf, verbose = false) do state, u
        vt = -(u.v - state.x - state.z)
        (; vt)
    end
    @test result.residual_norm <= 1e-8
    @test result.solution.v ≈ [x + z for x in grid.x, z in grid.z]
    @test result.saved isa NamedTuple
    @test result.saved == NamedTuple()
    @test !occursin("saved:", sprint(show, result))
    solution, residual_norm, saved = result
    @test solution === result.solution
    @test residual_norm === result.residual_norm
    @test saved === result.saved

    int_float_grid = (; x = 1:4, z = collect(range(0.0, 1.0, length = 5)))
    @test EconPDEs.StateGrid(int_float_grid)[CartesianIndex(1, 1)] == (x = 1.0, z = 0.0)
end

@testset "Boundary derivatives in several dimensions" begin
    grid = (; x = 0.0:0.25:1.0, y = 0.0:0.5:2.0)
    stategrid = EconPDEs.StateGrid(grid)
    derivatives(v, bc, I...) = EconPDEs.differentiate(Val((:v,)), stategrid, reshape(v, 5, 5, 1),
        CartesianIndex(I...), EconPDEs._bc_array(bc, (; v), grid))

    # at a corner, each state keeps its own boundary derivative
    corner = derivatives(zeros(5, 5), (; vx = (1.0, 2.0), vy = (3.0, 4.0)), 1, 1)
    @test (corner.vx_down, corner.vy_down) == (1.0, 3.0)
    corner = derivatives(zeros(5, 5), (; vx = (1.0, 2.0), vy = (3.0, 4.0)), 5, 5)
    @test (corner.vx_up, corner.vy_up) == (2.0, 4.0)
    # ... and an omitted state stays reflecting
    corner = derivatives(zeros(5, 5), (; vx = (1.0, 2.0)), 1, 5)
    @test (corner.vx_down, corner.vy_up, corner.vyy) == (1.0, 0.0, 0.0)

    # with the exact boundary derivatives of v = x y, every stencil is exact, except for the
    # cross derivatives at the four corners, where the diagonal ghost node is extrapolated
    v = [x * y for x in grid.x, y in grid.y]
    exact_bc = (; vx = (grid.y, grid.y), vy = (grid.x, grid.x))
    for I in CartesianIndices(v)
        d = derivatives(v, exact_bc, Tuple(I)...)
        is_corner = I[1] in (1, 5) && I[2] in (1, 5)
        @test is_corner || all(≈(1.0), (d.vxy, d.vxy_up, d.vxy_down))
        @test d.vx_up ≈ d.vx_down ≈ grid.y[I[2]]
        @test abs(d.vxx) + abs(d.vyy) < 1e-10
    end
    # with the default reflecting boundaries, the boundary derivative is flat
    @test derivatives(v, nothing, 1, 3).vxy ≈ 0.5

    # a solve with these boundary derivatives recovers v = x y
    result = pdesolve(grid, (; v = zeros(5, 5)); bc = exact_bc, verbose = false) do state, u
        (; vt = -(state.x * state.y + 0.05 * u.vxx + 0.05 * u.vyy - u.v))
    end
    @test result.solution.v ≈ v
end

@testset "Saved objects are matched by name" begin
    result = pdesolve((; x = 0.0:0.25:1.0), (; v = zeros(5)); verbose = false) do state, u
        vt = u.v - state.x
        state.x < 0.5 ? ((; vt), (; a = 1.0, b = 2.0)) : ((; vt), (; b = 2.0, a = 1.0))
    end
    @test all(==(1.0), result.saved.a) && all(==(2.0), result.saved.b)
end

@testset "ND sparse coloring" begin
    grid = (; x = range(0.0, 1.0, length = 2),
              z = range(0.0, 1.0, length = 2),
              q = range(0.0, 1.0, length = 2),
              r = range(0.0, 1.0, length = 2))
    guess = (; v = zeros(2, 2, 2, 2))
    stategrid = EconPDEs.StateGrid(grid)
    J = EconPDEs.sparse_jacobian(stategrid, guess)
    colors = EconPDEs.stencil_colors(size(stategrid), length(guess))

    @test J !== nothing
    @test size(J) == (16, 16)
    @test maximum(colors) == 16

    rows, cols, _ = EconPDEs.findnz(J)
    for row in unique(rows)
        rowcols = cols[rows .== row]
        @test length(unique(colors[rowcols])) == length(rowcols)
    end

    result = pdesolve(grid, guess; Δ = Inf, verbose = false) do state, u
        vt = -(u.v - state.x - state.z - state.q - state.r)
        (; vt)
    end
    @test result.converged
    @test result.solution.v ≈ [x + z + q + r for x in grid.x, z in grid.z, q in grid.q, r in grid.r]
end

@testset "Monotonicity diagnostics" begin
    grid = OrderedDict(:x => range(0.0, 1.0, length = 2))
    y0 = OrderedDict(:V => collect(range(1.0, 2.0, length = 2)))

    function wrong_upwind(state, y)
        (; V, Vx_down) = y
        Vt = -(1.0 + V + Vx_down)
        return (; Vt)
    end

    # match_mode=:any because the truncated solve (maxiters = 1) also warns about non-convergence
    @test_logs (:warn, r"Non-monotone finite-difference stencil") match_mode=:any pdesolve(wrong_upwind, grid, y0; Δ = Inf, maxiters = 1, verbose = false, check_monotonicity = true)

    grid_good = OrderedDict(:x => range(0.0, 1.0, length = 3))
    y_good = OrderedDict(:V => collect(range(1.0, 2.0, length = 3)))

    function correct_upwind(state, y)
        (; V, Vx_up) = y
        Vt = -(1.0 + V + Vx_up)
        return (; Vt)
    end

    @test_logs min_level=Logging.Warn pdesolve(correct_upwind, grid_good, y_good; Δ = Inf, maxiters = 1, verbose = false, check_monotonicity = true)

    checker = EconPDEs.MonotonicityChecker(EconPDEs.StateGrid((; x = range(0.0, 1.0, length = 2))), (; V = ones(2)))
    @test EconPDEs._run_monotonicity_check!(checker, spzeros(2, 2), Float64[], Float64[]) === nothing
    @test checker.disabled

    # an equation relaxed forward has the opposite sign convention, and an algebraic one has none
    forward(s, u) = (; vt = -(s.x - u.v), pt = s.x + 0.1 * u.pxx - u.p)
    zeros4 = (; v = zeros(4), p = zeros(4))
    grid4 = (; x = range(0.0, 1.0, length = 4))
    @test_logs min_level=Logging.Warn pdesolve(forward, grid4, zeros4; Δ = (; v = 1.0, p = -1.0), verbose = false, check_monotonicity = true)
    @test_logs min_level=Logging.Warn pdesolve(forward, grid4, zeros4; is_algebraic = (; v = false, p = true), verbose = false, check_monotonicity = true)
    forward_wrong(s, u) = (; vt = -(s.x - u.v), pt = s.x - 0.1 * u.px_up - u.p)
    @test_logs (:warn, r"Non-monotone finite-difference stencil") match_mode=:any pdesolve(forward_wrong, grid4, zeros4; Δ = (; v = 1.0, p = -1.0), verbose = false, check_monotonicity = true)
end

@testset "Sign-convention diagnostic" begin
    grid = OrderedDict(:x => range(0.0, 1.0, length = 5))
    y0 = OrderedDict(:V => collect(range(1.0, 2.0, length = 5)))

    # stationary equation 0 = 1 + Vx - V, with the sign of the returned time derivative flipped
    function flipped_sign(state, y)
        (; V, Vx_up) = y
        Vt = 1.0 + Vx_up - V
        return (; Vt)
    end

    # match_mode=:any because the truncated solve (maxiters = 1) now also warns about
    # non-convergence, even with verbose = false
    @test_logs (:warn, r"negative diagonal at every grid point") match_mode=:any pdesolve(flipped_sign, grid, y0; Δ = 0.5, maxiters = 1, verbose = false)

    # the correct convention triggers no warning under the default (finite Δ) solve
    function correct_sign(state, y)
        (; V, Vx_up) = y
        Vt = -(1.0 + Vx_up - V)
        return (; Vt)
    end

    @test_logs min_level=Logging.Warn pdesolve(correct_sign, grid, y0; verbose = false)
end

@testset "Signed per-function Δ" begin
    # a value function v (backward relaxation, Δ > 0) coupled with a price-like unknown p
    # whose equation is written in its natural forward (tâtonnement) direction
    grid = (; x = range(0.1, 1.0, length = 5))
    guess = (; v = zeros(5), p = zeros(5))
    function forward_price(state, u)
        vt = -(state.x + u.p - u.v)    # stationary equation v = x + p (ρ = 1)
        pt = u.v / 2 - u.p             # market clearing p = v / 2, forward direction
        return (; vt, pt)
    end
    # exact solution: v = 2x, p = x
    result = pdesolve(forward_price, grid, guess; Δ = (; v = 1.0, p = -1.0), verbose = false)
    @test result.converged
    @test result.solution.v ≈ 2 .* collect(grid.x) atol = 1e-6
    @test result.solution.p ≈ collect(grid.x) atol = 1e-6

    # an undamped value block (Δ = Inf) combined with a forward-relaxed price
    result_inf = pdesolve(forward_price, grid, guess; Δ = (; v = Inf, p = -1.0), verbose = false)
    @test result_inf.converged
    @test result_inf.solution.p ≈ collect(grid.x) atol = 1e-6

    # relaxing the forward-written price equation backward is diagnosed per unknown
    @test_logs (:warn, r"equation for `p`") match_mode=:any pdesolve(forward_price, grid, guess; Δ = (; v = 1.0, p = 2.0), maxiters = 1, verbose = false, warn = false)

    # omitted unknowns are not algebraic, and an algebraic equation is the same as an infinite step
    result_alg = pdesolve(forward_price, grid, guess; is_algebraic = (; p = true), verbose = false)
    @test result_alg.converged
    @test result_alg.solution.p == pdesolve(forward_price, grid, guess; is_algebraic = (; v = false, p = true), verbose = false).solution.p
    @test result_alg.solution.p == pdesolve(forward_price, grid, guess; Δ = (; v = 1.0, p = Inf), verbose = false).solution.p

    # NamedTuple validation: unknown names and zero entries are rejected
    @test_throws ArgumentError pdesolve(forward_price, grid, guess; Δ = (; bogus = 1.0), verbose = false)
    @test_throws ArgumentError pdesolve(forward_price, grid, guess; Δ = (; v = 1.0, p = 0.0), verbose = false)

    # vector Δ in finiteschemesolve, mixing a backward and a forward-relaxed equation
    function mixed_residual!(ydot, y)
        ydot[1] = y[1] - 2.0    # backward direction: positive step
        ydot[2] = 3.0 - y[2]    # forward direction: negative step
        return nothing
    end
    y, residual_norm = finiteschemesolve(mixed_residual!, [0.0, 0.0]; Δ = [1.0, -1.0], verbose = false)
    @test y ≈ [2.0, 3.0] atol = 1e-6
    @test residual_norm <= 1e-6

    # a negative scalar Δ relaxes every equation forward
    y_neg, residual_norm_neg = finiteschemesolve((ydot, y) -> (ydot[1] = 3.0 - y[1]; nothing), [0.0]; Δ = -1.0, verbose = false)
    @test y_neg ≈ [3.0] atol = 1e-6
    @test residual_norm_neg <= 1e-6

    @test_throws ArgumentError finiteschemesolve(mixed_residual!, [0.0, 0.0]; Δ = [1.0], verbose = false)
    @test_throws ArgumentError finiteschemesolve(mixed_residual!, [0.0, 0.0]; Δ = 0.0, verbose = false)
end

@testset "Residual-growth guard" begin
    # the false transient from y0 = 0.6 toward the root at 0 passes the local maximum of
    # |y - y³| at 1/√3 ≈ 0.577, so the residual must transiently increase along the way:
    # the loose default guard rides through the hump and converges, while a strict
    # monotonicity requirement rejects every step and deadlocks the time step at minΔ
    hump!(ydot, y) = (ydot[1] = y[1] - y[1]^3; nothing)
    y, residual_norm = finiteschemesolve(hump!, [0.6]; Δ = 0.1, verbose = false)
    @test residual_norm <= sqrt(eps())
    y_strict, residual_norm_strict = finiteschemesolve(hump!, [0.6]; Δ = 0.1, max_residual_growth = 1.0, verbose = false, warn = false)
    @test !(residual_norm_strict <= sqrt(eps()))

    # stationary-only keyword: rejected for time-dependent problems
    grid = (; x = range(0.1, 1.0, length = 3))
    guess = (; v = zeros(3))
    linear_pde = (state, u) -> (; vt = -(state.x - u.v))
    @test_throws ArgumentError pdesolve(linear_pde, grid, guess, [0.0, 1.0]; max_residual_growth = 5.0, verbose = false)
end

@testset "Convergence test" begin
    # the largest residual must meet the tolerance, not an average that shrinks with the grid
    y, residual_norm = finiteschemesolve((ydot, y) -> (ydot .= y; ydot[1] -= 1e-6; nothing), zeros(10_000); jac_prototype = sparse(1:10_000, 1:10_000, 1.0), verbose = false)
    @test y[1] ≈ 1e-6 atol = sqrt(eps())
    @test residual_norm <= sqrt(eps())

    # the inner solves follow an `abstol` tighter than their default tolerance
    grid = (; x = range(0.0, 1.0, length = 21))
    nonlinear(s, u) = (; vt = -(s.x + 0.05 * u.vxx + 0.1 * u.vx_up^2 - 0.05 * u.v))
    @test pdesolve(nonlinear, grid, (; v = zeros(21)); abstol = 1e-11, verbose = false).converged
end

@testset "Fine grids" begin
    # HJB of Bolton, Chen, and Wang (2009). An inaccurate Jacobian makes Newton diverge as the
    # grid gets finer
    function investment_hjb(state, u)
        (; w) = state
        (; v, vw_up, vww) = u
        i = (v / vw_up - w - 1) / 1.5
        return (; vt = -((i - 0.1) * (v - vw_up * w) + (0.05 * w + 0.18 - i - 0.75 * i^2) * vw_up + 0.09^2 / 2 * vww - 0.06 * v))
    end
    for n in (100, 1_000, 5_000), alg in (:newton, NonlinearSolve.NewtonRaphson())
        grid = (; w = range(0.0, 0.3, length = n))
        result = pdesolve(investment_hjb, grid, (; v = collect(grid.w)); bc = (; vw = (1.6577, 1.0)), alg, verbose = false)
        @test result.converged
        @test result.solution.v[1] ≈ 1.1541 atol = 1e-3
    end
end

@testset "Bounded solve" begin
    grid = (; x = range(0.0, 1.0, length = 21))
    # stationary solution max(S - 1 + 2x, S), for bounds of any magnitude
    for S in (0.0, 3.0, 50.0, -1e3)
        result = pdesolve((s, u) -> (; vt = 0.1 * (u.v - (S - 1 + 2 * s.x))), grid, (; v = fill(S + 0.5, 21)); lower_bound = (; v = S), verbose = false)
        @test result.converged
        @test result.solution.v ≈ max.(S .- 1 .+ 2 .* grid.x, S)
        result = pdesolve((s, u) -> (; vt = 0.1 * (u.v - (S - 1 + 2 * s.x))), grid, (; v = fill(S - 0.5, 21)); upper_bound = (; v = S), verbose = false)
        @test result.converged
        @test result.solution.v ≈ min.(S .- 1 .+ 2 .* grid.x, S)
    end
    # the bound binds everywhere
    result = pdesolve((s, u) -> (; vt = 0.1 * u.v), grid, (; v = fill(2.0, 21)); lower_bound = (; v = 1.0), verbose = false)
    @test result.converged && result.solution.v ≈ ones(21)
    # a guess that solves the equation but violates the bound is not a solution
    result = pdesolve((s, u) -> (; vt = 0.1 * (u.v - 1.0)), grid, (; v = ones(21)); lower_bound = (; v = 3.0), verbose = false)
    @test result.converged && result.solution.v ≈ fill(3.0, 21)
    # an infeasible guess whose bound does not bind at the solution
    result = pdesolve((s, u) -> (; vt = u.v - (s.x < 0.5 ? 1.0 : 5.0)), grid, (; v = fill(-10.0, 21)); Δ = 0.1, lower_bound = (; v = 0.0), verbose = false)
    @test result.converged
    @test result.solution.v ≈ [x < 0.5 ? 1.0 : 5.0 for x in grid.x]

    # the default sign check differentiates the unbounded residual once, not at every iteration
    function count_sweeps(check)
        sweeps = Ref(0)
        G!(ydot, y) = (sweeps[] += 1; ydot .= y .- 2 .* grid.x .+ 1; nothing)
        finiteschemesolve(G!, ones(21); lower_bound = zeros(21), jac_prototype = sparse(1:21, 1:21, 1.0), monotonicity_check = check, verbose = false)
        return sweeps[]
    end
    checker = EconPDEs.MonotonicityChecker(EconPDEs.StateGrid(grid), (; v = ones(21)); check_stencils = false)
    @test count_sweeps(checker) <= count_sweeps(nothing) + 2
end

@testset "Bounded solve without sparse prototype" begin
    function bounded_residual!(ydot, y)
        ydot[1] = y[1] - 2.0
        return ydot
    end

    # the default bounded solve uses the minmax MCP reformulation
    y, residual_norm = finiteschemesolve(bounded_residual!, [0.5]; Δ = Inf, verbose = false, jac_prototype = nothing, lower_bound = [0.0], upper_bound = [1.0])

    @test y[1] ≈ 1.0 atol = 1e-6
    @test residual_norm <= 1e-6

    @test_throws ArgumentError finiteschemesolve(bounded_residual!, [0.5]; Δ = Inf, verbose = false, jac_prototype = nothing, lower_bound = [0.0], upper_bound = [1.0], reformulation = :smooth)
    @test_throws ArgumentError finiteschemesolve(bounded_residual!, [0.5]; Δ = Inf, verbose = false, jac_prototype = nothing, lower_bound = [0.0], upper_bound = [1.0], reformulation = :bogus)
end

@testset "Analytic Jacobian in finiteschemesolve" begin
    jac_calls = Ref(0)
    function residual!(ydot, y)
        ydot[1] = 2 * y[1] - 4
        ydot[2] = y[2] - 3
        return nothing
    end
    function residual_jac!(J, y)
        jac_calls[] += 1
        fill!(J, 0)
        J[1, 1] = 2
        J[2, 2] = 1
        return J
    end

    y, residual_norm = finiteschemesolve(residual!, [0.0, 0.0]; Δ = Inf, jac = residual_jac!, verbose = false)
    @test y ≈ [2.0, 3.0]
    @test residual_norm <= 1e-8
    @test jac_calls[] > 0

    y_sparse, sparse_residual_norm = finiteschemesolve(residual!, [0.0, 0.0]; Δ = Inf, jac = residual_jac!, jac_prototype = sparse([1.0 0.0; 0.0 1.0]), colorvec = [1], verbose = false)
    @test y_sparse ≈ [2.0, 3.0]
    @test sparse_residual_norm <= 1e-8

    jac_calls[] = 0
    ystep, step_residual_norm = EconPDEs.implicit_timestep(residual!, [0.0, 0.0], 1.0; is_algebraic = [false, true], jac = residual_jac!, jac_prototype = sparse([1.0 0.0; 0.0 1.0]), maxiters = 3, abstol = 1e-10, verbose = false)
    @test ystep ≈ [4 / 3, 3.0] atol = 1e-8
    @test step_residual_norm <= 1e-8
    @test jac_calls[] > 0

    y_bounded, bounded_residual_norm = finiteschemesolve(residual!, [0.0, 0.0]; Δ = Inf, jac = residual_jac!, jac_prototype = sparse([1.0 0.0; 0.0 1.0]), lower_bound = [0.0, 0.0], upper_bound = [1.0, 10.0], verbose = false)
    @test y_bounded ≈ [1.0, 3.0]
    @test bounded_residual_norm <= 1e-8
end

@testset "2D multi-function sparsity" begin
    grid = OrderedDict(:x => range(0.0, 1.0, length = 4), :z => range(0.0, 1.0, length = 5))
    y0 = OrderedDict(:A => ones(4, 5), :B => ones(4, 5))
    stategrid = EconPDEs.StateGrid(NamedTuple(grid))
    J = EconPDEs.sparse_jacobian(stategrid, y0)

    rows, cols, _ = EconPDEs.findnz(J)
    colors = EconPDEs.matrix_colors(J)

    @test size(J) == (40, 40)
    @test length(rows) == 520
    @test maximum(colors) <= 18
    for row in unique(rows)
        rowcols = cols[rows .== row]
        @test length(unique(colors[rowcols])) == length(rowcols)
    end
end

@testset "stencil_colors" begin
    # dimensions below 3 points exercise the reduced mixed-radix encoding
    for (s, F) in [((5,), 1), ((2,), 2), ((4, 5), 2), ((2, 5), 1), ((3, 4, 5), 2)]
        J = EconPDEs.local_stencil_jacobian(s, F)
        colors = EconPDEs.stencil_colors(s, F)
        rows, cols, _ = EconPDEs.findnz(J)
        # valid distance-2 coloring: within any row, nonzero columns have distinct colors
        for row in unique(rows)
            rowcols = cols[rows .== row]
            @test length(unique(colors[rowcols])) == length(rowcols)
        end
        # optimal: exactly the size of the largest clique of the column conflict graph
        @test maximum(colors) == F * prod(min.(3, s))
        # contiguous: no color class is empty, so no wasted function evaluation
        @test sort(unique(colors)) == 1:maximum(colors)
    end

    # a wrong-length colorvec is rejected before it reaches FiniteDiff
    @test_throws ArgumentError finiteschemesolve((ydot, y) -> (ydot .= y .- 2.0), [0.5, 0.5]; Δ = Inf, verbose = false, jac_prototype = EconPDEs.sparse([1.0 0.0; 0.0 1.0]), colorvec = [1])
end

# The worked examples live under examples/ as Literate scripts. They import Plots and are
# executed (and thus verified) by the documentation build (see docs/make.jl), so they are
# not run here.
