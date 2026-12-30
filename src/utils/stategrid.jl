"""
StateGrid(x::NamedTuple)

Let x = (k1 = v1, k2 = v2, ...., kN = vN) be a NamedTuple of strictly increasing
AbstractVectors for state space. StateGrid(x) returns an object M, indexed by
`CartesianIndex`, such that
M[CartesianIndex(i1, i2..., iN)] = (k1 = v1[i1], k2 = v2[i2], ...., kN = vN[iN])
"""
struct StateGrid{T, N, C <: NamedTuple}
    x::C
end

function StateGrid(x::NamedTuple{Names, V}) where {Names, V <: Tuple}
    N = length(Names)
    N > 0 || throw(ArgumentError("state grid must contain at least one state variable"))
    for (name, v) in pairs(x)
        v isa AbstractVector || throw(ArgumentError("state grid entries must be vectors: got a value of type $(typeof(v)) for `$name`"))
        length(v) >= 2 || throw(ArgumentError("state grid entries must have at least 2 points: `$name` has $(length(v))"))
        # The derivative stencils divide by the grid spacing, and `_up`/`_down` mean toward
        # higher/lower values of the state only when the grid is increasing.
        all(isfinite, v) && all(>(0), diff(v)) || throw(ArgumentError("state grid entries must be finite and strictly increasing: `$name` is not"))
    end
    T = promote_type(map(eltype, values(x))...)
    StateGrid{T, N, typeof(x)}(x)
end
Base.ndims(stategrid::StateGrid{T, N}) where {T, N} = N
Base.size(stategrid::StateGrid) = map(length, values(stategrid.x))
Base.eachindex(stategrid::StateGrid) = CartesianIndices(size(stategrid))
function Base.getindex(stategrid::StateGrid{T, N, <: NamedTuple{Names}}, i::CartesianIndex{N}) where {T, N, Names}
    NamedTuple{Names, NTuple{N, T}}(ntuple(d -> stategrid.x[d][i[d]], Val(N)))
end
