# EconPDEs.jl

`EconPDEs.jl` solves nonlinear ODEs and PDEs that arise in economic models, especially
Hamilton–Jacobi–Bellman equations. You write the equation at one grid point; the package
builds the finite-difference derivatives and the sparse Jacobian, and solves the system by
pseudo-transient Newton iteration.

Repository: [github.com/matthieugomez/EconPDEs.jl](https://github.com/matthieugomez/EconPDEs.jl)

## Installation

The package is registered in the Julia `General` registry:

```julia
] add EconPDEs
```

Current versions require Julia 1.10 or later.

## Where to start

Start with [Getting started](getting_started.md), which solves a first model from beginning
to end. [Writing the PDE function](pde_function.md) is the reference for the naming
conventions and for the upwinding patterns used in most models.
[Boundary conditions](boundary_conditions.md), [Time-dependent problems](time_dependent.md),
and [Solver and troubleshooting](solver.md) cover the questions that usually come up after
the first model works. The [`pdesolve`](api.md) reference lists every solver option.

The **Examples** in the sidebar each solve a model, plot the solution, and explain what it
means economically. The [overview](examples_overview.md) lists them, with the features of
the package used by each one. The simplest is
[Neoclassical growth](examples/neoclassical_growth.md).

The page on [InfinitesimalGenerators](infinitesimal_generators.md) explains how to combine
EconPDEs with `InfinitesimalGenerators.jl`, to compute stationary distributions or to write
the finite-difference scheme yourself.

## Why EconPDEs

Julia already has good PDE packages. `EconPDEs.jl` has a narrower goal: to solve the
continuous-time HJB equations that come up in economic models.

These equations are not easy to write in a generic PDE interface. The drift and volatility of
the state are often chosen by the agent, so the differential operator itself depends on the
unknown value function.

With `EconPDEs.jl`, you write the equation at one grid point, including the policy rules and
the drift and volatility they imply. The package takes care of the derivatives, the
boundaries, the Jacobian, and the nonlinear solve, for stationary and time-dependent
problems.
