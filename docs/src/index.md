# SpheroidalWaves.jl

```@raw html
<img class="home-logo" src="assets/logo.svg" alt="SpheroidalWaves.jl logo" width="224" height="224">
```

SpheroidalWaves.jl provides fast Julia bindings to native Fortran kernels for spheroidal wave computations.

## Public API

- `smn`
- `rmn`
- `spheroidal`
- `eigenvalue`
- `eigenvalue_sweep`
- `accuracy`
- `radial_wronskian`
- `jacobian_eigen`
- `jacobian_smn`
- `jacobian_rmn`
- `dmn`
- `kmn`
- `amn`
- `find_c_for_eigenvalue`
- `angular_zeros`
- `radial_zeros`

## Quick Start

```@example quickstart
using SpheroidalWaves

eta = [-0.5, 0.0, 0.5]
x = [1.1, 1.2]

s = smn(0, 2, 20.0, eta; spheroid=:prolate, precision=:double)
r = rmn(0, 1, 20.0, x; spheroid=:prolate, precision=:double, kind=1)

lambda = eigenvalue(0, 2, 20.0; spheroid=:prolate, precision=:double)
acc = accuracy(0, 2, 20.0, eta; target=:angular)
W = radial_wronskian(0, 1, 20.0, x; spheroid=:prolate, precision=:double)

j_lambda = jacobian_eigen(0, 1, 20.0; diagnostics=true)
root = find_c_for_eigenvalue(0, 2, lambda; bracket=(1.0, 40.0))
@assert s.value[1] ≈ s.value[3] # hide
@assert isapprox(W, 1 ./ (20.0 .* (x .^ 2 .- 1)); rtol=1e-12) # hide
@assert root.converged && isapprox(root.c, 20.0; rtol=1e-8) # hide
```

`find_c_for_eigenvalue` inverts `lambda` for the same mode $(m, n) = (0, 2)$ and recovers $c = 20$.

See the [API](api.md) page for signatures and docstrings, and [Math and Usage](math-and-usage.md) for equations and conventions.

