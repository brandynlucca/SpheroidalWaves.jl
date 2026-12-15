# Mathematical tools

All examples use ordinary numeric arguments. Add `precision=:quad` for quad precision. For `precision_bits` support and limits, see [Precision and outputs](@ref precision-and-outputs).

## Expansion coefficients and connection factors

```@setup tools
using SpheroidalWaves
```

```@example tools
d = dmn(1, 2, 1.25)   # angular expansion coefficients
K = kmn(1, 2, 1.25)   # joining factor
A = amn(1, 2, 1.25)   # radial factor, also accepts negative order
@assert d.converged # hide
@assert isfinite(K) && isfinite(A) # hide
@assert amn(1, 2, 0.0) == 1 && kmn(1, 2, 0.0) == 0 && kmn(0, 0, 0.0) == 1 # hide
```

`dmn` returns `degrees`, `coefficients`, the coefficient derivatives, and convergence metadata. The coefficients expand `smn` in the Ferrers basis:

$$S_{mn}(c,\eta)=\sum_l d_l\,\mathsf P_l^m(\eta).$$

The basis includes the Condon-Shortley phase. `normalize` matches `smn`. In [DLMF 30.8.1](https://dlmf.nist.gov/30.8#E1), $d_l=(-1)^k a_{n,k}^m$ for $l=n+2k$.

`amn` returns $A_n^m(\sigma c^2)$ from [DLMF 30.11.4](https://dlmf.nist.gov/30.11#E4), accepting $-n\le m\le n$. Here $\sigma=1$ for prolate and $\sigma=-1$ for oblate. It uses Meixner-Schäfke normalization. Positive order includes the finite coefficient extension below degree $m$.

`kmn` supplies the exterior angular-radial connection [DLMF 30.11.8](https://dlmf.nist.gov/30.11#E8):

$$S_n^{m(1)}(z,\gamma)=K_n^m(\gamma)\,\mathrm{Ps}_n^m(z,\gamma^2).$$

Use $\gamma=c$, $z=x$ for prolate and $\gamma=ic$, $z=-ix$ for oblate. The exterior Legendre branch uses $[z\sqrt{1-z^{-2}}]^m$ without the Ferrers phase. Oblate joining factors are complex. `normalize=true` gives the factor for a unit-normalized angular expansion.

All three support real or complex parameters, both geometries and precisions. By default at $c=0$, `amn` is one and `kmn` is zero except for $(m,n)=(0,0)$, where it is one. Radial calls at $c=0$ require `normalization=:static`. `rtol` and `max_terms` control coefficient convergence, not relative accuracy of every small coefficient.


Use `basis=:orthonormal` for coefficients multiplying $\mathsf P_l^m/\sqrt{2(l+m)!/((2l+1)(l-m)!)}$. This changes the basis,
independently of the wave normalization selected by `normalize`. Set `derivatives=false` when parameter sensitivities are not needed. The derivative fields then contain `nothing`. A degree range returns a vector of coefficient results and shares native expansion work when available.

```@example tools
coefficients = dmn(1, 2:8, 10.0; normalize=true,
                   basis=:orthonormal, derivatives=false, precision=:quad)
d256 = dmn(1, 2, 5//4; precision_bits=256)
@assert length(coefficients) == 7 && all(r.dcoefficients_dc === nothing for r in coefficients) # hide
@assert all(isapprox(sum(abs2, r.coefficients), 1; rtol=1e-30) for r in coefficients) # hide
@assert d256.converged && precision(first(d256.coefficients)) == 256 # hide
```

## Combined evaluation

Request angular, radial, and coefficient results together when they share the same order and parameter. Use `spheroid=:prolate` (the default) or `spheroid=:oblate` to select the geometry:

```@example tools
result = spheroidal(1, 2:8, 10.0; eta=[-0.4, 0.25], x=1.2,
                    coefficients=true, normalize=true, kind=3,
                    basis=:orthonormal, precision=:quad)
result.angular.value    # coordinate rows, degree columns
result.radial.derivative
result.coefficients[1].coefficients

oblate = spheroidal(1, 2:8, 10.0; spheroid=:oblate,
                    eta=[-0.4, 0.25], x=[0.0, 0.5], kind=3, precision=:quad)
@assert size(result.angular.value) == (2, 7) && size(result.radial.derivative) == (1, 7) # hide
@assert isapprox(result.angular.value[:, 1], smn(1, 2, 10.0, [-0.4, 0.25]; normalize=true, precision=:quad).value; rtol=1e-30) # hide
@assert isapprox(result.radial.value[:, 3], rmn(1, 4, 10.0, 1.2; kind=3, precision=:quad).value; rtol=1e-30) # hide
@assert size(oblate.angular.value) == (2, 7) && size(oblate.radial.value) == (2, 7) # hide
```

Omit `eta`, `x`, or `coefficients` to omit that result. Set `derivatives=false` to omit coordinate derivatives, or `parameter_derivatives=true` to request coefficient sensitivities. Scalar degrees produce the same vector shapes as
`smn` and `rmn`. Coordinates and the parameter are dimensionless.

Real prolate evaluations can share a native expansion. Additional radial coordinates require separate radial work. Oblate evaluations use the existing oblate evaluators, including their radial domain $x \geq 0$. Other supported cases and older libraries retain the individual evaluation paths. Coefficient residual and tail checks remain active, as does guarded angular evaluation where cancellation requires extra precision. Native coefficient results report `relative_change=NaN` because they do not compare successive Julia truncations.

## Eigenvalue operators

`eigenvalue(m, n, c; operator=:separation)` selects:

| `operator` | Result | `form` |
|:--|:--|:--|
| `:separation` (default) | Separation constant: $\lambda_{mn}(c)$ | `:value` |
| `:concentration` | Concentration eigenvalue: $\Lambda_n(c)$ | `:value`, `:log`, `:complement` |
| `:fourier` | Finite Fourier eigenvalue: $\mu_n(c)$ | `:value` |

### Separation constant

The angular and radial equations share $\lambda_{mn}(c)$, with $\lambda_{mn}(0) = n(n+1)$. Both geometries and real or complex parameters are supported.

~~~@example tools
eigenvalue(1, 2, 1.25; precision=:quad)
eigenvalue(1, 2, 1.25; spheroid=:oblate, precision=:quad)
eigenvalue(1, 2, 5//4; precision_bits=256)
@assert isapprox(eigenvalue(1, 2, 5//4; precision_bits=256), eigenvalue(1, 2, 1.25; precision=:quad); rtol=1e-30) # hide
@assert eigenvalue(1, 2, 0.0) == 6 # hide
~~~

### Concentration and finite Fourier eigenvalues

For the first-kind angular mode $S_{mn} = S_{0n}$ on $[-1,\,1]$:

~~~math
\int_{-1}^{1}\frac{\sin(c(x-t))}{\pi(x-t)}S_n(t)\,dt
=\Lambda_n(c)S_n(x),
\qquad
\int_{-1}^{1}e^{-icxt}S_n(t)\,dt=\mu_n(c)S_n(x).
~~~

The sinc kernel is $\frac{c}{\pi}$ at $x=t$. For $c \geq 0$,

~~~math
0<\Lambda_n<1,\qquad
\mu_n=(-i)^n\sqrt{\frac{2\pi\Lambda_n}{c}}.
~~~

These conventions follow [DLMF 30.15](https://dlmf.nist.gov/30.15) with the interval scaled to $[-1,\,1]$.

~~~@example tools
eigenvalue(0, 2, 1.0; operator=:concentration, precision=:quad)
eigenvalue(0, 2, 1.0; operator=:fourier, precision=:quad)
eigenvalue(0, 0, 50.0; operator=:concentration,
    form=:complement, precision=:quad)
Λ, μ = (eigenvalue(0, 2, 1.0; operator, precision=:quad) for operator in (:concentration, :fourier)) # hide
@assert 0 < Λ < 1 && isapprox(μ, (-im)^2 * sqrt(2 * big(π) * Λ); rtol=1e-30) # hide
@assert 0 < eigenvalue(0, 0, 50.0; operator=:concentration, form=:complement, precision=:quad) < 1e-40 # hide
@assert eigenvalue(0, 2, 0.0; operator=:concentration) == 0 # hide
@assert eigenvalue(0, 0, 0.0; operator=:fourier) == 2 && eigenvalue(0, 1, 0.0; operator=:fourier) == 0 # hide
@assert eigenvalue(0, 0, 0.0; operator=:concentration, form=:log) == -Inf # hide
@assert eigenvalue(0, 0, 0.0; operator=:concentration, form=:complement) == 1 # hide
~~~

!!! note "Integral-operator domain"
    Requires $m=0$, $n \geq 0$, `spheroid=:prolate`, and finite real $c \geq 0$. At $c=0$, all $\Lambda_n=0$; $\mu_0=2$ and $\mu_n=0$ for $n > 0$.

!!! tip "Small eigenvalues and complements"
    `form=:log` returns $\log(\Lambda_n)$; `form=:complement` returns $1-\Lambda_n$. Use these directly when $\Lambda_n$ rounds to zero or one. At $c=0$, they return $-\infty$ and $1$, respectively.

## Parameter derivatives

The Jacobians differentiate with respect to $c$. Coordinate derivatives are returned by `smn` and `rmn`.

| Call | Result for real $c$ |
|:--|:--|
| `jacobian_eigen(m,n,c)` | $d\lambda / dc$ |
| `jacobian_smn(m,n,c,eta)` | `dvalue_dc` = $\partial S / \partial c$, `dderivative_dc` = $\partial^2S/(\partial c \partial \eta)$ |
| `jacobian_rmn(m,n,c,x)` | `dvalue_dc` = $\partial R / \partial c$, `dderivative_dc` = $\partial^2 R /(\partial c \partial x)$ |

~~~@example tools
jacobian_smn(1, 2, 1.25, [0.3]; kind=2, precision=:quad)
jacobian_rmn(1, 2, 1.25, [2.0]; kind=2, precision=:quad)
jacobian_eigen(0, 2, 1.0; operator=:concentration, precision=:quad)
jacobian_eigen(0, 2, 1.0; operator=:fourier, precision=:quad)
jacobian_smn(1, 2, 1.25, [0.3]; order=2, diagnostics=true)
h = big"1e-12" # hide
Λh(c) = eigenvalue(0, 2, c; operator=:concentration, precision=:quad) # hide
dΛ = jacobian_eigen(0, 2, 1.0; operator=:concentration, precision=:quad) # hide
@assert isapprox(dΛ, (Λh(1 + h) - Λh(1 - h)) / 2h; rtol=1e-12) # hide
Qh(c) = only(smn(1, 2, c, [0.3]; kind=2, precision=:quad).value) # hide
dQ = only(jacobian_smn(1, 2, 1.25, [0.3]; kind=2, precision=:quad).dvalue_dc) # hide
@assert isapprox(dQ, (Qh(big"1.25" + h) - Qh(big"1.25" - h)) / 2h; rtol=1e-12) # hide
@assert propertynames(jacobian_smn(1, 2, 1.25, [0.3]; order=2, diagnostics=true))[1:2] == (:d2value_dc2, :d2derivative_dc2) # hide
@assert jacobian_eigen(0, 0, 0.0; operator=:concentration) ≈ 2 / π # hide
@assert jacobian_eigen(0, 1, 0.0; operator=:fourier) ≈ -2im / 3 # hide
@assert jacobian_eigen(0, 0, 0.0; operator=:fourier, order=2) ≈ -2 / 9 # hide
@assert jacobian_eigen(0, 2, 0.0; operator=:fourier, order=2) ≈ -8 / 45 # hide
~~~

`order=2` selects second parameter derivatives. Wave results use `d2value_dc2` and `d2derivative_dc2`. Complex results use suffixes `dcreal2`, `dcreal_dcimag`, and `dcimag2`. These calculations difference analytic first derivatives with fourth-order stencils. `h` controls the step and `diagnostics=true` adds shared step-refinement diagnostics. Standard radial and positive-bandwidth integral stencils require $2h < |c|$.

`jacobian_eigen` accepts the same operators and forms as `eigenvalue`. For a real mode $\psi_n$ with unit norm on $[-1,\,1]$ and $c>0$:

~~~math
\frac{d\Lambda_n}{dc}=\frac{|\mu_n|^2}{\pi}\psi_n(1)^2,
\qquad
\frac{d\log\Lambda_n}{dc}=\frac{2\psi_n(1)^2}{c},
\qquad
\frac{d(1-\Lambda_n)}{dc}=-\frac{d\Lambda_n}{dc}.
~~~

For order 1 and complex $c=a+ib$, results contain real- and imaginary-direction partials (`d_dcreal`/`d_dcimag` for eigenvalues; `dvalue_dcreal`/`dvalue_dcimag` and `dderivative_dcreal`/`dderivative_dcimag` for functions). On a local analytic branch, $\partial f / \partial b = i \partial f / \partial a$.

!!! note "Derivative options and limits"
    First derivatives use analytic differentiation unless $h$ is supplied. `diagnostics=true` adds convergence diagnostics, not error bounds. Angular `kind=2` parameter derivatives return `NaN` at $\eta = \pm 1$. Radial calls at $c=0$ require `normalization=:static`.

!!! note "Integral derivatives at zero"
    First derivatives are $\Lambda_0^\prime = 2/\pi$ and $\mu_1^\prime = -2i/3$, otherwise zero. Second derivatives are $\mu_0^{\prime\prime}=-2/9$ and $\mu_2^{\prime \prime}=-8/45$, otherwise zero. `form=:log` returns $-\infty$ and $\infty$ for order 1 and $-\infty$ for order 2. Logarithmic derivatives at zero require `h=nothing`.

## Inverse bandwidth

`find_c_for_eigenvalue` solves for real `c` within a supplied bracket:

~~~math
\lambda_{mn}(c)=\lambda_{\mathrm{target}}
\quad\text{or}\quad
\Lambda_n(c)=\Lambda_{\mathrm{target}}.
~~~

~~~@example tools
target = eigenvalue(1, 2, 1.25; precision=:quad)
root = find_c_for_eigenvalue(1, 2, target;
    bracket=(0.5, 2.0), precision=:quad)
@assert root.converged && isapprox(root.c, 1.25; rtol=1e-25) # hide

root = find_c_for_eigenvalue(0, 0, 0.999;
    operator=:concentration, bracket=(0.0, 10.0), precision=:quad)
root.c
root.converged
root.residual
@assert root.converged && isapprox(eigenvalue(0, 0, root.c; operator=:concentration, precision=:quad), 0.999; rtol=1e-25) # hide
~~~

`bracket=(c_lo,c_hi)` is required: finite endpoints with `c_lo<c_hi` whose eigenvalues enclose the target. Concentration inversion also requires `c_lo>=0`. An endpoint matching within tolerance is returned immediately. `maxiter=160` limits iterations; `use_jacobian=true` permits Newton steps. With `false`, separation inversion uses secant/bisection and concentration uses bisection.

| Result field | Meaning |
|:--|:--|
| `c` | Estimated bandwidth |
| `converged` | Whether the stopping criteria were met |
| `residual` | Computed eigenvalue minus target, in the requested form |
| `iterations` | Iterations performed, not evaluation count; zero for an endpoint match |
| `bracket` | Remaining search interval at termination |
| `method` | Final step: `:newton`, `:secant`, or `:bisection`; `:endpoint` for an endpoint match; `:maxiter` when the iteration limit is reached |

For concentration, `form` defines the target:

| Form | Target | Allowed range |
|:--|:--|:--|
| `:value` | $\Lambda_n$ | $[0,1)$ |
| `:complement` | $1 - \Lambda_n$ | $(0,1]$ |
| `:log` | $\log(\Lambda_n)$ | $[-\infty,0)$ |

!!! warning "Check convergence"
    Check `root.converged` before using `root.c`; `root.residual` uses the requested form. Unit concentration has no finite bandwidth. Zero concentration requires a bracket containing zero. Fourier inversion is unsupported. Set `atol` and `rtol` explicitly for tighter separation-constant inversion.

See [`find_c_for_eigenvalue`](@ref) for tolerance defaults and stopping criteria.

## Eigenvalue sweeps

~~~@example tools
sweep = eigenvalue_sweep(1, 2, [0.5, 1.0, 1.5]; precision=:quad)
sweep.lambda

path = ComplexF64[2, 2+3im, 3im, 0, 2]
continued = eigenvalue_sweep(0, 0, path; precision=:quad)
continued.selected_n
@assert isapprox(sweep.lambda, [eigenvalue(1, 2, c; precision=:quad) for c in (0.5, 1.0, 1.5)]; rtol=1e-30) # hide
@assert first(continued.selected_n) == 0 && last(continued.selected_n) == 2 # hide
@assert isapprox(last(continued.lambda), eigenvalue(0, 2, 2.0; precision=:quad); rtol=1e-30) # hide
~~~

Sweeps track separation constants only. Real grids must be monotone; complex grids specify an ordered piecewise-linear path.
`selected_n` records degree labels and `switched_branch` flags label changes. `branch_lock=false` evaluates the native label independently at each point.

| Keyword | Effect |
|:--|:--|
| `branch_lock=true` | Continue by choosing among nearby degree labels; `false` keeps the original label |
| `branch_window=1` | Half-width `w` of the degree search around the previously selected degree `k`. Real grids search `max(m, k-w):k+w`; complex paths search same-parity degrees `max(lowest, k-2w):2:k+2w`, where `lowest` is the smallest valid degree with the parity of `k` |
| `use_jacobian_predictor=true` | Real grids only: predict the second point with $d\lambda/dc$. If disabled or unreliable, use the preceding value. Later points use the slope between the previous two results |

`branch_window` must be nonnegative; zero fixes the degree label. It has no effect with `branch_lock=false`. `use_jacobian_predictor` has no effect for complex paths, which use angular-profile matching. Both geometries and `precision=:double`/`:quad` are supported.

!!! warning "Complex branches"
    A closed path can exchange eigenmodes. Its final value need not equal its initial value. Nearly coalescing eigenvalues can make continuation and parameter derivatives ill-conditioned.

## Multiple degrees

~~~@example tools
smn(1, 1:24, 1.25, [-0.7, 0.2, 0.8];
    spheroid=:oblate, precision=:quad, normalize=true)
rmn(1, 1:24, 1.25, [0.4, 1.0, 3.0];
    spheroid=:oblate, precision=:quad, kind=3, scaled=true)
Sd = smn(1, 1:24, 1.25, [-0.7, 0.2, 0.8]; spheroid=:oblate, precision=:quad, normalize=true) # hide
Rd = rmn(1, 1:24, 1.25, [0.4, 1.0, 3.0]; spheroid=:oblate, precision=:quad, kind=3, scaled=true) # hide
@assert size(Sd.value) == (3, 24) && size(Rd.value.mantissa) == (3, 24) # hide
@assert isapprox(Sd.value[:, 5], smn(1, 5, 1.25, [-0.7, 0.2, 0.8]; spheroid=:oblate, precision=:quad, normalize=true).value; rtol=1e-30) # hide
~~~

Rows correspond to coordinates; columns correspond to degrees. A scalar coordinate gives one row. Single-degree calls return vectors, including length-one vectors for scalar coordinates.

## Scaled values and logarithmic derivatives

~~~math
f=M\,10^E,\qquad \ell=\frac{f'}{f}.
~~~

~~~@example tools
s = smn(200, 200, 0.0, 0.3; scaled=true, logderivative=true)
s.value.mantissa
s.value.exponent
s.logderivative

r = rmn(1, 2, 1.25, 2.0;
    kind=2, precision=:quad, scaled=true, logderivative=true)
@assert only(s.logderivative) ≈ -200 * 0.3 / (1 - 0.3^2) # hide
@assert all(1 .<= abs.(s.value.mantissa) .< 10) # hide
unscaled = rmn(1, 2, 1.25, 2.0; kind=2, precision=:quad) # hide
@assert isapprox(r.logderivative, unscaled.derivative ./ unscaled.value; rtol=1e-30) # hide
~~~

With `scaled=true`, `value` and `derivative` each contain `mantissa` and integer `exponent` arrays. For finite nonzero values, $1 \leq | \mathrm{mantissa} | < 10$. Complex mantissas use a common exponent for both components; zeros and nonfinite values use exponent zero.

!!! warning "Range and zeros"
    Scaling extends the representable magnitude, not the number of accurate digits. `logderivative=true` uses one-sided endpoint limits and returns `NaN` at other computed zeros. Unscaled values may overflow even when the logarithmic derivative remains finite.

## Higher coordinate derivatives

For $\lambda = \lambda_{mn}(c)$ and $\sigma=1$ (prolate) or $\sigma=-1$ (oblate):

~~~math
S''=\frac{2\eta S'-
\left(\lambda-\sigma c^2\eta^2-\frac{m^2}{1-\eta^2}\right)S}{1-\eta^2},
~~~

~~~math
R''=\frac{-2xR'-
\left(c^2x^2-\lambda-\frac{\sigma m^2}{x^2-\sigma}\right)R}{x^2-\sigma}.
~~~

~~~@example tools
s = smn(1, 2, 1.25, 0.3; second_derivative=true, precision=:quad)
r = rmn(1, 2, 1.25, 2.0; second_derivative=true, precision=:quad)
s.second_derivative
r.second_derivative
λ, c, η, x = eigenvalue(1, 2, 1.25; precision=:quad), big(1.25), big(0.3), big(2.0) # hide
S, dS = only(s.value), only(s.derivative) # hide
R, dR = only(r.value), only(r.derivative) # hide
@assert isapprox(only(s.second_derivative), (2η * dS - (λ - c^2 * η^2 - 1 / (1 - η^2)) * S) / (1 - η^2); rtol=1e-28) # hide
@assert isapprox(only(r.second_derivative), (-2x * dR - (c^2 * x^2 - λ - 1 / (x^2 - 1)) * R) / (x^2 - 1); rtol=1e-28) # hide
~~~

Both options also work with scaled outputs and degree ranges.

Use `derivatives=3` or `4` to append `third_derivative` and `fourth_derivative`. Endpoint derivatives use one-sided limits. Oblate $x=0$ is supported. `derivatives=2` is equivalent to `second_derivative=true`.

!!! note "Singular endpoints"
    The formulas above apply away from singular endpoints. Regular endpoint derivatives use finite or infinite one-sided limits. Angular second-kind derivatives diverge at $\eta = \pm 1$. Prolate radial kinds 2–4 at $x=1$ return `NaN` for real or complex parameters.

## Radial Wronskians

For real $c > 0$ and nonsingular radial coordinates:

~~~math
W=R_1R_2'-R_1'R_2,\qquad
\widehat W=c(x^2-\sigma)W=1,\qquad
\varepsilon_W=|\widehat W-1|.
~~~

| `radial_wronskian` form | Output |
|:--|:--|
| `:raw` (default) | $W$ |
| `:normalized` | $\hat{W}$ |
| `:error` | $\varepsilon_W$ |

`radial_wronskian(m,n,c,x; spheroid=:prolate, precision=:double, form=:raw)` uses radial kinds 1 and 2 and their coordinate derivatives. $m,n$ are integer order and degree with $0 \leq m \leq n$. Standard normalization requires finite $c \neq 0$. $x$ is a real scalar or nonempty vector: use prolate $x > 1$ or oblate $x \geq 0$. `spheroid=:oblate` selects $\sigma = -1$; `precision=:quad` selects quad precision. `normalization=:static` includes $c=0$, with $W=1/(x^2-\sigma)$ and normalized output $(x^2-\sigma)W$.

Every form returns a vector, including for scalar $x$. Raw and normalized entries are complex; error entries are real. Normalized forms preserve scaling in intermediate products. Complex $c$ is accepted under the same conventions as `rmn`; the unit-normalization check stated above is for real $c > 0$.

~~~@example tools
radial_wronskian(1, 2, 1.25, [1.5, 2.0, 4.0];
    precision=:quad, form=:error)
@assert all(radial_wronskian(1, 2, 1.25, [1.5, 2.0, 4.0]; precision=:quad, form=:error) .< 1e-30) # hide
~~~

The prolate identity is [DLMF 30.11.7](https://dlmf.nist.gov/30.11#E7), while the oblate factor follows its radial equation and normalization.

## Accuracy estimates

With `precision_bits=p`, estimates compare the requested wave with evaluations at $p+32$ and $p+64$ bits, including both angular kinds and static radial normalization. `diagnostics=true` adds separate value and derivative errors; `working_precision` lists the comparison precisions and `max_terms` records the expansion limit. Estimates remain heuristic, including when more than 33 digits are reported. The native-backend behavior below applies when `precision_bits` is omitted.

`accuracy(m,n,c,arg; target=:radial, spheroid=:prolate, precision=:double, kind=1, normalize=false, normalization=:standard, diagnostics=false)` returns one integer per coordinate.

| Argument / keyword | Meaning |
|:--|:--|
| `m`, `n` | Integer order and degree, `0≤m≤n` |
| `c` | Finite real or complex parameter. Radial `c=0` requires `normalization=:static` |
| `arg` | Nonempty coordinate vector with the domain of `smn` or `rmn`. Use `[x]` for one point |
| `target=:radial` | `:radial` estimates `rmn` values; `:angular` estimates `smn` values |
| `spheroid=:prolate` | `:prolate` or `:oblate` geometry |
| `precision=:double` | `:double` or `:quad` evaluation; results remain integer digit counts |
| `kind=1` | Angular `1` or `2`; radial `1:4` |
| `normalize=false` | Default angular normalization; `true` selects unit normalization for real first-kind angular functions and its analytic continuation for complex `c`. Invalid for angular kind 2; ignored for radial calls |

Positive entries estimate decimal digits. `0` reports no reliable digits and `-1` means no estimate is available. Invalid inputs raise the corresponding wave-function errors. Nonfinite values receive `-1` when evaluation returns them.

!!! note "Default estimates"
    For real coordinates, only radial `kind=2` has a native radial estimator, so the default radial call (`kind=1`) returns `-1`. Angular second-kind, endpoint, small-parameter ($|c| \leq 10^{-4}$), purely imaginary complex-parameter, and refined expansion evaluations and static radial normalization have no native digit estimates. See [`accuracy`](@ref).

~~~@example tools
accuracy(0, 1, 2.0, [1.5]; target=:radial, kind=2)
accuracy(0, 2, 1.0, [0.3]; target=:angular, normalize=true, precision=:quad)
accuracy(0, 2, 0.0, [0.3]; target=:angular) # [-1]
@assert only(accuracy(0, 1, 2.0, [1.5]; target=:radial, kind=2)) > 10 # hide
@assert only(accuracy(0, 2, 1.0, [0.3]; target=:angular, normalize=true, precision=:quad)) > 25 # hide
@assert accuracy(0, 2, 0.0, [0.3]; target=:angular) == [-1] # hide
@assert accuracy(0, 1, 2.0, [1.5]; target=:radial) == [-1] # hide
~~~

Add `diagnostics=true` for separate `value` and `derivative` records containing `digits`, `absolute_error`, `relative_error` and `status`. The top-level `digits` remains the default estimate. Higher precision and longer expansions provide additional estimates for real first-kind angular functions and standard radial kinds 1–4. Complex coordinates use higher precision and halved continuation steps. `method`, `working_precision` (bits) and `terms` describe the comparison. These optional calculations add evaluation cost.

Statuses distinguish `:estimated`, `:unavailable`, `:refinement_failed`, `:nonfinite` and `:singularity`. At zeros, absolute estimates remain useful while relative errors are `NaN` and digit counts are `-1`. Errors use `BigFloat` to preserve small values. Finite endpoint limits, real angular kind 2 and real static radial normalization retain unavailable component estimates.

~~~@example tools
a = accuracy(1, 2, 1.25, [0.3 + 0.2im]; target=:angular, diagnostics=true)
a.diagnostics[1].derivative.absolute_error
a.diagnostics[1].derivative.status
@assert a.diagnostics[1].derivative.status === :estimated && a.diagnostics[1].derivative.absolute_error < 1e-12 # hide
~~~

!!! warning "Diagnostics are not error bounds"
    A small Wronskian error checks consistency of the solution pair. Correlated errors can preserve that identity or escape refinement comparisons. Value estimates do not establish derivative accuracy, and neither estimate is a rigorous error bound.


