# Mathematical basis and usage

Integer order and degree are bounded by $0 \leq m \leq n$. The parameter $c$ and evaluation coordinates may be real or complex. The parameter $\sigma$ indicates geometry where $\sigma = 1$ denotes prolate while $\sigma = -1$ indicates oblate.

## [Precision and outputs](@id precision-and-outputs)

~~~@setup usage
using SpheroidalWaves
~~~

~~~@example usage
s = smn(1, 2, 1.25, [-0.3, 0.3]; precision=:quad)
r = rmn(1, 2, 1.25, 2.0; precision=:quad)
s.value
s.derivative
@assert eltype(s.value) === BigFloat && eltype(r.value) === Complex{BigFloat} # hide
@assert length(r.value) == 1 && isapprox(s.value[1], -s.value[2]; rtol=1e-30) # hide
~~~

`value` and `derivative` are vectors; scalar coordinates give length-one vectors. The derivative is with respect to the coordinate.

| Precision | Real angular values and eigenvalues | Complex values and radial outputs |
|:--|:--|:--|
| `:double` (default) | `Float64` | `ComplexF64` |
| `:quad` | `BigFloat` | `Complex{BigFloat}` |

Input precision is what the arguments retain, calculation precision is the arithmetic used, output precision is what returned numbers store, and accuracy is agreement with the mathematical result.

Without `precision_bits`, `precision=:quad` uses fixed native quad arithmetic (113 significand bits, about 34 decimal digits). The caller's `BigFloat` precision and rounding control output components and some Julia calculations. Increasing them does not increase native precision or guarantee more accurate digits. `scaled=true` extends range without adding accuracy.

| Function | Effect of `BigFloat` settings with `precision=:quad` |
|:--|:--|
| `smn`, `rmn` | Value and derivative output rounding, plus working precision in guarded calculations. |
| `spheroidal` | Follows the requested individual functions. |
| `eigenvalue` | Output rounding and guarded integral-eigenvalue refinement. Native separation calculations stay fixed quad. |
| `eigenvalue_sweep` | Parameter conversion, stored eigenvalues and predictor arithmetic. |
| `dmn`, `kmn`, `amn` | Output rounding and guarded working precision. Expansion tolerances remain separate. |
| `jacobian_eigen`, `jacobian_smn`, `jacobian_rmn` | Output rounding and Julia derivative arithmetic. Finite-difference steps and tolerances remain separate. |
| `find_c_for_eigenvalue` | Target and bracket conversion, root arithmetic and outputs. Default stopping tolerances stay unchanged. |
| `radial_wronskian` | Output rounding and arithmetic combining radial results. |
| `accuracy` | Integer estimates remain integers, with `-1` for unavailable estimates. Refinement and diagnostics can depend on the settings. |

Construct decimal inputs from strings within the precision scope. Widening `0.65` after Julia has rounded it to `Float64` cannot recover lost digits:

~~~@example usage
comparison = setprecision(BigFloat, 256) do
    c, eta = parse.(BigFloat, ("0.65", "0.3"))
    s = smn(2, 3, c, eta; precision=:quad)
    # Compare using exactly representable inputs.
    d = only(rmn(0, 1, 1.0, 2.0; precision=:double).value)
    q = only(rmn(0, 1, 1.0, 2.0; precision=:quad).value)
    (output_bits=precision(real(q)), difference=abs(Complex{BigFloat}(d) - q))
end
@assert comparison.output_bits == 256 && comparison.difference < 1e-15 # hide
~~~

The difference measures agreement, not an accuracy guarantee. `accuracy` provides value estimates, not rigorous bounds or derivative certification.

### Explicit arbitrary precision

Use `precision_bits=p` ($p \geq 2$) with `smn`, `rmn`, `spheroidal`, `eigenvalue`, `dmn`, `amn`, `kmn`, `eigenvalue_sweep`, `find_c_for_eigenvalue`, `radial_wronskian`, `accuracy`, coordinate-zero searches, and Jacobians of either parameter-derivative order. Supplying $h$ selects finite differences; the step and adaptive tolerances then control derivative accuracy separately from arithmetic precision. Automatic second-order wave Jacobians refine a fourth-order stencil of analytic first derivatives.

~~~@example usage
lambda = eigenvalue(1, 2, 5//4; precision_bits=256)
d = dmn(1, 2, 5//4; precision_bits=256, normalize=true)
precision(lambda) # 256
@assert precision(lambda) == 256 && precision(first(d.coefficients)) == 256 && d.converged # hide
@assert isapprox(lambda, eigenvalue(1, 2, 1.25; precision=:quad); rtol=1e-30) # hide
~~~

Outputs have `p`-bit `BigFloat` components regardless of ambient precision. Use rational or sufficiently precise inputs. Guarded calculations refine precision and expansion length; failed precision refinement or insufficient `max_terms` throws. Branch continuation can fail near coalescing modes. Defaults stay unchanged; rigorous error bounds and correct rounding are not guaranteed.

Higher precision costs more time and memory. Native workspaces and retained caches have byte budgets; oversized requests fail explicitly.

CMake compiles the shared Fortran kernels for each backend. Source builds need MPFR, MPC, and GMP development libraries. Normal installations through the Julia General Registry use the libraries supplied by `SpheroidalWaves_jll`.

## Parallel evaluation

Calls are thread-safe. Start Julia with `julia --threads=auto --project`:

~~~@example usage
parameters = [0.5, 1.0, 1.5, 2.0]
tasks = [Threads.@spawn smn(1, 2, c, [-0.3, 0.3]; precision=:quad)
         for c in parameters]
results = fetch.(tasks)
@assert all(t.value == smn(1, 2, c, [-0.3, 0.3]; precision=:quad).value for (t, c) in zip(results, parameters)) # hide
~~~

Keep shared inputs unchanged and use separate output buffers for each task.

## Angular functions

`smn(m,n,c,eta)` solves

~~~math
\frac{d}{d\eta}\left[(1-\eta^2)S'\right]
+\left(\lambda_{mn}(c)-\sigma c^2\eta^2-\frac{m^2}{1-\eta^2}\right)S=0,
\qquad -1<\eta<1.
~~~

The separation constant satisfies $\lambda_{mn}(0) = n(n+1)$. The DLMF parameter is $\gamma^2 = \sigma c^2$; see [DLMF 30.2](https://dlmf.nist.gov/30.2).

### First kind

`kind=1` is the default. It uses Meixner–Schäfke normalization and includes the Condon–Shortley phase $(-1)^m$:

~~~math
S_{mn}(0,\eta)=\mathsf P_n^m(\eta),\qquad
S_{mn}(c,-\eta)=(-1)^{n-m}S_{mn}(c,\eta).
~~~

For real `c` and fixed `m`:

~~~math
\int_{-1}^{1}S_{mn}(c,\eta)S_{mk}(c,\eta)\,d\eta
=\frac{2(n+m)!}{(2n+1)(n-m)!}\,\delta_{nk}.
~~~

`normalize=true` multiplies by the reciprocal square root of this norm, giving unit norm. For complex `c`, normalization is continued analytically; it is not a unit integral of the squared magnitude. See [DLMF 30.4](https://dlmf.nist.gov/30.4).

~~~@example usage
smn(1, 1, 0.0, 0.3).value  # approximately [-0.953939201416946]
smn(1, 2, 1.25, [-0.3, 0.3]; normalize=true, precision=:quad)
@assert isapprox(only(smn(1, 1, 0.0, 0.3).value), -0.953939201416946; atol=1e-15) # hide
unit, ms = (smn(1, 2, 1.25, [-0.3, 0.3]; normalize, precision=:quad).value for normalize in (true, false)) # hide
@assert isapprox(unit, ms / sqrt(big(12) / 5); rtol=1e-30) # hide
~~~

### First-kind endpoints

`smn` accepts $\eta=\pm1$ and returns the one-sided value and coordinate-derivative limits from inside $[-1,1]$. This applies to both geometries and supported real or complex parameters, including $c=0$.

The regular angular solution factors as $S_{mn}(c,\eta)=(1-\eta^2)^{m/2}F(\eta)$, where $F$ is analytic at the endpoints. See [DLMF 30.3(i)](https://dlmf.nist.gov/30.3#i). The first derivative therefore has the following limits:

| Order | Value at $\eta=\pm1$ | First derivative |
|:--|:--|:--|
| $m=0$ | Finite | Finite |
| $m=1$ | Zero | Divergent |
| $m=2$ | Zero | Finite, generally nonzero |
| $m>2$ | Zero | Zero |

For $m=2$, differentiation gives $S'_{2n}(c,1)=-2F(1)$ and $S'_{2n}(c,-1)=2F(-1)$. For example, `smn(2,3,0.65,1)` returns a zero value and a derivative of approximately $-29.53$. At $c=0$, $S_{23}(0,\eta)=15\eta(1-\eta^2)$ has the endpoint derivative $-30$. The singular coefficients of the differential equation do not require the regular solution's derivative to diverge. Other evaluators may omit these limits or return zero at an endpoint where the slope is nonzero.

~~~@setup usage
endpoint = smn(2, 3, 0.65, 1)
@assert only(endpoint.value) == 0 && round(only(endpoint.derivative); digits=2) == -29.53
@assert only(smn(2, 3, 0.0, 1).derivative) ≈ -30
~~~

Higher coordinate derivatives have their own finite or divergent limits. `accuracy(...; target=:angular)` returns $-1$ at endpoints because no calibrated digit estimate is available there.

### Second kind

`kind=2` selects the Ferrers-branch `Qs`:

~~~@example usage
q = smn(1, 2, 1.25, [-0.3, 0.3]; kind=2, precision=:quad)
@assert isapprox(q.value[1], q.value[2]; rtol=1e-30) # hide
~~~

Its parity, zero-parameter limit, and normalization are

~~~math
Q(c,-\eta)=(-1)^{n-m+1}Q(c,\eta),\qquad
Q(0,\eta)=\mathsf Q_n^m(\eta),
~~~

~~~math
(1-\eta^2)(P Q'-P'Q)
=\frac{(n+m)!}{(n-m)!}A_n^m A_n^{-m}.
~~~

Here $P$ is the default first-kind function, and $A$ denotes the joining sums in [DLMF 30.11.4](https://dlmf.nist.gov/30.11#E4). The second-kind convention is specified by [DLMF 30.5](https://dlmf.nist.gov/30.5) and [30.8(ii)](https://dlmf.nist.gov/30.8#ii).

!!! warning "Second-kind normalization and endpoints"
    `normalize=true` is unsupported for `kind=2`. Values and coordinate derivatives diverge at $\eta = \pm 1$ and return signed one-sided infinities. Singular or numerically unresolved normalization raises an error.

## Radial functions

`rmn(m,n,c,x)` solves

~~~math
\frac{d}{dx}\left[(x^2-\sigma)R'\right]
+\left(c^2x^2-\lambda_{mn}(c)-\frac{\sigma m^2}{x^2-\sigma}\right)R=0.
~~~

| `kind` | Function |
|:--|:--|
| `1` (default) | First kind: $R^{(1)}_{mn}$ |
| `2` | Second kind: $R^{(2)}_{mn}$ |
| `3` | Third kind: $R^{(3)}_{mn} = R^{(1)}_{mn} + i R^{(2)}_{mn}$ |
| `4` | Fourth kind: $R^{(4)}_{mn} = R^{(1)}_{mn} - i R^{(2)}_{mn}$ |

~~~@example usage
R2 = rmn(1, 2, 1.25, [1.5, 2.0]; kind=2, precision=:quad)
R3 = rmn(1, 2, 1.25, [0.0, 1.0]; spheroid=:oblate, kind=3, precision=:quad)
@assert all(isfinite, R2.value) && all(iszero ∘ imag, R2.value) # hide
R1o, R2o = (rmn(1, 2, 1.25, [0.0, 1.0]; spheroid=:oblate, kind, precision=:quad) for kind in 1:2) # hide
@assert isapprox(R3.value, R1o.value .+ im .* R2o.value; rtol=1e-30) # hide
~~~

!!! warning "Radial domain"
    Real prolate coordinates satisfy $x \geq 1$, real oblate coordinates $x \geq 0$. At prolate $x=1$, the first kind uses one-sided limits. Kinds 2–4 return `NaN`. Standard normalization requires $c \neq 0$.

`normalization=:static` evaluates $c^{-n}R_1$ or $c^{n+1}R_2$, including their finite limits at $c=0$. It supports kinds 1 and 2 in `rmn`, `jacobian_rmn`, `radial_wronskian`, and radial `accuracy`.

~~~@example usage
rmn(0, 1, 0, 2; normalization=:static) # value ≈ [2/3]
@assert only(rmn(0, 1, 0, 2; normalization=:static).value) ≈ 2 / 3 # hide
~~~

## Complex branches

Complex coordinates continue the real-coordinate normalization on these cuts:

| Function | Excluded coordinates |
|:--|:--|
| Angular | Real rays $z < -1$ and $z > 1$ |
| Prolate radial | Real segment $-1 \leq z < 1$ |
| Oblate radial | Imaginary rays $z = iy$, $\|y\| \leq 1$ |

Angular $z = \pm 1$ and prolate $z=1$ retain their one-sided endpoint conventions. Oblate continuation passes through $z=0$. Coordinate order does not change the branch. Complex coordinates support the same derivative, scaling, and degree-range options. Use `accuracy(...; diagnostics=true)` for convergence and conditioning estimates.

Validation samples cover both geometries, real and complex parameters and coordinates, and supported kinds and normalizations. Difficult cases include small parameters, angular $c=200$, nonzero-parameter $m=n=50$ and $n=60$, scaled $m=n=200$ at $c=0$, cancellation, zeros, endpoints, and cut approaches at distances $2^{-12}$ and $2^{-40}$. Values and derivatives are checked separately against exact or independent high-precision references, using absolute errors near zeros. These samples do not establish accuracy throughout the domain.

~~~@example usage
smn(1, 2, 1.25, 0.3 + 0.2im; derivatives=2)
rmn(1, 2, 1.25, [1.5 + 0.2im, 2.0 - 0.1im]; kind=3)
z, c = 0.3 + 0.2im, 1.25 # hide
Sz, λ = smn(1, 2, c, z; derivatives=2), eigenvalue(1, 2, c) # hide
S, dS, d2S = only(Sz.value), only(Sz.derivative), only(Sz.second_derivative) # hide
@assert isapprox(d2S, (2z * dS - (λ - c^2 * z^2 - 1 / (1 - z^2)) * S) / (1 - z^2); rtol=1e-10) # hide
xz = [1.5 + 0.2im, 2.0 - 0.1im] # hide
@assert rmn(1, 2, c, xz; kind=3).value ≈ rmn(1, 2, c, xz).value .+ im .* rmn(1, 2, c, xz; kind=2).value # hide
~~~

For complex `c`, scalar `eigenvalue`, `smn`, and `rmn` follow degree `n` from `real(c)` along the vertical segment to `c`. Angular normalization and phase follow that branch.

!!! warning "Branch points"
    Eigenmodes can exchange around a complex branch point. Use `eigenvalue_sweep` to specify another continuation path. Unresolved paths raise an error.

## Further calculations

[Mathematical tools](mathematical-tools.md) covers eigenvalue operators, parameter derivatives, inverse bandwidth, sweeps, degree ranges, scaled values, logarithmic derivatives, higher coordinate derivatives, and accuracy diagnostics. 
