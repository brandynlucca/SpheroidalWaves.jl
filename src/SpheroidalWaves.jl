module SpheroidalWaves

using Libdl
using LinearAlgebra: Tridiagonal, lu, SingularException
using PrecompileTools: @setup_workload, @compile_workload
using SpheroidalWaves_jll

export smn, rmn, spheroidal
export dmn, kmn, amn
export eigenvalue, eigenvalue_sweep
export jacobian_eigen, jacobian_smn, jacobian_rmn, find_c_for_eigenvalue
export radial_wronskian, accuracy
export angular_zeros, radial_zeros

const _backend_libraries = Dict{Symbol, Union{Nothing, String}}(
    :double => nothing,
    :quad => nothing,
    :mpfr => nothing
)

const _backend_handles = Dict{String, Ptr{Cvoid}}()
const _backend_registry_lock = ReentrantLock()

const _ENV_BACKEND_DOUBLE = "SPHEROIDALWAVES_LIBRARY_DOUBLE"
const _ENV_BACKEND_QUAD = "SPHEROIDALWAVES_LIBRARY_QUAD"
const _ENV_BACKEND_MPFR = "SPHEROIDALWAVES_LIBRARY_MPFR"

function _with_backend_registry_lock(f::F) where {F}
    lock(_backend_registry_lock)
    try
        return f()
    finally
        unlock(_backend_registry_lock)
    end
end

function _validate_precision(precision::Symbol)
    if precision != :double && precision != :quad
        error("precision must be :double or :quad, got :$precision")
    end
end

function set_backend_library!(path::AbstractString; precision::Symbol = :double)
    precision === :mpfr || _validate_precision(precision)
    return _with_backend_registry_lock() do
        _backend_libraries[precision] = String(path)
    end
end

function backend_library(; precision::Symbol = :double)
    precision === :mpfr || _validate_precision(precision)
    return _with_backend_registry_lock() do
        _backend_libraries[precision]
    end
end

function _set_backend_from_candidate(path, precision::Symbol, source::AbstractString)
    if path isa AbstractString
        candidate = String(path)
        if isfile(candidate)
            set_backend_library!(candidate; precision = precision)
            return true
        else
            @warn "Ignoring backend path from $source because file does not exist" precision path=candidate maxlog=1
        end
    elseif path !== nothing
        @warn "Ignoring backend path from $source because value is not a string" precision value=path maxlog=1
    end
    return false
end

function _configure_backends_from_env!()
    configured_any = false
    if haskey(ENV, _ENV_BACKEND_DOUBLE)
        configured_any |= _set_backend_from_candidate(
            ENV[_ENV_BACKEND_DOUBLE], :double, "ENV[$_ENV_BACKEND_DOUBLE]")
    end
    if haskey(ENV, _ENV_BACKEND_QUAD)
        configured_any |= _set_backend_from_candidate(ENV[_ENV_BACKEND_QUAD], :quad, "ENV[$_ENV_BACKEND_QUAD]")
    end
    if haskey(ENV, _ENV_BACKEND_MPFR)
        configured_any |= _set_backend_from_candidate(ENV[_ENV_BACKEND_MPFR], :mpfr, "ENV[$_ENV_BACKEND_MPFR]")
    end
    return configured_any
end

function _backend_filename(stem::AbstractString, kernel::Symbol = Sys.KERNEL)
    if kernel === :NT
        return "$stem.dll"
    elseif kernel === :Darwin
        return "lib$stem.dylib"
    else
        return "lib$stem.so"
    end
end

function _configure_backends_from_jll!()
    configured_any = false
    configured_any |= _set_backend_from_candidate(
        SpheroidalWaves_jll.libspheroidal_batch_double_path, :double, "SpheroidalWaves_jll")
    configured_any |= _set_backend_from_candidate(
        SpheroidalWaves_jll.libspheroidal_batch_quad_path, :quad, "SpheroidalWaves_jll")
    if isdefined(SpheroidalWaves_jll, :libspheroidal_batch_mpfr_path)
        configured_any |= _set_backend_from_candidate(
            SpheroidalWaves_jll.libspheroidal_batch_mpfr_path, :mpfr, "SpheroidalWaves_jll")
    end
    return configured_any
end

function _configure_backends_from_local_build!(build_root::AbstractString = normpath(joinpath(
        dirname(@__FILE__), "..", "build")))
    configured_any = false
    for precision in (:double, :quad, :mpfr)
        backend_library(precision = precision) === nothing || continue
        stem = "spheroidal_batch_$(precision)"
        filename = _backend_filename(stem)
        for path in (
            joinpath(build_root, "bin", filename),
            joinpath(build_root, "lib", filename),
            joinpath(build_root, filename)
        )
            if isfile(path)
                configured_any |= _set_backend_from_candidate(path, precision, "local build directory")
                break
            end
        end
    end
    return configured_any
end

function _require_backend_library(precision::Symbol)
    precision === :mpfr || _validate_precision(precision)
    lib = _with_backend_registry_lock() do
        _backend_libraries[precision]
    end
    if lib === nothing
        error("""
        No backend library configured for precision :$precision.

        To resolve this, try one of:
        1. Ensure SpheroidalWaves_jll is installed (it should download automatically on first use).
        2. Set environment variable: SPHEROIDALWAVES_LIBRARY_$(uppercase(String(precision))) = /path/to/lib
        3. For local development, compile from source with `julia --project=. scripts/build_from_source.jl`.

        """)
    end
    return lib
end

function _require_backend_handle(lib::String)
    return _with_backend_registry_lock() do
        get!(_backend_handles, lib) do
            Libdl.dlopen(lib)
        end
    end
end

function _symbol_pointer(lib::String, symbol::Symbol)
    return Libdl.dlsym(_require_backend_handle(lib), symbol)
end

function _real_suffix(precision::Symbol)
    return precision === :double ? "_double" : "_quad"
end

function _complex_suffix(precision::Symbol)
    return precision === :double ? "_c8" : "_c16"
end

function _bool_to_cint(x::Bool)
    return x ? Cint(1) : Cint(0)
end

function _check_scalar_status(status::Cint)
    if status != 0
        error("Backend call failed with status $(Int(status)).")
    end
end

function _check_vector_status(status::Vector{Cint})
    if any(!=(0), status)
        error("Backend batch call returned non-zero status for one or more elements.")
    end
end

function _complex_parts(re::Vector{Float64}, im::Vector{Float64})
    out = Vector{ComplexF64}(undef, length(re))
    @inbounds for i in eachindex(re)
        out[i] = complex(re[i], im[i])
    end
    return out
end

function _combine_split_parts(hi::Vector{Float64}, lo::Vector{Float64})
    out = Vector{BigFloat}(undef, length(hi))
    @inbounds for i in eachindex(hi)
        out[i] = BigFloat(hi[i]) + BigFloat(lo[i])
    end
    return out
end

function _split_real_to_double_pair(x::Real)
    bx = _input_bigfloat(x)
    hi = Float64(bx)
    lo = Float64(bx - BigFloat(hi))
    return hi, lo
end

function _split_real_vector_to_double_pairs(xs::AbstractVector{<:Real})
    n = length(xs)
    hi = Vector{Float64}(undef, n)
    lo = Vector{Float64}(undef, n)
    @inbounds for i in eachindex(xs)
        h, l = _split_real_to_double_pair(xs[i])
        hi[i] = h
        lo[i] = l
    end
    return hi, lo
end

function _combine_split_complex_parts(re_hi::Vector{Float64}, re_lo::Vector{Float64},
        im_hi::Vector{Float64}, im_lo::Vector{Float64})
    out = Vector{Complex{BigFloat}}(undef, length(re_hi))
    @inbounds for i in eachindex(re_hi)
        re = BigFloat(re_hi[i]) + BigFloat(re_lo[i])
        im = BigFloat(im_hi[i]) + BigFloat(im_lo[i])
        out[i] = Complex{BigFloat}(re, im)
    end
    return out
end

const _QUAD_TEXT_WIDTH = 96

# Bound the decimal payload independently of the caller's BigFloat precision.
# 192 bits retains ample guard bits above the native binary128 significand.
_fortran_decimal_string(x::Real) = _with_swprecision(192) do
    string(_SWFloat(x))
end

function _format_fortran_input(x::Real; width::Int = _QUAD_TEXT_WIDTH)
    s = _fortran_decimal_string(x)
    if ncodeunits(s) > width
        error("Quad text payload overflow for scalar input; increase _QUAD_TEXT_WIDTH.")
    end
    out = fill(UInt8(' '), width)
    copyto!(out, 1, codeunits(s), 1, ncodeunits(s))
    return out
end

function _format_fortran_input(xs::AbstractVector{<:Real}; width::Int = _QUAD_TEXT_WIDTH)
    n = length(xs)
    out = fill(UInt8(' '), width * n)
    @inbounds for i in eachindex(xs)
        s = _fortran_decimal_string(xs[i])
        if ncodeunits(s) > width
            error("Quad text payload overflow for vector input; increase _QUAD_TEXT_WIDTH.")
        end
        off = (i - 1) * width + 1
        copyto!(out, off, codeunits(s), 1, ncodeunits(s))
    end
    return out
end

function _parse_fortran_output(buf::Vector{UInt8}, n::Integer; width::Int = _QUAD_TEXT_WIDTH)
    out = Vector{BigFloat}(undef, n)
    @inbounds for i in 1:n
        off = (i - 1) * width + 1
        s = strip(String(buf[off:(off + width - 1)]))
        out[i] = BigFloat(s)
    end
    return out
end

function _parse_fortran_output(buf::Vector{UInt8}, exponents::Vector{Cint},
        n::Integer; width::Int = _QUAD_TEXT_WIDTH)
    out = Vector{BigFloat}(undef, n)
    @inbounds for i in 1:n
        off = (i - 1) * width + 1
        s = strip(String(buf[off:(off + width - 1)]))
        mant = BigFloat(s)
        out[i] = iszero(exponents[i]) ? mant : mant * (BigFloat(10) ^ Int(exponents[i]))
    end
    return out
end

function _is_exact_spherical_limit(c::Real)
    return iszero(c)
end

function _is_exact_spherical_limit(c::Complex)
    return iszero(real(c)) && iszero(imag(c))
end

function _validate_radial_parameter(c)
    iszero(c) && throw(DomainError(c,
        "standard radial normalization requires c != 0; use normalization=:static for the zero-parameter limit"))
    return nothing
end

function _resolve_jacobian_step(c::Union{Real, Complex}, h, precision::Symbol = :double)
    T = precision === :quad ? BigFloat : Float64
    epsilon = precision === :quad ? T(2)^(-112) : eps(T)
    step = h === nothing ? cbrt(epsilon)*max(one(T), T(abs(c))) : _input_float(T, h)
    isfinite(step) && step > 0 || error("h must be finite and positive, got $h")
    return step
end

function _validate_jacobian_tolerances(rtol::Real, atol::Real)
    if !(rtol > 0)
        error("rtol must be positive, got $rtol")
    end
    if !(atol > 0)
        error("atol must be positive, got $atol")
    end
end

function _all_finite(x)
    return x isa Number ? isfinite(x) : all(isfinite, x)
end

function _max_relative_change(dh, dh2; atol::Real)
    abs_diff = abs.(dh2 .- dh)
    scale = max.(abs.(dh2), atol)
    rel = abs_diff ./ scale
    return rel isa Number ? Float64(rel) : Float64(maximum(rel))
end

function _jacobian_suggested_action(conditioning_flag::Symbol, finite_flag::Bool, precision::Symbol)
    if !finite_flag
        return :retry_smaller_h
    end
    if conditioning_flag === :good
        return :accept
    elseif conditioning_flag === :warning
        return precision === :quad ? :accept : :retry_smaller_h
    else
        return precision === :quad ? :retry_smaller_h : :use_quad
    end
end

function _jacobian_metadata(
        dh, dh2, step_used::Real; precision::Symbol, rtol::Real, atol::Real)
    finite_flag = _all_finite(dh) && _all_finite(dh2)
    rel_change = _max_relative_change(dh, dh2; atol = atol)
    conditioning_flag = !finite_flag ? :poor :
                        (rel_change <= 10 * rtol ? :good :
                         (rel_change <= 1000 * rtol ? :warning : :poor))
    suggested_action = _jacobian_suggested_action(conditioning_flag, finite_flag, precision)
    return (
        method = :finite_difference,
        step_used = step_used,
        relative_change_when_halving_step = rel_change,
        finite_flag = finite_flag,
        conditioning_flag = conditioning_flag,
        suggested_action = suggested_action
    )
end

function _finite_difference_diagnostics(calc::Function, step::Real; precision::Symbol,
        adaptive::Bool, rtol::Real, atol::Real)
    d_h = calc(step)
    d_h2 = calc(step / 2)
    if !adaptive
        metadata = _jacobian_metadata(
            d_h, d_h2, step; precision = precision, rtol = rtol, atol = atol)
        return d_h, metadata
    end

    best = d_h2
    step_used = step / 2
    metadata = _jacobian_metadata(
        d_h, d_h2, step_used; precision = precision, rtol = rtol, atol = atol)

    if adaptive && metadata.conditioning_flag === :poor
        d_h4 = calc(step / 4)
        best = d_h4
        step_used = step / 4
        metadata = _jacobian_metadata(
            d_h2, d_h4, step_used; precision = precision, rtol = rtol, atol = atol)
    end

    return best, metadata
end

include("spherical_angular.jl")
include("angular_endpoints.jl")
include("complex_quad.jl")
include("angular_continuation.jl")
include("accuracy.jl")
include("diagnostics.jl")
include("scaled_values.jl")
include("angular_coefficients.jl")
include("arbitrary_precision.jl")
include("mpfr_backend.jl")
include("angular_second_kind.jl")
include("parameter_derivatives.jl")
include("radial_parameter_derivatives.jl")
include("integral_eigenvalues.jl")
include("precision_quantities.jl")
include("coordinate_zeros.jl")

function _call_real_smn(
        prefix::Symbol, m::Integer, n::Integer, c::Real, eta::AbstractVector{<:Real};
        precision::Symbol = :double, normalize::Bool = false, with_accuracy::Bool = false)
    if _is_exact_spherical_limit(c)
        return _spherical_smn_real(m, n, eta; normalize, precision)
    end
    if _use_small_parameter_expansion(c)
        T = precision === :quad ? BigFloat : Float64
        spheroid = prefix === :psms ? :prolate : :oblate
        result = map(v -> T.(v), _small_parameter_smn(
            m, n, c, eta, spheroid, precision, normalize))
        return with_accuracy ? (; result..., accuracy = fill(-1, length(eta))) : result
    end

    lib = _require_backend_library(precision)
    symbol = if precision === :quad
        Symbol(String(prefix) * "_smn_batch_quad_text" * (with_accuracy ? "_acc" : ""))
    else
        suffix = _real_suffix(precision)
        Symbol(String(prefix) * "_smn_batch" * suffix)
    end
    fnptr = precision === :quad ? _quad_symbol_pointer(lib, symbol) :
            _symbol_pointer(lib, symbol)

    n_eta = Cint(length(eta))
    status = Ref{Cint}(0)

    if precision === :quad
        c_text = _format_fortran_input(c)
        endpoint = _angular_endpoint_plan(
            m, n, c, eta, prefix === :psms ? :prolate : :oblate)
        eta_text = _format_fortran_input(endpoint === nothing ? eta :
                                         endpoint.native_points)
        value_text = fill(UInt8(' '), _QUAD_TEXT_WIDTH * Int(n_eta))
        derivative_text = fill(UInt8(' '), _QUAD_TEXT_WIDTH * Int(n_eta))
        value_exp = zeros(Cint, Int(n_eta))
        derivative_exp = zeros(Cint, Int(n_eta))

        estimate = fill(Cint(-1), length(eta))
        if with_accuracy
            ccall(fnptr, Cvoid,
                (Cint, Cint, Cint, Cint, Ptr{UInt8}, Cint, Ptr{UInt8}, Ptr{UInt8},
                    Ptr{Cint}, Ptr{UInt8}, Ptr{Cint}, Ref{Cint}, Ptr{Cint}),
                Cint(m), Cint(n), n_eta, _bool_to_cint(normalize),
                c_text, Cint(_QUAD_TEXT_WIDTH), eta_text,
                value_text, value_exp, derivative_text, derivative_exp, status, estimate)
        else
            ccall(fnptr, Cvoid,
                (Cint, Cint, Cint, Cint, Ptr{UInt8}, Cint, Ptr{UInt8},
                    Ptr{UInt8}, Ptr{Cint}, Ptr{UInt8}, Ptr{Cint}, Ref{Cint}),
                Cint(m), Cint(n), n_eta, _bool_to_cint(normalize),
                c_text, Cint(_QUAD_TEXT_WIDTH), eta_text,
                value_text, value_exp, derivative_text, derivative_exp, status)
        end

        _check_scalar_status(status[])
        value = _parse_fortran_output(value_text, value_exp, Int(n_eta))
        derivative = _parse_fortran_output(derivative_text, derivative_exp, Int(n_eta))
        _angular_endpoint_reconstruct!(value, derivative, endpoint, m, n)
        endpoint !== nothing && (estimate[endpoint.indices] .= -1)
        return with_accuracy ?
               (;
            value, derivative, accuracy = _reported_accuracy(estimate, value, precision)) :
               (; value, derivative)
    end

    eta64 = Float64.(eta)
    value = zeros(Float64, n_eta)
    derivative = zeros(Float64, n_eta)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cint, Ptr{Cdouble},
            Cint, Ptr{Cdouble}, Ptr{Cdouble}, Ref{Cint}),
        Cint(m), Cint(n), Cdouble(c), n_eta, eta64,
        _bool_to_cint(normalize), value, derivative, status)

    _check_scalar_status(status[])
    return (; value, derivative)
end

function _call_real_rmn(
        prefix::Symbol, m::Integer, n::Integer, c::Real, x::AbstractVector{<:Real};
        precision::Symbol = :double, kind::Integer = 1, with_accuracy::Bool = false)
    # The native prolate kernel documents x=1 only for kind 1; calling its
    # second-kind path there leaves outputs uninitialized. Represent the
    # undefined real-prolate second/Hankel kinds consistently as NaN.
    if prefix === :psms && kind >= 2 && any(isone, x)
        T = precision === :quad ? BigFloat : Float64
        value = fill(complex(T(NaN), zero(T)), length(x))
        derivative = copy(value)
        estimate = fill(-1, length(x))
        interior = findall(z -> !isone(z), x)
        if !isempty(interior)
            result = _call_real_rmn(
                prefix, m, n, c, x[interior]; precision, kind, with_accuracy)
            value[interior] = result.value
            derivative[interior] = result.derivative
            with_accuracy && (estimate[interior] = result.accuracy)
        end
        return with_accuracy ? (; value, derivative, accuracy = estimate) :
               (; value, derivative)
    end
    lib = _require_backend_library(precision)
    offset_input = precision === :quad && prefix === :psms
    symbol = if offset_input
        :psms_rmn_batch_quad_offset_acc
    elseif precision === :quad
        Symbol(String(prefix) * "_rmn_batch_quad_fullsplit" * (with_accuracy ? "_acc" : ""))
    else
        suffix = _real_suffix(precision)
        Symbol(String(prefix) * "_rmn_batch" * suffix)
    end
    fnptr = precision === :quad ? _quad_symbol_pointer(lib, symbol) :
            _symbol_pointer(lib, symbol)

    n_x = Cint(length(x))
    status = zeros(Cint, n_x)

    if precision === :quad
        c_hi, c_lo = _split_real_to_double_pair(c)
        # Preserve the small boundary distance before converting to the native
        # representation. Sending x first can lose most digits of x-1.
        coordinates = offset_input ? _input_bigfloat.(x) .- 1 : x
        x_hi, x_lo = _split_real_vector_to_double_pairs(coordinates)
        value_re_hi = zeros(Float64, n_x)
        value_re_lo = zeros(Float64, n_x)
        value_im_hi = zeros(Float64, n_x)
        value_im_lo = zeros(Float64, n_x)
        deriv_re_hi = zeros(Float64, n_x)
        deriv_re_lo = zeros(Float64, n_x)
        deriv_im_hi = zeros(Float64, n_x)
        deriv_im_lo = zeros(Float64, n_x)

        estimate = fill(Cint(-1), length(x))
        if with_accuracy || offset_input
            ccall(fnptr, Cvoid,
                (Cint, Cint, Cdouble, Cdouble, Cint, Ptr{Cdouble}, Ptr{Cdouble}, Cint,
                    Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
                    Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}),
                Cint(m), Cint(n), Cdouble(c_hi), Cdouble(c_lo), n_x, x_hi, x_lo, Cint(kind),
                value_re_hi, value_re_lo, value_im_hi, value_im_lo,
                deriv_re_hi, deriv_re_lo, deriv_im_hi, deriv_im_lo, status, estimate)
        else
            ccall(fnptr, Cvoid,
                (Cint, Cint, Cdouble, Cdouble, Cint, Ptr{Cdouble}, Ptr{Cdouble},
                    Cint, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
                    Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}),
                Cint(m), Cint(n), Cdouble(c_hi), Cdouble(c_lo), n_x, x_hi, x_lo, Cint(kind),
                value_re_hi, value_re_lo, value_im_hi, value_im_lo,
                deriv_re_hi, deriv_re_lo, deriv_im_hi, deriv_im_lo, status)
        end

        _check_vector_status(status)
        value = _combine_split_complex_parts(value_re_hi, value_re_lo, value_im_hi, value_im_lo)
        derivative = _combine_split_complex_parts(deriv_re_hi, deriv_re_lo, deriv_im_hi, deriv_im_lo)
        return with_accuracy ?
               (;
            value, derivative, accuracy = _reported_accuracy(estimate, value, precision)) :
               (; value, derivative)
    end

    x64 = Float64.(x)
    value_re = zeros(Float64, n_x)
    value_im = zeros(Float64, n_x)
    deriv_re = zeros(Float64, n_x)
    deriv_im = zeros(Float64, n_x)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble},
            Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}),
        Cint(m), Cint(n), Cdouble(c), n_x, x64, Cint(kind),
        value_re, value_im, deriv_re, deriv_im, status)

    _check_vector_status(status)
    value = _complex_parts(value_re, value_im)
    derivative = _complex_parts(deriv_re, deriv_im)
    return (; value, derivative)
end

function _call_complex_smn_raw(
        prefix::Symbol, m::Integer, n::Integer, c::Complex, eta::AbstractVector{<:Real};
        precision::Symbol = :double, normalize::Bool = false)
    if _is_exact_spherical_limit(c)
        return _spherical_smn_complex(m, n, eta; normalize, precision)
    end
    if _use_small_parameter_expansion(c)
        T = precision === :quad ? BigFloat : Float64
        spheroid = prefix === :cprolate ? :prolate : :oblate
        result = _small_parameter_smn(m, n, c, eta, spheroid, precision, normalize)
        return map(v -> Complex{T}.(v), result)
    end
    if iszero(real(c))
        opposite=prefix===:cprolate ? :oblate : :psms
        result=_call_real_smn(opposite, m, n, abs(imag(c)), eta; precision, normalize)
        return (; value = complex.(result.value), derivative = complex.(result.derivative))
    end

    points = precision === :quad ? _input_bigfloat.(eta) : Float64.(eta)
    if precision === :quad
        result = _call_complex_quad(prefix, m, n, c, points, 1, _bool_to_cint(normalize))
        d = result.data
        value = complex.(d[1, :], d[2, :])
        derivative = complex.(d[3, :], d[4, :])
    else
        lib = _require_backend_library(precision)
        fnptr = _symbol_pointer(lib, Symbol(String(prefix) * "_smn_batch_c8"))
        endpoint = _angular_endpoint_plan(
            m, n, c, eta, prefix === :cprolate ? :prolate : :oblate; precision)
        endpoint !== nothing && (points = Float64.(endpoint.native_points))
        n_eta = Cint(length(points))
        value_re = zeros(Float64, n_eta)
        value_im = zeros(Float64, n_eta)
        deriv_re = zeros(Float64, n_eta)
        deriv_im = zeros(Float64, n_eta)
        status = Ref{Cint}(0)
        ccall(fnptr, Cvoid,
            (Cint, Cint, Cdouble, Cdouble, Cint, Ptr{Cdouble}, Cint,
                Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ref{Cint}),
            Cint(m), Cint(n), Cdouble(real(c)), Cdouble(imag(c)),
            n_eta, points, _bool_to_cint(normalize),
            value_re, value_im, deriv_re, deriv_im, status)
        _check_scalar_status(status[])
        value = _complex_parts(value_re, value_im)
        derivative = _complex_parts(deriv_re, deriv_im)
        _angular_endpoint_reconstruct!(value, derivative, endpoint, m, n)
    end
    return (; value, derivative)
end

function _call_complex_rmn_raw(prefix::Symbol, m::Integer, n::Integer, c::Complex,
        x::AbstractVector{<:Real}; precision::Symbol = :double, kind::Integer = 1)
    if _radial_needs_analytic(c, x, kind) || (prefix === :cprolate && any(isone, x))
        spheroid=prefix===:cprolate ? :prolate : :oblate
        seed=_call_complex_eigenvalue(prefix, m, n, c; precision)
        return _radial_analytic_values(
            m, n, c, x, spheroid, precision, kind; eigenvalue_seed = seed)
    end
    precision === :quad && return _complex_quad_radial(prefix, m, n, c, x, kind)
    lib = _require_backend_library(precision)
    suffix = _complex_suffix(precision)
    symbol = Symbol(String(prefix) * "_rmn_batch" * suffix)
    fnptr = _symbol_pointer(lib, symbol)

    n_x = Cint(length(x))
    x64 = Float64.(x)
    value_re = zeros(Float64, n_x)
    value_im = zeros(Float64, n_x)
    deriv_re = zeros(Float64, n_x)
    deriv_im = zeros(Float64, n_x)
    status = zeros(Cint, n_x)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cdouble, Cint, Ptr{Cdouble}, Cint,
            Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}),
        Cint(m), Cint(n), Cdouble(real(c)), Cdouble(imag(c)), n_x, x64, Cint(kind),
        value_re, value_im, deriv_re, deriv_im, status)

    _check_vector_status(status)
    value = _complex_parts(value_re, value_im)
    derivative = _complex_parts(deriv_re, deriv_im)
    return (; value, derivative)
end

function _call_real_smn_accuracy(
        prefix::Symbol, m::Integer, n::Integer, c::Real, eta::AbstractVector{<:Real};
        precision::Symbol = :double, normalize::Bool = false)
    if precision === :quad
        return _call_real_smn(
            prefix, m, n, c, eta; precision, normalize, with_accuracy = true).accuracy
    end

    lib = _require_backend_library(precision)
    suffix = _real_suffix(precision)
    symbol = Symbol(String(prefix) * "_smn_batch" * suffix * "_acc")
    fnptr = _symbol_pointer(lib, symbol)

    n_eta = Cint(length(eta))
    eta64 = Float64.(eta)
    value = zeros(Float64, n_eta)
    derivative = zeros(Float64, n_eta)
    naccs = zeros(Cint, n_eta)
    status = Ref{Cint}(0)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cint, Ptr{Cdouble}, Cint,
            Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}, Ref{Cint}),
        Cint(m), Cint(n), Cdouble(c), n_eta, eta64,
        _bool_to_cint(normalize), value, derivative, naccs, status)

    _check_scalar_status(status[])
    return _reported_accuracy(naccs, value, precision)
end

function _call_real_rmn_accuracy(prefix::Symbol, m::Integer, n::Integer, c::Real,
        x::AbstractVector{<:Real}; precision::Symbol = :double, kind::Integer = 1)
    if precision === :quad
        return _call_real_rmn(prefix, m, n, c, x; precision, kind, with_accuracy = true).accuracy
    end

    lib = _require_backend_library(precision)
    suffix = _real_suffix(precision)
    symbol = Symbol(String(prefix) * "_rmn_batch" * suffix * "_acc")
    fnptr = _symbol_pointer(lib, symbol)

    n_x = Cint(length(x))
    x64 = Float64.(x)
    value_re = zeros(Float64, n_x)
    value_im = zeros(Float64, n_x)
    deriv_re = zeros(Float64, n_x)
    deriv_im = zeros(Float64, n_x)
    naccr = zeros(Cint, n_x)
    status = zeros(Cint, n_x)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble},
            Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}),
        Cint(m), Cint(n), Cdouble(c), n_x, x64, Cint(kind), value_re,
        value_im, deriv_re, deriv_im, naccr, status)

    _check_vector_status(status)
    return _reported_accuracy(naccr, complex.(value_re, value_im), precision)
end

function _call_complex_smn_accuracy(
        prefix::Symbol, m::Integer, n::Integer, c::Complex, eta::AbstractVector{<:Real};
        precision::Symbol = :double, normalize::Bool = false)
    if precision === :quad
        result = _call_complex_quad(prefix, m, n, c, eta, 1, _bool_to_cint(normalize))
        values = complex.(result.data[1, :], result.data[2, :])
        return _reported_accuracy(result.accuracy, values, precision)
    end

    lib = _require_backend_library(precision)
    suffix = _complex_suffix(precision)
    symbol = Symbol(String(prefix) * "_smn_batch" * suffix * "_acc")
    fnptr = _symbol_pointer(lib, symbol)

    n_eta = Cint(length(eta))
    eta64 = Float64.(eta)
    value_re = zeros(Float64, n_eta)
    value_im = zeros(Float64, n_eta)
    deriv_re = zeros(Float64, n_eta)
    deriv_im = zeros(Float64, n_eta)
    naccs = zeros(Cint, n_eta)
    status = Ref{Cint}(0)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cdouble, Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble},
            Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}, Ref{Cint}),
        Cint(m), Cint(n), Cdouble(real(c)), Cdouble(imag(c)),
        n_eta, eta64, _bool_to_cint(normalize),
        value_re, value_im, deriv_re, deriv_im, naccs, status)

    _check_scalar_status(status[])
    return _reported_accuracy(naccs, complex.(value_re, value_im), precision)
end

function _call_complex_rmn_accuracy(prefix::Symbol, m::Integer, n::Integer, c::Complex,
        x::AbstractVector{<:Real}; precision::Symbol = :double, kind::Integer = 1)
    if precision === :quad
        result = _call_complex_quad(prefix, m, n, c, x, 2, kind)
        values = complex.(result.data[5, :], result.data[6, :])
        return _reported_accuracy(result.accuracy, values, precision)
    end

    lib = _require_backend_library(precision)
    suffix = _complex_suffix(precision)
    symbol = Symbol(String(prefix) * "_rmn_batch" * suffix * "_acc")
    fnptr = _symbol_pointer(lib, symbol)

    n_x = Cint(length(x))
    x64 = Float64.(x)
    value_re = zeros(Float64, n_x)
    value_im = zeros(Float64, n_x)
    deriv_re = zeros(Float64, n_x)
    deriv_im = zeros(Float64, n_x)
    naccr = zeros(Cint, n_x)
    status = zeros(Cint, n_x)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cdouble, Cint, Ptr{Cdouble}, Cint, Ptr{Cdouble},
            Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}),
        Cint(m), Cint(n), Cdouble(real(c)), Cdouble(imag(c)), n_x, x64, Cint(kind),
        value_re, value_im, deriv_re, deriv_im, naccr, status)

    _check_vector_status(status)
    return _reported_accuracy(naccr, complex.(value_re, value_im), precision)
end

function _call_real_eigenvalue(
        prefix::Symbol, m::Integer, n::Integer, c::Real; precision::Symbol = :double)
    if _is_exact_spherical_limit(c)
        return precision === :quad ? BigFloat(n * (n + 1)) : Float64(n * (n + 1))
    end
    if _use_small_parameter_expansion(c)
        T = precision===:quad ? BigFloat : Float64
        spheroid = prefix===:oblate ? :oblate : :prolate
        plan = _small_parameter_plan(m, n, c, spheroid, precision)
        return T(plan.lambda)
    end

    lib = _require_backend_library(precision)
    symbol = if precision === :quad
        Symbol(String(prefix) * "_eigenvalue_quad_fullsplit")
    else
        suffix = _real_suffix(precision)
        Symbol(String(prefix) * "_eigenvalue" * suffix)
    end
    fnptr = _symbol_pointer(lib, symbol)

    if precision === :quad
        c_hi, c_lo = _split_real_to_double_pair(c)
        eig_hi = Ref{Cdouble}(0.0)
        eig_lo = Ref{Cdouble}(0.0)
        status = Ref{Cint}(0)

        ccall(fnptr, Cvoid,
            (Cint, Cint, Cdouble, Cdouble, Ref{Cdouble}, Ref{Cdouble}, Ref{Cint}),
            Cint(m), Cint(n), Cdouble(c_hi), Cdouble(c_lo), eig_hi, eig_lo, status)

        _check_scalar_status(status[])
        return BigFloat(eig_hi[]) + BigFloat(eig_lo[])
    end

    eig = Ref{Cdouble}(0.0)
    status = Ref{Cint}(0)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Ref{Cdouble}, Ref{Cint}),
        Cint(m), Cint(n), Cdouble(c), eig, status)

    _check_scalar_status(status[])
    return eig[]
end

function _call_complex_eigenvalue(
        prefix::Symbol, m::Integer, n::Integer, c::Complex; precision::Symbol = :double)
    if _is_exact_spherical_limit(c)
        T = precision === :quad ? BigFloat : Float64
        return complex(T(n) * (T(n) + 1), zero(T))
    end
    if _use_small_parameter_expansion(c)
        T = precision === :quad ? BigFloat : Float64
        spheroid = prefix === :cprolate ? :prolate : :oblate
        return Complex{T}(_small_parameter_plan(m, n, c, spheroid, precision).lambda)
    end
    if iszero(real(c))
        opposite=prefix===:cprolate ? :oblate : :psms
        return complex(_call_real_eigenvalue(opposite, m, n, abs(imag(c)); precision))
    end

    if precision === :quad
        result = _call_complex_quad(prefix, m, n, c, [0], 0, 0)
        return complex(result.data[1, 1], result.data[2, 1])
    end

    lib = _require_backend_library(precision)
    suffix = _complex_suffix(precision)
    symbol = Symbol(String(prefix) * "_eigenvalue" * suffix)
    fnptr = _symbol_pointer(lib, symbol)

    eig_re = Ref{Cdouble}(0.0)
    eig_im = Ref{Cdouble}(0.0)
    status = Ref{Cint}(0)

    ccall(fnptr, Cvoid,
        (Cint, Cint, Cdouble, Cdouble, Ref{Cdouble}, Ref{Cdouble}, Ref{Cint}),
        Cint(m), Cint(n), Cdouble(real(c)), Cdouble(imag(c)), eig_re, eig_im, status)

    _check_scalar_status(status[])
    return complex(eig_re[], eig_im[])
end

"""
Spheroidal angular wave functions of the first or second kind.

Computes prolate or oblate angular functions and their coordinate derivatives.
`kind=1` (default) selects Ps; `kind=2` selects the Ferrers-branch Qs of
DLMF 30.5 and 30.8(ii), on the real interval -1 < η < 1.

The first-kind functions are eigenfunction solutions to the angular wave equation,
orthogonal on the interval η ∈ [-1, 1]. They closely resemble associated Legendre
polynomials when c is small.

**Mathematical Background:**
- The spheroidal wave equation separates into radial and angular parts
- Prolate angular equation: d/dη[(1-η²)dS/dη] + [λ - c²η² - m²/(1-η²)]S = 0
- For oblate angular functions, replace -c²η² by +c²η²
- Here λ(c,m,n) is the eigenvalue (separation constant)
- Angular values and derivatives include the Condon–Shortley phase (-1)^m
- Order m: 0 ≤ m ≤ n
- Degree n: defines which eigenvalue/eigenfunction to compute

**Parameters:**

    m::Integer
        Order parameter (must satisfy 0 ≤ m ≤ n)
    n::Integer  
        Degree parameter (defines eigenfunction; n ≥ 0)
    c::Real or Complex
        Size parameter (prolate: c = kd/2 with k=wavenumber, d=interfocal distance)
        Real c and real coordinates give real angular values.
    η::Union{Number,AbstractVector{<:Number}}
        Real points in [-1, 1], or complex points off the real rays outside [-1, 1].
        Complex values continue the real-coordinate normalization.
        Scalar inputs are forwarded as a one-point batch
    
    Keyword Arguments:
        spheroid::Symbol = :prolate
            :prolate or :oblate geometry
            - :prolate: elongated spheroid (ζ > 0 in ξ,η,ϕ coordinates)
            - :oblate: flattened spheroid (ζ < 0)
        
        precision::Symbol = :double
            :double (default) or :quad precision
            - :double: Float64 outputs (about 16 significant decimal digits)
            - :quad: BigFloat outputs, targeting quad precision (slower)
        
        normalize::Bool = false
            Whether to scale by sqrt((2n+1)(n-m)! / (2(n+m)!))
            - false: Meixner-Schafke normalization (norm → ∞ as m → ∞)
            - true: Unity normalization (constant norm, convenient for applications)
            - Only available for kind=1; kind=2 rejects normalize=true

        kind::Integer = 1
            1: regular first-kind Ps, with the existing normalization
            2: second-kind Qs, normalized by DLMF 30.5.4 and 30.11.4
               Qs has parity (-1)^(n-m+1), and equals Ferrers Q_n^m at c=0.
               Endpoint values and derivatives are signed, one-sided infinities.
               Complex c uses the same eigenmode branch as kind=1.

        scaled::Bool = false
            Return value and derivative as (mantissa, exponent) arrays, with
            value = mantissa * 10^exponent, preserving native scaling.
        logderivative::Bool = false
            Append S′/S with one-sided endpoint limits. Other computed zeros give NaN.
        second_derivative::Bool = false
            Append S″ from the ODE, using one-sided limits at singular endpoints.
        derivatives::Integer = 1
            Return coordinate derivatives through order 1–4, with one-sided endpoint limits.

**Returns:**
    NamedTuple with fields:
    - .value::Vector{Real or Complex}
        Function values Smₙ(η, c) at each η point
    - .derivative::Vector{Real or Complex}
        First derivatives dSmₙ/dη at each η point

**Accuracy:**
    Accuracy depends on parameter, order and coordinate. Native quad arithmetic has fixed precision. BigFloat settings affect output rounding and guarded calculations, without guaranteeing arbitrary-precision accuracy. See [Precision and outputs](@ref precision-and-outputs).

**Special Cases:**
    - c = 0: Returns Ferrers P_n^m (kind=1) or Q_n^m (kind=2)
    - kind=1, η = ±1: Returns one-sided limits for all supported c.
      Values vanish for m > 0. First derivatives are finite for m = 0 and m = 2,
      divergent for m = 1, and zero for m > 2. A zero value can have a nonzero slope.
      The regular factorization S = (1-η²)^(m/2)F(η), with F analytic at the
      endpoints, gives S′(1) = -2F(1) when m = 2.
    - c → ∞: Functions oscillate rapidly; use appropriate η resolution
    - Parity in η is (-1)^(n-m) for kind=1 and (-1)^(n-m+1) for kind=2
    - Qs is logarithmically singular at ±1 for m=0 and algebraically singular
      for m>0. Its logarithmic derivative has limits -Inf at -1 and Inf at +1.
      Singular or unresolved second-kind normalization raises an error.

**Performance:**
    - Real-coordinate first-kind batches use the native Fortran backend.
    - Complex coordinates use differential-equation continuation.
    - Second-kind batches reuse coefficient data and Taylor propagation across
      sorted coordinates. They are slower, particularly near singular endpoints.

**Examples:**
    
    # Basic usage: prolate Smn with c=1.5
    η = [-0.9, -0.5, 0, 0.5, 0.9]
    result = smn(1, 2, 1.5, η)
    println(result.value)         # Function values
    println(result.derivative)    # Derivatives
    
    # Normalized functions (unity norm)
    result_norm = smn(0, 3, 10.0, η; normalize=true)
    
    # Oblate spheroid with higher precision
    result_quad = smn(2, 4, 5.0, η; spheroid=:oblate, precision=:quad)
    
    # Complex parameter (advanced)
    c_complex = 1.5 + 0.1im
    result_c = smn(1, 2, c_complex, η)

    # Second kind, with quad precision
    qs = smn(1, 2, 1.25, 0.3; kind=2, precision=:quad)

**Notes:**
    - Order and degree must satisfy 0 ≤ m ≤ n
    - All η values must be in [-1, 1]
    - With kind=1 and normalize=false, uses Meixner–Schäfke normalization
    - Angular values and derivatives include the Condon–Shortley phase (-1)^m
    - Complex c continues the eigenmode and normalization sign vertically from
      real(c), matching neighboring native labels of the same parity when needed.
      Unresolved continuation paths raise an error. See `eigenvalue_sweep` for
      eigenvalue continuation along an explicit complex path.

**References:**
    - DLMF §30.2: https://dlmf.nist.gov/30.2
    - DLMF §30.4(i), phase after Eq. 30.4.1 and exact-zero identity Eq. 30.4.2:
      https://dlmf.nist.gov/30.4#i
    - Second-kind definition and normalization: https://dlmf.nist.gov/30.5
      and https://dlmf.nist.gov/30.8#ii
    - Van Buren & Boisvert (2004): Accurate calculation of prolate spheroidal wave functions
"""
function smn(m::Integer, n::Integer, c::Union{Real, Complex}, eta::Real;
        kwargs...)
    return smn(m, n, c, [eta]; kwargs...)
end

function smn(m::Integer, n::Integer, c::Union{Real, Complex}, eta::AbstractVector{<:Real};
        spheroid::Symbol = :prolate, precision::Symbol = :double, normalize::Bool = false,
        kind::Integer = 1, second_derivative::Bool = false, scaled::Bool = false, logderivative::Bool = false,
        derivatives::Integer = 1, precision_bits = nothing, max_terms::Integer = 512)
    _validate_wave_arguments(m, n, c, eta, spheroid, precision, :angular; kind)
    derivatives in 1:4 || throw(ArgumentError("derivatives must be in 1:4"))
    precision_bits === nothing || return _smn_at_precision(m, n, c, eta;
        spheroid, precision, precision_bits, max_terms, normalize, kind,
        derivatives, second_derivative, scaled, logderivative)
    derivatives > 2 &&
        return _coordinate_derivatives(m, n, c, eta, spheroid, precision, :angular,
            kind, normalize, scaled, logderivative, derivatives)
    second_derivative |= derivatives == 2
    if c isa Complex && iszero(real(c)) && !iszero(c)
        opposite=spheroid===:prolate ? :oblate : :prolate
        r=smn(m, n, abs(imag(c)), eta; spheroid = opposite, precision,
            normalize, kind, scaled, logderivative, second_derivative)
        return map(
            v->v isa NamedTuple ? (; mantissa = complex.(v.mantissa), v.exponent) :
               complex.(v), r)
    end
    if kind == 2
        return _angular_second_kind(m, n, c, eta, spheroid, precision, normalize,
            scaled, logderivative, second_derivative)
    end
    if _use_angular_expansion(n, c, spheroid)
        return _coefficient_smn(m, n, c, eta, spheroid, precision, normalize,
            scaled, logderivative, second_derivative)
    end
    if scaled || logderivative
        return _extended_wave(m, n, c, eta, spheroid, precision, :angular,
            Int(normalize), scaled, logderivative, second_derivative)
    end

    result = if c isa Real
        prefix = spheroid === :prolate ? :psms : :oblate
        _call_real_smn(prefix, m, n, c, eta; precision = precision, normalize = normalize)
    else
        prefix = spheroid === :prolate ? :cprolate : :coblate
        _call_complex_smn(
            prefix, m, n, c, eta; precision = precision, normalize = normalize)
    end
    result = _angular_phase!(result, m)
    _fix_regular_endpoints!(
        result, m, n, c, eta, spheroid, precision, :angular, Int(normalize))
    return second_derivative ?
           _wave_second_derivative(
        result, m, n, c, eta, spheroid, precision, :angular; option = Int(normalize)) :
           result
end

"""
Spheroidal radial wave functions and coordinate derivatives.

Computes prolate or oblate spheroidal radial wave functions and their derivatives.
Ordinary calls reconstruct the values. `scaled=true` instead preserves native
mantissas and decimal exponents to avoid reconstruction overflow and underflow.

These are eigenfunction solutions to the radial part of the spheroidal wave equation,
defined for x >= 1 (prolate) or x >= 0 (oblate), for real or complex parameters.
At the prolate endpoint, only the first kind is defined.
Four kinds of radial functions are available.

**Mathematical Background:**
- Prolate radial functions satisfy: d/dξ[(ξ²-1)dRmₙ/dξ] + [c²ξ² - λ - m²/(ξ²-1)]Rmₙ = 0
- λ(c,m,n) is the eigenvalue from the angular function problem
- Functions are related to spherical Bessel and Hankel functions when c→0
- Characteristic-exponent representation: R = R_characteristic × 10^exponent

**Parameters:**

    m, n, c: See smn() documentation
    
    x::Union{Number,AbstractVector{<:Number}}
        Radial evaluation points
        - Real prolate: x >= 1. Real oblate: x >= 0.
        - Complex prolate: excludes the real segment [-1, 1).
        - Complex oblate: excludes imaginary rays z=iy with abs(y) >= 1.
          Continuation through z=0 fixes the oblate branch.
    
    kind::Integer = 1
        Which radial function kind:
        
        1: First kind R₁ (propagating, finite at x→∞)
           - Regular solution; used for most applications
           - Analogous to spherical Bessel j_ℓ(kr)
        
        2: Second kind R₂
           - Complementary solution
           - Analogous to spherical Bessel y_ℓ(kr)
        
        3: Third kind (linear combination) = R₁ + i·R₂
           - Hankel function analog (outgoing wave)
        
        4: Fourth kind (linear combination) = R₁ - i·R₂
           - Alternate Hankel function analog

**Output options:**
    - `scaled=true`: return `(mantissa, exponent)` arrays for values and derivatives,
      representing `mantissa*10^exponent`.
    - `logderivative=true`: append `R′/R`, calculated before output conversion;
      use one-sided endpoint limits and return NaN at other computed zeros.
    - `second_derivative=true`: append R″ from the ODE, with one-sided limits for
      the regular prolate first kind at x=1; undefined kinds retain NaN.
    - `derivatives=1`: return coordinate derivatives through order 1–4.
      Endpoint derivatives use finite or infinite one-sided limits.
    - `normalization=:static`: evaluate c^(-n)*R₁ or c^(n+1)*R₂, including
      their limits at c=0. Supports kinds 1 and 2. The default is `:standard`.

**Returns (default options):**
    NamedTuple with fields:
    - .value::Vector{ComplexF64 or Complex{BigFloat}}
        Function values Rmₙ(x, c) (always complex, even for real input)
        Real parameters give real kinds 1/2 and complex combinations for kinds 3/4.
        Complex parameters can give complex values for every kind.
    
    - .derivative::Vector{ComplexF64 or Complex{BigFloat}}
        First derivatives dRmₙ/dx

**Accuracy & Overflow Protection:**
    - Complex kinds 3/4 use direct spherical Hankel expansions, preserving the
      outgoing/incoming exponential and its coordinate derivatives
    - Uses characteristic-exponent representation internally
    - Ordinary output can overflow or underflow during reconstruction
    - `scaled=true` transfers mantissas and exponents before reconstruction
    - Scaling does not improve the native solver's numerical accuracy

**Special Cases:**
    - c = 0: Requires `normalization=:static`
    - x = 1 (prolate boundary): kinds 2–4 return NaN
    - Large c or x: Rapid oscillation; may need fine resolution

**Examples:**
    
    # Basic radial function (kind 1)
    x = [1.5, 2.0, 3.0, 5.0]
    r1 = rmn(0, 1, 200, x; kind=1)
    println(r1.value)
    
    # Second kind for same parameter set
    r2 = rmn(0, 1, 200, x; kind=2)
    
    # Hankel-like combinations
    r3_hankel = rmn(0, 1, 200, x; kind=3)  # Outgoing wave
    r4_hankel = rmn(0, 1, 200, x; kind=4)  # Incoming wave
    
    # Verification: scaled prolate Wronskian should be one (c=200 here)
    W = r1.value .* r2.derivative - r1.derivative .* r2.value
    println(200 .* (x.^2 .- 1) .* W)  # Approximately one at each point
    
    # Oblate spheroid
    r_oblate = rmn(1, 2, 500, x; spheroid=:oblate, kind=1)

**Notes:**
    - Return values are complex even when c and x are real
    - For real c and x, kinds 1 and 2 are real and kinds 3 and 4 are complex
    - Scalar coordinates return length-one arrays
    - For real c > 0: W = 1/(c*(x²-1)) (prolate), 1/(c*(x²+1)) (oblate)

**Performance:**
    - Vectorized batch computation in Fortran
    - Four kinds computed efficiently in single Fortran call
    - Typical: 1000 points in ~0.001s

**References:**
    - DLMF §30.3: https://dlmf.nist.gov/30.3
    - Van Buren & Boisvert (2004): Accurate calculation of prolate spheroidal wave functions
"""
function rmn(m::Integer, n::Integer, c::Union{Real, Complex}, x::AbstractVector{<:Real};
        spheroid::Symbol = :prolate, precision::Symbol = :double, kind::Integer = 1,
        second_derivative::Bool = false, scaled::Bool = false, logderivative::Bool = false,
        derivatives::Integer = 1, normalization::Symbol = :standard,
        precision_bits = nothing, max_terms::Integer = 512)
    _validate_wave_arguments(m, n, c, x, spheroid, precision, :radial; kind, normalization)
    derivatives in 1:4 || throw(ArgumentError("derivatives must be in 1:4"))
    precision_bits === nothing || return _rmn_at_precision(m, n, c, x;
        spheroid, precision, precision_bits, max_terms, kind, normalization,
        derivatives, second_derivative, scaled, logderivative)
    derivatives > 2 &&
        return _coordinate_derivatives(m, n, c, x, spheroid, precision, :radial,
            kind, false, scaled, logderivative, derivatives; normalization)
    second_derivative |= derivatives == 2
    if normalization === :static || _radial_needs_analytic(c, x, kind) ||
       (c isa Complex && spheroid === :prolate && any(isone, x))
        return _radial_analytic_wave(m, n, c, x, spheroid, precision, kind, scaled,
            logderivative, second_derivative; normalization)
    end
    if scaled || logderivative
        return _extended_wave(m, n, c, x, spheroid, precision, :radial, kind,
            scaled, logderivative, second_derivative)
    end

    result = if c isa Real
        prefix = spheroid === :prolate ? :psms : :oblate
        _call_real_rmn(prefix, m, n, c, x; precision = precision, kind = kind)
    else
        prefix = spheroid === :prolate ? :cprolate : :coblate
        _call_complex_rmn(prefix, m, n, c, x; precision = precision, kind = kind)
    end
    _fix_regular_endpoints!(result, m, n, c, x, spheroid, precision, :radial, kind)
    return second_derivative ?
           _wave_second_derivative(
        result, m, n, c, x, spheroid, precision, :radial; option = kind) : result
end

function rmn(m::Integer, n::Integer, c::Union{Real, Complex}, x::Real; kwargs...)
    rmn(m, n, c, [x]; kwargs...)
end

"""
    radial_wronskian(m, n, c, x; spheroid=:prolate, precision=:double, form=:raw, normalization=:standard)

Return `W = R1 .* R2′ - R1′ .* R2` at the radial coordinates `x`.
Here `R1` and `R2` are [`rmn`](@ref) kinds 1 and 2, and primes denote
coordinate derivatives. This function always uses that pair; it has no `kind`
or `normalize` keyword.

### Arguments and keywords

- `m`, `n`: integer order and degree, `0 <= m <= n`.
- `c`: finite real or complex parameter, with the same domain as `rmn`.
- `x`: scalar or nonempty vector of radial coordinates, with the same complex
  cuts as `rmn`. For real coordinates use `x>1` for
  prolate and `x>=0` for oblate geometry. The prolate endpoint `x=1` is singular
  for the second-kind solution, so it cannot give a finite Wronskian check.
- `spheroid=:prolate`: geometry, `:prolate` or `:oblate`.
- `precision=:double`: `:double` or `:quad`, selecting `Float64` or `BigFloat`
  components in the result.
- `form=:raw`: return `W`. `:normalized` returns `c*(x^2-σ)*W` and `:error`
  returns `abs(c*(x^2-σ)*W - 1)`, with `σ=1` for prolate and `σ=-1` for oblate.
- `normalization=:static`: use the static-normalized pair, with W=1/(x²-σ)
  and normalized output (x²-σ)*W. Includes c=0.

### Returns

A vector with one entry per coordinate (length one for scalar `x`).
`:raw` and `:normalized` return `ComplexF64` or `Complex{BigFloat}` entries;
`:error` returns real `Float64` or `BigFloat` entries.

For real `c > 0`, the standard normalization gives `W(x) = 1/(c*(x^2-1))`
for prolate functions and `W(x) = 1/(c*(x^2+1))` for oblate functions.
The raw Wronskian therefore varies with position. At `c=0`, standard
normalization throws `DomainError`, as for `rmn`.

Use the normalized Wronskian error to check consistency:

```jldoctest
julia> errors = radial_wronskian(0, 1, 2.0, [1.5, 2.0, 3.0];
           precision=:quad, form=:error);

julia> maximum(errors) < 1e-30
true
```

Normalized forms preserve scaling during intermediate products.

!!! warning "Consistency, not an error bound"
    Correlated errors in the two solutions can preserve the Wronskian.
    Cancellation between the two products can also lose precision.
    The unit-normalization check above applies to real `c>0`; accepting complex
    inputs does not independently validate their branch normalization.

"""
function radial_wronskian(
        m::Integer, n::Integer, c::Union{Real, Complex}, x::AbstractVector{<:Real};
        spheroid::Symbol = :prolate, precision::Symbol = :double, form::Symbol = :raw,
        normalization::Symbol = :standard, precision_bits = nothing, max_terms::Integer = 512)
    form in (:raw, :normalized, :error) ||
        throw(ArgumentError("form must be :raw, :normalized or :error"))

    _validate_wave_arguments(m, n, c, x, spheroid, precision, :radial; normalization)
    precision_bits === nothing || return _radial_wronskian_at_precision(
        m, n, c, x, spheroid, precision, form, normalization, precision_bits, max_terms)
    if normalization === :static
        r1 = _static_radial_values(m, n, c, x, spheroid, precision, 1)
        r2 = _static_radial_values(m, n, c, x, spheroid, precision, 2)
        W = r1.value .* r2.derivative .- r1.derivative .* r2.value
        T = precision === :quad ? BigFloat : Float64
        form === :raw && return Complex{T}.(W)
        xs = _input_bigfloat.(x)
        factor = spheroid === :prolate ? (xs .- 1) .* (xs .+ 1) : xs .^ 2 .+ 1
        return form === :normalized ? Complex{T}.(factor .* W) : T.(abs.(factor .* W .- 1))
    end
    r1 = form === :raw ? rmn(m, n, c, x; spheroid, precision, kind = 1) :
         _scaled_native_values(m, n, c, x, spheroid, precision, :radial, 1)
    r2 = form === :raw ? rmn(m, n, c, x; spheroid, precision, kind = 2) :
         _scaled_native_values(m, n, c, x, spheroid, precision, :radial, 2)

    # W = r1 * r2' - r1' * r2
    W = r1.value .* r2.derivative - r1.derivative .* r2.value

    form === :raw && return W
    T = precision === :quad ? BigFloat : Float64
    xs = _input_bigfloat.(x)
    factor = spheroid === :prolate ? (xs .- 1) .* (xs .+ 1) : xs .^ 2 .+ 1
    normalized = c .* factor .* W
    return form === :normalized ? Complex{T}.(normalized) : T.(abs.(normalized .- 1))
end

function radial_wronskian(
        m::Integer, n::Integer, c::Union{Real, Complex}, x::Real; kwargs...)
    radial_wronskian(m, n, c, [x]; kwargs...)
end

"""
    eigenvalue(m, n, c; spheroid=:prolate, precision=:double,
               operator=:separation, form=:value, precision_bits=nothing,
               max_terms=512)

Compute the spheroidal separation constant λₘₙ(c), or an integral-operator eigenvalue.

Returns the eigenvalue associated with order `m`, degree `n`, and size parameter `c`
for either prolate or oblate spheroidal wave functions.

`operator=:separation` is the default. The integral operators require `m=0`,
`n>=0`, `spheroid=:prolate`, and finite real `c>=0`:

- `operator=:concentration`: eigenvalue Λ of the kernel
  `sin(c*(x-t))/(pi*(x-t))` integrated over `[-1,1]` (diagonal value `c/pi`).
  `form=:value` returns Λ, `:log` returns `log(Λ)`, and `:complement` returns
  `1-Λ` computed before output rounding. For positive c, `0<Λ<1`.
- `operator=:fourier`: eigenvalue μ of the kernel `exp(-im*c*x*t)` integrated
  over `[-1,1]`. Its phase is `(-im)^n`, and `Λ=c*abs2(μ)/(2pi)` for c>0.
  Only `form=:value` is supported. Returns `ComplexF64` or `Complex{BigFloat}`.

At c=0, concentration eigenvalues are zero; Fourier eigenvalues are 2 for
n=0 and zero otherwise. Concentration results are `Float64` or `BigFloat`.
Ordinary output may round to zero or one; use the logarithm or complement
forms to retain small tails. Working precision and expansion size are refined
internally; failed convergence raises an error. Definitions: DLMF 30.15.3, 30.15.5.

For the separation constant with complex `c`, follow degree `n` from `real(c)` vertically to `c`, matching
the same mode used by `smn` and `rmn`. Use `eigenvalue_sweep` with a complex
vector for continuation along another path; closed paths can exchange modes.

`precision_bits=p` uses the MPFR backend and returns `p`-bit `BigFloat` components.
`max_terms` bounds the expansion; failed convergence throws.
See [Precision and outputs](@ref precision-and-outputs) for accuracy limits.

Args:
    m, n, c: spheroidal parameters
    spheroid: `:prolate` or `:oblate`
    precision: `:double` or `:quad`

Returns:
    For the separation constant: real when `c` is real, complex when `c` is complex.
    Integral-operator return types are specified above.
"""
function eigenvalue(m::Integer, n::Integer, c::Union{Real, Complex};
        spheroid::Symbol = :prolate, precision::Symbol = :double,
        operator::Symbol = :separation, form::Symbol = :value,
        precision_bits = nothing, max_terms::Integer = 512)
    _validate_precision(precision)
    operator in (:separation, :concentration, :fourier) ||
        throw(ArgumentError("operator must be :separation, :concentration or :fourier"))
    if precision_bits !== nothing
        operator === :separation || return _integral_eigenvalue_at_precision(
            m, n, c, spheroid, precision, operator, form, precision_bits, max_terms)
        form === :value || throw(ArgumentError("the separation constant supports only form=:value"))
        _validate_coefficient_options(m, n, c, spheroid, precision, nothing,
            max_terms, :orthonormal)
        bits = _validate_precision_bits(precision_bits)
        eigenpair = _solve_coefficient_eigenpair_at_precision(m, n, c, spheroid, precision, bits,
            nothing, max_terms, false)
        return _round_to_bigfloat(eigenpair.lambda, bits)
    end
    operator!==:separation &&
        return _integral_eigenvalue(m, n, c, spheroid, precision, operator, form)
    form===:value ||
        throw(ArgumentError("the separation constant supports only form=:value"))
    if spheroid != :prolate && spheroid != :oblate
        error("spheroid must be :prolate or :oblate, got :$spheroid")
    end

    if c isa Real
        prefix = spheroid === :prolate ? :psms : :oblate
        return _call_real_eigenvalue(prefix, m, n, c; precision = precision)
    else
        prefix = spheroid === :prolate ? :cprolate : :coblate
        0 <= m <= n || error("require 0 <= m <= n")
        iszero(real(c)) && return _call_complex_eigenvalue(prefix, m, n, c; precision)
        return _complex_mode_state(prefix, m, n, c, precision).lambda
    end
end

include("eigenvalue_sweep.jl")

"""
    jacobian_eigen(m, n, c; spheroid=:prolate, precision=:double,
                   operator=:separation, form=:value, order=1, h=nothing,
                   diagnostics=false, adaptive=true, rtol=1e-6, atol=1e-10)

Differentiate [`eigenvalue`](@ref) with respect to `c`. Order and degree satisfy
`0 <= m <= n`. The default uses analytic differentiation; an explicit `h`
selects finite differences.
`precision_bits=p` uses analytic identities for both orders when `h=nothing`.
Supplying `h` selects finite differences with guarded arithmetic at the requested precision.

### Keywords

- `spheroid=:prolate`: `:prolate` or `:oblate`.
- `precision=:double`: `:double` or `:quad`, with `Float64` or `BigFloat`
  components in the result.
- `operator=:separation`: differentiate the separation constant.
  `:concentration` and `:fourier` require real `c >= 0`, `m=0`, and `:prolate`.
- `order=1`: use `order=2` for the second parameter derivative. Without `precision_bits`, this differences
  analytic first derivatives with fourth-order stencils and step refinement.
  Complex results have `d2_dcreal2`, `d2_dcreal_dcimag`, and `d2_dcimag2` fields.
  `diagnostics=true` appends a shared `metadata` field for order 2.
- `form=:value`: differentiate the selected eigenvalue. Concentration also
  accepts `:log` and `:complement`, giving derivatives of `log(Λ)` and `1-Λ`.
- `h=nothing`: analytic first derivatives or an automatic step for order 2.
  A positive finite step selects centered differences. Integral operators
  require `h<c` for order 1 or `2h<c` for order 2 when `c>0`.
  Integral stencils use forward differences at zero.
- `diagnostics=false`: include diagnostic fields when `true`; see below.
- `adaptive=true`: allow smaller finite-difference steps when consistency is poor.
  Has no effect on the default analytic calculation.
- `rtol=1e-6`, `atol=1e-10`: positive finite relative and absolute tolerances
  for finite-difference step-halving checks; not requested accuracy bounds.

### Returns

For real `c`, return a scalar derivative, or `(derivative, metadata)` when
`diagnostics=true`. Concentration results are real; Fourier results are complex.

For order 1 and complex `c=a+ib`, return `(d_dcreal, d_dcimag)`, containing `∂λ/∂a` and `∂λ/∂b`.
With metadata, append `metadata_dcreal` and `metadata_dcimag`.
On a local analytic branch, `d_dcimag = im*d_dcreal`.

### Diagnostics

Metadata includes `method`, `finite_flag`, `conditioning_flag`, and
`suggested_action`. Coefficient differentiation reports expansion refinement,
tail size, eigenvalue conditioning, and eigenproblem/sensitivity residuals;
`step_used` and `relative_change_when_halving_step` are `nothing`.
Finite differences populate those two step fields, with conditioning
`:good`, `:warning`, or `:poor` and action `:accept`, `:retry_smaller_h`, or `:use_quad`.
Unresolved curvature returns action `:unresolved` in quad precision. Integral limits use 
`:right_limit`.

!!! note "Zero bandwidth"
    First derivatives are `Λ₀′=2/π` and `μ₁′=-2im/3`, otherwise zero.
    Second derivatives are `μ₀″=-2/9` and `μ₂″=-8/45`, otherwise zero.
    `form=:log` returns `Inf` for order 1 and `-Inf` for order 2, with
    `conditioning_flag=:singular`. Both require `h=nothing` at zero.

!!! warning "Reliability"
    Metadata supplies diagnostics, not error bounds. Near coalescing complex
    eigenvalues, parameter derivatives can be ill-conditioned.

```jldoctest
julia> Float64(jacobian_eigen(1, 2, 1.25; precision=:quad))
1.041344475752298

julia> j = jacobian_eigen(0, 2, 1.0; operator=:concentration, diagnostics=true);

julia> j.metadata.conditioning_flag
:good
```
"""
function jacobian_eigen(m::Integer, n::Integer, c::Union{Real, Complex};
        spheroid::Symbol = :prolate, precision::Symbol = :double, h = nothing,
        diagnostics::Bool = false, adaptive::Bool = true,
        rtol::Real = 1e-6, atol::Real = 1e-10,
        operator::Symbol = :separation, form::Symbol = :value,
        order::Integer = 1, precision_bits = nothing, max_terms::Integer = 512)
    _validate_precision(precision)
    _validate_jacobian_tolerances(rtol, atol)
    operator in (:separation, :concentration, :fourier) ||
        throw(ArgumentError("operator must be :separation, :concentration or :fourier"))
    order in (1, 2) || throw(ArgumentError("order must be 1 or 2"))
    operator === :separation && form !== :value &&
        throw(ArgumentError("the separation constant supports only form=:value"))
    precision_bits === nothing || return _eigen_jacobian_at_precision(
        m, n, c, spheroid, precision, operator, form, precision_bits, max_terms, order, h, diagnostics, adaptive, rtol, atol)
    order == 2 && return _eigen_curvature(m, n, c, spheroid, precision, operator, form, h,
        diagnostics, adaptive, rtol, atol)
    operator!==:separation && return _integral_eigen_jacobian(m, n, c, spheroid, precision,
        operator, form, h, diagnostics, adaptive, rtol, atol)
    h === nothing &&
        return _coefficient_eigen_jacobian(m, n, c, spheroid, precision, diagnostics)
    step = _resolve_jacobian_step(c, h, precision)
    if c isa Real
        calc = s -> begin
            cp = c + s
            cm = c - s
            fp = eigenvalue(m, n, cp; spheroid = spheroid, precision = precision)
            fm = eigenvalue(m, n, cm; spheroid = spheroid, precision = precision)
            (fp - fm) / (2 * s)
        end
        derivative, metadata = _finite_difference_diagnostics(
            calc, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        return diagnostics ? (derivative = derivative, metadata = metadata) : derivative
    else
        evaluate = _complex_local_evaluator(m, n, c, spheroid, precision)
        calc_re = s -> begin
            fp = evaluate(c+s)
            fm = evaluate(c-s)
            (fp - fm) / (2 * s)
        end
        calc_im = s -> begin
            fp = evaluate(c+s*im)
            fm = evaluate(c-s*im)
            (fp - fm) / (2 * s)
        end
        d_dcreal, metadata_dcreal = _finite_difference_diagnostics(
            calc_re, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        d_dcimag, metadata_dcimag = _finite_difference_diagnostics(
            calc_im, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)

        if diagnostics
            return (
                d_dcreal = d_dcreal,
                d_dcimag = d_dcimag,
                metadata_dcreal = metadata_dcreal,
                metadata_dcimag = metadata_dcimag
            )
        end
        return (d_dcreal = d_dcreal, d_dcimag = d_dcimag)
    end
end

"""
Numerical Jacobian of `smn` outputs with respect to `c`.

`precision_bits=p` supports both orders and explicit `h`; automatic second derivatives
refine the stencil until results agree at the requested precision.

`order=2` returns `d2value_dc2` and `d2derivative_dc2` for real `c`.
For complex `c`, use suffixes `dcreal2`, `dcreal_dcimag`, and `dcimag2`.
It differences analytic first derivatives using fourth-order stencils.
`h` selects the step and `diagnostics=true` appends shared step diagnostics.

By default, differentiate the normalized Legendre coefficient eigenvector and
evaluate its expansion at the requested coordinates. Eigenvalue and angular
sensitivities reuse the same internal coefficient calculation. For complex
parameters this uses the analytic bilinear normalization and the local branch
selected by `smn`. Imaginary-direction partials follow analyticity on that branch.
For order 1, supplying `h` selects centered finite differences with local phase transport.
At first-kind angular endpoints, the mixed coordinate/parameter derivative uses its
one-sided limit, which can be infinite.

`kind=2` differentiates Qs, including its DLMF normalization and differential
equation, on the same local branch as `smn(...; kind=2)`. It rejects
`normalize=true`. At the singular coordinates `eta=±1`, both parameter
derivatives return `NaN`; nearby interior coordinates remain supported.
Real first-kind derivatives with `abs(c) > n + 1` use extra working precision to
protect exponentially small interior values from cancellation.

For order 1 and real `c`, returns:
- `dvalue_dc`
- `dderivative_dc`

For order 1 and complex `c = a + ib`, returns:
- `dvalue_dcreal`, `dvalue_dcimag`
- `dderivative_dcreal`, `dderivative_dcimag`
"""
function jacobian_smn(
        m::Integer, n::Integer, c::Union{Real, Complex}, eta::AbstractVector{<:Real};
        spheroid::Symbol = :prolate, precision::Symbol = :double, normalize::Bool = false, h = nothing,
        kind::Integer = 1,
        diagnostics::Bool = false, adaptive::Bool = true,
        rtol::Real = 1e-6, atol::Real = 1e-10, order::Integer = 1,
        precision_bits = nothing, max_terms::Integer = 512)
    _validate_precision(precision)
    _validate_jacobian_tolerances(rtol, atol)
    _validate_wave_arguments(m, n, c, eta, spheroid, precision, :angular; kind)
    kind == 2 && normalize &&
        throw(ArgumentError("normalize=true is only defined for angular kind=1; Qs uses the DLMF second-kind normalization"))
    order in (1, 2) || throw(ArgumentError("order must be 1 or 2"))
    if precision_bits !== nothing
        return _wave_jacobian_at_precision(m, n, c, eta, spheroid, precision, :angular, kind,
            normalize, :standard, precision_bits, max_terms, order, h, diagnostics, adaptive, rtol, atol)
    end
    order == 2 && return _wave_curvature(
        m, n, c, eta, spheroid, precision, kind, normalize, :angular,
        h, diagnostics, adaptive, rtol, atol)
    if h === nothing
        return kind == 2 ?
               _qs_angular_jacobian(
            m, n, c, eta, spheroid, precision, normalize, diagnostics) :
               _coefficient_angular_jacobian(
            m, n, c, eta, spheroid, precision, normalize, diagnostics)
    end
    step = _resolve_jacobian_step(c, h, precision)
    if c isa Real
        cache = Dict{Any, Any}()
        evaluate(parameter) = get!(cache, parameter) do
            smn(m, n, parameter, eta; spheroid, precision, normalize, kind)
        end
        calc_value = s -> begin
            sp = evaluate(c+s)
            sm = evaluate(c-s)
            (sp.value .- sm.value) ./ (2 * s)
        end
        calc_derivative = s -> begin
            sp = evaluate(c+s)
            sm = evaluate(c-s)
            (sp.derivative .- sm.derivative) ./ (2 * s)
        end
        dvalue_dc, metadata_value = _finite_difference_diagnostics(
            calc_value, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dderivative_dc, metadata_derivative = _finite_difference_diagnostics(
            calc_derivative, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        if diagnostics
            return (
                dvalue_dc = dvalue_dc,
                dderivative_dc = dderivative_dc,
                metadata_value = metadata_value,
                metadata_derivative = metadata_derivative
            )
        end
        return (dvalue_dc = dvalue_dc, dderivative_dc = dderivative_dc)
    else
        evaluate = _angular_jacobian_evaluator(
            m, n, c, eta; spheroid, precision, normalize, kind)
        calc_value_re = s -> begin
            sp = evaluate(c + s)
            sm = evaluate(c - s)
            (sp.value .- sm.value) ./ (2 * s)
        end
        calc_value_im = s -> begin
            sp = evaluate(c + s * im)
            sm = evaluate(c - s * im)
            (sp.value .- sm.value) ./ (2 * s)
        end
        calc_derivative_re = s -> begin
            sp = evaluate(c + s)
            sm = evaluate(c - s)
            (sp.derivative .- sm.derivative) ./ (2 * s)
        end
        calc_derivative_im = s -> begin
            sp = evaluate(c + s * im)
            sm = evaluate(c - s * im)
            (sp.derivative .- sm.derivative) ./ (2 * s)
        end

        dvalue_dcreal, metadata_value_dcreal = _finite_difference_diagnostics(
            calc_value_re, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dvalue_dcimag, metadata_value_dcimag = _finite_difference_diagnostics(
            calc_value_im, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dderivative_dcreal, metadata_derivative_dcreal = _finite_difference_diagnostics(
            calc_derivative_re, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dderivative_dcimag, metadata_derivative_dcimag = _finite_difference_diagnostics(
            calc_derivative_im, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)

        if diagnostics
            return (
                dvalue_dcreal = dvalue_dcreal,
                dvalue_dcimag = dvalue_dcimag,
                dderivative_dcreal = dderivative_dcreal,
                dderivative_dcimag = dderivative_dcimag,
                metadata_value_dcreal = metadata_value_dcreal,
                metadata_value_dcimag = metadata_value_dcimag,
                metadata_derivative_dcreal = metadata_derivative_dcreal,
                metadata_derivative_dcimag = metadata_derivative_dcimag
            )
        end
        return (
            dvalue_dcreal = dvalue_dcreal,
            dvalue_dcimag = dvalue_dcimag,
            dderivative_dcreal = dderivative_dcreal,
            dderivative_dcimag = dderivative_dcimag
        )
    end
end

"""
Numerical Jacobian of `rmn` outputs with respect to `c`.

`precision_bits=p` supports both orders and explicit `h`; automatic second derivatives
refine the stencil until results agree at the requested precision.

`order=2` returns `d2value_dc2` and `d2derivative_dc2` for real `c`.
For complex `c`, use suffixes `dcreal2`, `dcreal_dcimag`, and `dcimag2`.
It differences analytic first derivatives using fourth-order stencils.
`h` selects the step and `diagnostics=true` appends shared step diagnostics.

By default, differentiate the normalized spherical-Bessel expansions and their
coefficient eigenproblem. Near boundaries where the second-kind expansion
converges slowly, propagate the differentiated radial equation from x=2.
Both geometries, all four kinds, and real/complex parameters are supported.
For order 1, supplying `h` selects centered finite differences with local mode transport.
The analytic path reports no finite-difference step. Its coefficient residuals
and series-tail checks are diagnostics, not rigorous error bounds.

At prolate x=1, first-kind derivatives use one-sided limits for real or complex
parameters. Other kinds return NaN. `normalization=:static` includes c=0 and
differentiates the static-normalized functions, including their powers of c.

Order 1 with explicit `h` reuses function values and coordinate derivatives.
Order 2 with standard normalization requires `2h<abs(c)`.
Step diagnostics are not accuracy bounds.

For order 1 and real `c`, returns:
- `dvalue_dc`
- `dderivative_dc`

For order 1 and complex `c = a + ib`, returns:
- `dvalue_dcreal`, `dvalue_dcimag`
- `dderivative_dcreal`, `dderivative_dcimag`
"""
function jacobian_rmn(
        m::Integer, n::Integer, c::Union{Real, Complex}, x::AbstractVector{<:Real};
        spheroid::Symbol = :prolate, precision::Symbol = :double, kind::Integer = 1, h = nothing,
        diagnostics::Bool = false, adaptive::Bool = true,
        rtol::Real = 1e-6, atol::Real = 1e-10, order::Integer = 1, normalization::Symbol = :standard,
        precision_bits = nothing, max_terms::Integer = 512)
    _validate_precision(precision)
    normalization === :standard && _validate_radial_parameter(c)
    _validate_jacobian_tolerances(rtol, atol)
    _validate_wave_arguments(m, n, c, x, spheroid, precision, :radial; kind, normalization)
    order in (1, 2) || throw(ArgumentError("order must be 1 or 2"))
    if precision_bits !== nothing
        return _wave_jacobian_at_precision(m, n, c, x, spheroid, precision, :radial, kind,
            false, normalization, precision_bits, max_terms, order, h, diagnostics, adaptive, rtol, atol)
    end
    order == 2 &&
        return _wave_curvature(m, n, c, x, spheroid, precision, kind, false, :radial,
            h, diagnostics, adaptive, rtol, atol; normalization)
    h === nothing && return _radial_analytic_jacobian(
        m, n, c, x, spheroid, precision, kind, diagnostics; normalization)
    step = _resolve_jacobian_step(c, h, precision)
    differentiate = _finite_difference_diagnostics
    if c isa Real
        T = precision === :quad ? BigFloat : Float64
        c = _input_float(T, c)
        cache = Dict{Any, Any}()
        evaluate(parameter) = get!(cache, parameter) do
            rmn(m, n, parameter, x; spheroid, precision, kind, normalization)
        end
        calc_value = s -> begin
            rp = evaluate(c+s)
            rm = evaluate(c-s)
            (rp.value .- rm.value) ./ (2 * s)
        end
        calc_derivative = s -> begin
            rp = evaluate(c+s)
            rm = evaluate(c-s)
            (rp.derivative .- rm.derivative) ./ (2 * s)
        end
        dvalue_dc, metadata_value = differentiate(calc_value, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dderivative_dc, metadata_derivative = differentiate(
            calc_derivative, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)

        if diagnostics
            return (
                dvalue_dc = dvalue_dc,
                dderivative_dc = dderivative_dc,
                metadata_value = metadata_value,
                metadata_derivative = metadata_derivative
            )
        end
        return (dvalue_dc = dvalue_dc, dderivative_dc = dderivative_dc)
    else
        _validate_wave_arguments(
            m, n, c, x, spheroid, precision, :radial; kind, normalization)
        evaluate = _complex_local_evaluator(
            m, n, c, spheroid, precision; points = x, kind, normalization)
        calc_value_re = s -> begin
            rp = evaluate(c+s)
            rm = evaluate(c-s)
            (rp.value .- rm.value) ./ (2 * s)
        end
        calc_value_im = s -> begin
            rp = evaluate(c+s*im)
            rm = evaluate(c-s*im)
            (rp.value .- rm.value) ./ (2 * s)
        end
        calc_derivative_re = s -> begin
            rp = evaluate(c+s)
            rm = evaluate(c-s)
            (rp.derivative .- rm.derivative) ./ (2 * s)
        end
        calc_derivative_im = s -> begin
            rp = evaluate(c+s*im)
            rm = evaluate(c-s*im)
            (rp.derivative .- rm.derivative) ./ (2 * s)
        end

        dvalue_dcreal, metadata_value_dcreal = differentiate(
            calc_value_re, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dvalue_dcimag, metadata_value_dcimag = differentiate(
            calc_value_im, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dderivative_dcreal, metadata_derivative_dcreal = differentiate(
            calc_derivative_re, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)
        dderivative_dcimag, metadata_derivative_dcimag = differentiate(
            calc_derivative_im, step; precision = precision,
            adaptive = adaptive, rtol = rtol, atol = atol)

        if diagnostics
            return (
                dvalue_dcreal = dvalue_dcreal,
                dvalue_dcimag = dvalue_dcimag,
                dderivative_dcreal = dderivative_dcreal,
                dderivative_dcimag = dderivative_dcimag,
                metadata_value_dcreal = metadata_value_dcreal,
                metadata_value_dcimag = metadata_value_dcimag,
                metadata_derivative_dcreal = metadata_derivative_dcreal,
                metadata_derivative_dcimag = metadata_derivative_dcimag
            )
        end
        return (
            dvalue_dcreal = dvalue_dcreal,
            dvalue_dcimag = dvalue_dcimag,
            dderivative_dcreal = dderivative_dcreal,
            dderivative_dcimag = dderivative_dcimag
        )
    end
end

"""
    find_c_for_eigenvalue(m, n, lambda_target; bracket,
                          spheroid=:prolate, precision=:double,
                          operator=:separation, form=:value,
                          atol=nothing, rtol=nothing, maxiter=160, use_jacobian=true)

Solve `eigenvalue(m, n, c) = lambda_target` for real `c`.
`m` and `n` are integer order and degree with `0 <= m <= n`;
`lambda_target` is the real target in the selected `operator` and `form`.
With `precision_bits=p`, outputs have `p` bits and tolerances default to `2^(-p-8)`; supplied tolerances may tighten them.

With `operator=:concentration`, solve for real prolate bandwidth with `m=0`.
`form=:value` interprets the target as Λ in [0,1); `:complement` as 1-Λ in
(0,1]; `:log` as log(Λ) in [-Inf,0). Exact unit concentration has no finite
bandwidth. A zero-concentration target requires a bracket containing zero.
Use complement or log targets to preserve extreme tails. The returned residual
is the computed value minus the target in the selected form (zero at an exact
zero-concentration match, including `form=:log`). Fourier inversion is unsupported.

Uses a bracketed hybrid strategy with guaranteed bisection fallback and optional
Jacobian-guided acceleration through `jacobian_eigen` when derivative quality is
acceptable.

### Keywords

- `bracket`: required finite interval `(c_lo, c_hi)`, with `c_lo < c_hi`.
  Its endpoint eigenvalues must enclose the target; an endpoint already within
  tolerance is returned immediately. Concentration requires `c_lo >= 0`.
- `operator=:separation`: invert the separation constant; `:concentration`
  inverts the concentration eigenvalue. `:fourier` is unsupported.
- `form=:value`: target convention; concentration also accepts `:log` and `:complement`.
- `spheroid=:prolate`: `:prolate` or `:oblate`; concentration requires `:prolate`.
- `precision=:double`: `:double` or `:quad`.
- `atol`, `rtol`: positive finite tolerances. Separation defaults are 1e-10 and
  1e-8, used for residual and bracket-width checks. Concentration defaults are
  1e-12/1e-10 (double), 1e-30/1e-28 (quad); the coordinate tolerance is
  `atol+rtol*abs(c)`. Concentration additionally requires the residual in
  `log(Λ/(1-Λ))` to be at most `rtol`, avoiding false convergence in either tail.
- `maxiter=160`: positive maximum number of iterations.
- `use_jacobian=true`: permit Newton steps using parameter derivatives.
  With `false`, separation inversion uses secant/bisection steps and concentration
  inversion uses bisection.

### Returns

A named tuple with fields:

| Field | Meaning |
|:--|:--|
| `converged::Bool` | Whether the stopping criteria were met; check before using `c`. |
| `c::T` | Returned bandwidth estimate. |
| `residual::T` | Computed eigenvalue minus target in the requested form. |
| `iterations::Int` | Iterations performed, not function evaluations; zero for an endpoint match. |
| `bracket::Tuple{T,T}` | Remaining search interval at termination, not the original input interval in general. |
| `method::Symbol` | Final step or termination reason, as listed below. |

`method=:endpoint` means an input endpoint met tolerance; `:newton` means a
derivative-based step; `:secant` means interpolation between bracket endpoints;
`:bisection` means interval halving. `:maxiter` means the iteration limit was
reached and `converged=false`. The method may change during the solve;
this field records only the final step or termination reason.

`T` is `Float64` for double precision and `BigFloat` for quad precision.
"""
function find_c_for_eigenvalue(m::Integer, n::Integer, lambda_target::Real;
        bracket::Tuple{<:Real, <:Real},
        spheroid::Symbol = :prolate,
        precision::Symbol = :double,
        atol::Union{Nothing, Real} = nothing,
        rtol::Union{Nothing, Real} = nothing,
        maxiter::Integer = 160,
        use_jacobian::Bool = true,
        operator::Symbol = :separation, form::Symbol = :value,
        precision_bits = nothing, max_terms::Integer = 512)
    _validate_precision(precision)
    operator in (:separation, :concentration) ||
        throw(ArgumentError("inverse bandwidth supports operator=:separation or :concentration"))
    operator===:separation && form!==:value &&
        throw(ArgumentError("the separation constant supports only form=:value"))
    precision_bits === nothing || return _find_c_at_precision(
        m, n, lambda_target, bracket, spheroid, precision, operator, form,
        precision_bits, atol, rtol, maxiter, use_jacobian, max_terms)
    T = precision===:quad ? BigFloat : Float64
    atol = atol===nothing ?
           (operator===:separation ? T(1e-10) :
            precision===:quad ? T(10)^(-30) : T(1e-12)) : _input_float(T, atol)
    rtol = rtol===nothing ?
           (operator===:separation ? T(1e-8) : precision===:quad ? T(10)^(-28) : T(1e-10)) :
           _input_float(T, rtol)
    if spheroid != :prolate && spheroid != :oblate
        error("spheroid must be :prolate or :oblate, got :$spheroid")
    end
    if !(isfinite(atol) && atol > 0)
        error("atol must be positive, got $atol")
    end
    if !(isfinite(rtol) && rtol > 0)
        error("rtol must be positive, got $rtol")
    end
    if maxiter <= 0
        error("maxiter must be positive, got $maxiter")
    end
    operator===:concentration && return _find_integral_bandwidth(m, n, lambda_target,
        bracket, spheroid, precision, form, atol, rtol, maxiter, use_jacobian)

    a = _input_float(T, bracket[1])
    b = _input_float(T, bracket[2])
    if !(isfinite(a) && isfinite(b) && a < b)
        error("bracket must satisfy bracket[1] < bracket[2]")
    end

    f(c) = T(eigenvalue(m, n, c; spheroid = spheroid, precision = precision) -
             lambda_target)
    jacobian(c) = jacobian_eigen(
        m, n, c; spheroid, precision, diagnostics = true, adaptive = true)
    return _find_separation_root(f, jacobian, _input_float(T, lambda_target),
        a, b, atol, rtol, maxiter, use_jacobian)
end

function _find_separation_root(
        f, jacobian, lambda_target, a::T, b::T, atol, rtol, maxiter, use_jacobian) where {T}
    fa = f(a)
    fb = f(b)
    if !isfinite(fa) || !isfinite(fb)
        error("non-finite residual at bracket endpoints")
    end

    tol_residual = atol + rtol * max(one(T), abs(_input_float(T, lambda_target)))
    width_tol() = atol + rtol * max(one(T), abs(a), abs(b))

    if abs(fa) <= tol_residual
        return (converged = true, c = a, residual = fa,
            iterations = 0, bracket = (a, b), method = :endpoint)
    end
    if abs(fb) <= tol_residual
        return (converged = true, c = b, residual = fb,
            iterations = 0, bracket = (a, b), method = :endpoint)
    end
    if signbit(fa) == signbit(fb)
        error("bracket endpoints must straddle a root for eigenvalue(m,n,c)-lambda_target")
    end

    method_used = :bisection
    c_best = (a + b) / 2
    f_best = f(c_best)

    for iter in 1:maxiter
        width = b - a
        mid = (a + b) / 2
        fmid = f(mid)

        candidate = mid
        method = :bisection

        if use_jacobian
            j = jacobian(mid)
            d = T(j.derivative)
            md = j.metadata
            if isfinite(d) && abs(d) > sqrt(eps(T)) && md.suggested_action == :accept
                newton = mid - fmid / d
                if a < newton < b && isfinite(newton)
                    candidate = newton
                    method = :newton
                end
            end
        end

        if method == :bisection
            denom = fb - fa
            if isfinite(denom) && abs(denom) > eps(T)
                secant = b - fb * (b - a) / denom
                if a < secant < b && isfinite(secant)
                    candidate = secant
                    method = :secant
                end
            end
        end

        fc = f(candidate)
        if !isfinite(fc)
            candidate = mid
            fc = fmid
            method = :bisection
        end

        c_best = candidate
        f_best = fc
        method_used = method

        if abs(fc) <= tol_residual || width <= width_tol()
            return (
                converged = true,
                c = candidate,
                residual = fc,
                iterations = iter,
                bracket = (a, b),
                method = method
            )
        end

        if signbit(fa) == signbit(fc)
            a = candidate
            fa = fc
        else
            b = candidate
            fb = fc
        end
    end

    return (
        converged = false,
        c = c_best,
        residual = f_best,
        iterations = maxiter,
        bracket = (a, b),
        method = :maxiter
    )
end

"""
    accuracy(m, n, c, arg; target=:radial, spheroid=:prolate,
             precision=:double, kind=1, normalize=false,
             normalization=:standard, diagnostics=false, precision_bits=nothing,
             max_terms=512)

Estimate numerical accuracy for [`smn`](@ref) (`target=:angular`) or
[`rmn`](@ref) (`target=:radial`). Arguments, geometry, precision, kinds,
normalization and coordinate domains follow those functions. Wrap a single
coordinate in a vector, such as `[0.3]`. Angular `normalize=true` applies only
to kind 1 and is ignored for radial calls.

With `precision_bits=p`, estimates compare p-bit results against evaluations at
p+32 and p+64 bits. Both angular kinds and static radial normalization are supported.
Diagnostic errors have p-bit components; `max_terms` bounds the expansions.
The native estimates described below apply when `precision_bits` is omitted.

The default returns one integer per coordinate for function values. Positive
entries estimate decimal digits, `0` means no reliable digits, and `-1` means no
estimate is available. These estimates are heuristic, not rigorous error bounds
or statistical confidence intervals.

For real coordinates, the default uses native first-kind angular and second-kind
radial estimates where available. Angular second-kind, small-parameter
(`abs(c)<=1e-4`), purely imaginary parameter, guarded expansion and endpoint
evaluations return `-1`. Radial static normalization, analytic evaluations and
kinds 1, 3 and 4 also return `-1`. Nonfinite values and invalid native estimates
receive `-1`. Invalid inputs raise the corresponding wave-function errors.

### Optional diagnostics

`diagnostics=true` returns `(; digits, diagnostics)`. The top-level `digits`
retains the default value estimates. Each per-coordinate diagnostic additionally
contains separate `value` and `derivative` records with `digits`,
`absolute_error`, `relative_error` and `status`. Error estimates use `BigFloat`
to preserve small errors when double outputs underflow. At a zero, an absolute
estimate can remain available while relative error is `NaN` and its digit count
is `-1`.

Component statuses are `:estimated`, `:unavailable`, `:refinement_failed`,
`:nonfinite` or `:singularity`. Unavailable errors are `NaN`. A mathematical
singularity is distinguished from numerical overflow. A failed additional
comparison is reported without discarding a successful original evaluation.

Real first-kind angular diagnostics compare higher-precision coefficient
expansions. Real standard radial diagnostics support kinds 1 through 4 using
refined Bessel expansions and, where needed, halved propagation steps. `method`,
`working_precision` (bits) and `terms` identify the comparison. Finite endpoint
limits, real second-kind angular functions and real static radial normalization
retain unavailable component estimates.

Complex-coordinate diagnostics refine arithmetic and halve continuation steps.
They retain their refinement changes, condition numbers and convergence flags,
and add the separate component estimates. Their default digit counts remain
unavailable at zeros, endpoints, nonfinite outputs or unresolved refinement.
Conditioning above 100 receives a `:warning` flag.

Refinement differences, output rounding and conditioning contribute to the
estimates. Agreement can still miss correlated errors. Value estimates do not
establish derivative accuracy, and derivative estimates are likewise not
certified bounds. Additional real-coordinate comparisons run only with
`diagnostics=true` and can cost more than the requested wave evaluation.

```jldoctest
julia> only(accuracy(0, 1, 2.0, [1.5]; kind=2)) > 10
true

julia> a = accuracy(0, 2, 1.0, [0.3]; target=:angular, diagnostics=true);

julia> a.diagnostics[1].derivative.status
:estimated

julia> a.diagnostics[1].derivative.absolute_error < 1e-12
true
```
"""
function accuracy(
        m::Integer, n::Integer, c::Union{Real, Complex}, arg::AbstractVector{<:Real};
        spheroid::Symbol = :prolate, precision::Symbol = :double, kind::Integer = 1,
        target::Symbol = :radial, normalize::Bool = false,
        normalization::Symbol = :standard, diagnostics::Bool = false,
        precision_bits = nothing, max_terms::Integer = 512)
    precision_bits === nothing || return _accuracy_at_precision(
        m, n, c, arg, spheroid, precision, target, kind, normalize, normalization,
        diagnostics, precision_bits, max_terms)
    if diagnostics
        digits = accuracy(
            m, n, c, arg; spheroid, precision, kind, target, normalize, normalization)
        records = _real_accuracy_diagnostics(m, n, c, arg, spheroid, precision, target,
            kind, normalize, normalization)
        return (; digits, diagnostics = records)
    end
    target in (:angular, :radial) || error("target must be :angular or :radial")
    _validate_wave_arguments(m, n, c, arg, spheroid, precision, target; kind, normalization)
    if normalization === :static
        rmn(m, n, c, arg; spheroid, precision, kind, normalization)
        return fill(-1, length(arg))
    end
    if target === :radial && spheroid === :prolate && any(isone, arg)
        rmn(m, n, c, arg; spheroid, precision, kind)
        estimates = fill(-1, length(arg))
        interior = findall(x -> !isone(x), arg)
        !isempty(interior) && (estimates[interior] = accuracy(
            m, n, c, arg[interior]; spheroid, precision, kind, target))
        return estimates
    end
    if target === :angular && (_use_small_parameter_expansion(c) || kind == 2 ||
        _use_angular_expansion(n, c, spheroid) || (c isa Complex && iszero(real(c))))
        smn(m, n, c, arg; spheroid, precision, normalize, kind)
        return fill(-1, length(arg)) # Neither evaluation has a calibrated digit estimator.
    elseif target === :radial && (kind != 2 || _radial_needs_analytic(c, arg, kind))
        rmn(m, n, c, arg; spheroid, precision, kind)
        return fill(-1, length(arg)) # Native naccr does not certify these kinds.
    elseif target === :angular && any(x -> abs(x)==1 || _near_angular_endpoint(x), arg)
        smn(m, n, c, arg; spheroid, precision, normalize)
        estimates=fill(-1, length(arg))
        interior=findall(x -> abs(x)!=1 && !_near_angular_endpoint(x), arg)
        if !isempty(interior)
            estimates[interior]=accuracy(
                m, n, c, arg[interior]; spheroid, precision, target, normalize)
        end
        return estimates # Native endpoint diagnostics do not cover series limits.
    elseif target === :angular && c isa Complex
        # A diagnostic must not accept a continuation path that smn rejects.
        smn(m, n, c, arg; spheroid, precision, normalize)
    end

    if c isa Real
        prefix = spheroid === :prolate ? :psms : :oblate
        if target === :angular
            return _call_real_smn_accuracy(
                prefix, m, n, c, arg; precision = precision, normalize = normalize)
        else
            return _call_real_rmn_accuracy(
                prefix, m, n, c, arg; precision = precision, kind = kind)
        end
    else
        prefix = spheroid === :prolate ? :cprolate : :coblate
        selected_n = _complex_mode_state(prefix, m, n, c, precision).n
        if target === :angular
            return _call_complex_smn_accuracy(
                prefix, m, selected_n, c, arg; precision = precision, normalize = normalize)
        else
            return _call_complex_rmn_accuracy(
                prefix, m, selected_n, c, arg; precision = precision, kind = kind)
        end
    end
end

function jacobian_smn(
        m::Integer, n::Integer, c::Union{Real, Complex}, z::Complex; kwargs...)
    jacobian_smn(m, n, c, [z]; kwargs...)
end
function jacobian_rmn(
        m::Integer, n::Integer, c::Union{Real, Complex}, z::Complex; kwargs...)
    jacobian_rmn(m, n, c, [z]; kwargs...)
end

function jacobian_smn(
        m::Integer, n::Integer, c::Union{Real, Complex}, z::AbstractVector{<:Number};
        spheroid::Symbol = :prolate, precision::Symbol = :double, normalize::Bool = false,
        kind::Integer = 1, h = nothing,
        diagnostics::Bool = false, adaptive::Bool = true,
        rtol::Real = 1e-6, atol::Real = 1e-10, order::Integer = 1,
        precision_bits = nothing, max_terms::Integer = 512)
    if precision_bits !== nothing
        _validate_jacobian_tolerances(rtol, atol)
        return _wave_jacobian_at_precision(m, n, c, z, spheroid, precision, :angular, kind,
            normalize, :standard, precision_bits, max_terms, order, h, diagnostics, adaptive, rtol, atol)
    end
    _complex_coordinate_jacobian(
        m, n, c, z, spheroid, precision, :angular, kind, normalize, :standard,
        h, diagnostics, adaptive, rtol, atol, order)
end

function jacobian_rmn(
        m::Integer, n::Integer, c::Union{Real, Complex}, z::AbstractVector{<:Number};
        spheroid::Symbol = :prolate, precision::Symbol = :double, kind::Integer = 1,
        normalization::Symbol = :standard, h = nothing,
        diagnostics::Bool = false, adaptive::Bool = true,
        rtol::Real = 1e-6, atol::Real = 1e-10, order::Integer = 1,
        precision_bits = nothing, max_terms::Integer = 512)
    if precision_bits !== nothing
        _validate_jacobian_tolerances(rtol, atol)
        return _wave_jacobian_at_precision(m, n, c, z, spheroid, precision, :radial, kind,
            false, normalization, precision_bits, max_terms, order, h, diagnostics, adaptive, rtol, atol)
    end
    _complex_coordinate_jacobian(
        m, n, c, z, spheroid, precision, :radial, kind, false, normalization,
        h, diagnostics, adaptive, rtol, atol, order)
end

function smn(m::Integer, n::Integer, c::Union{Real, Complex}, z::Complex; kwargs...)
    smn(m, n, c, [z]; kwargs...)
end
function rmn(m::Integer, n::Integer, c::Union{Real, Complex}, z::Complex; kwargs...)
    rmn(m, n, c, [z]; kwargs...)
end

function smn(m::Integer, n::Integer, c::Union{Real, Complex}, z::AbstractVector{<:Number};
        spheroid::Symbol = :prolate, precision::Symbol = :double, normalize::Bool = false, kind::Integer = 1,
        scaled::Bool = false, logderivative::Bool = false,
        second_derivative::Bool = false, derivatives::Integer = 1,
        precision_bits = nothing, max_terms::Integer = 512)
    precision_bits === nothing || return _smn_at_precision(m, n, c, z;
        spheroid, precision, precision_bits, max_terms, normalize, kind,
        derivatives, second_derivative, scaled, logderivative)
    _complex_coordinate_wave(m, n, c, z, spheroid, precision, :angular, kind, normalize,
        scaled, logderivative, second_derivative, derivatives, :standard)
end

function rmn(m::Integer, n::Integer, c::Union{Real, Complex}, z::AbstractVector{<:Number};
        spheroid::Symbol = :prolate, precision::Symbol = :double, kind::Integer = 1, normalization::Symbol = :standard,
        scaled::Bool = false, logderivative::Bool = false,
        second_derivative::Bool = false, derivatives::Integer = 1,
        precision_bits = nothing, max_terms::Integer = 512)
    precision_bits === nothing || return _rmn_at_precision(m, n, c, z;
        spheroid, precision, precision_bits, max_terms, kind, normalization,
        derivatives, second_derivative, scaled, logderivative)
    _complex_coordinate_wave(m, n, c, z, spheroid, precision, :radial, kind, false,
        scaled, logderivative, second_derivative, derivatives, normalization)
end

function radial_wronskian(
        m::Integer, n::Integer, c::Union{Real, Complex}, z::Complex; kwargs...)
    radial_wronskian(m, n, c, [z]; kwargs...)
end

function radial_wronskian(
        m::Integer, n::Integer, c::Union{Real, Complex}, z::AbstractVector{<:Number};
        spheroid::Symbol = :prolate, precision::Symbol = :double, form::Symbol = :raw,
        normalization::Symbol = :standard, precision_bits = nothing, max_terms::Integer = 512)
    form in (:raw, :normalized, :error) ||
        throw(ArgumentError("form must be :raw, :normalized or :error"))
    _validate_complex_coordinates(m, n, c, z, spheroid, precision, :radial; normalization)
    precision_bits === nothing || return _radial_wronskian_at_precision(
        m, n, c, z, spheroid, precision, form, normalization, precision_bits, max_terms)
    R = precision===:quad ? BigFloat : Float64
    return _with_swprecision(_coordinate_precision(m, n, c, z)) do
        first = _complex_coordinate_data(
            m, n, c, z, spheroid, precision, :radial, 1, false, normalization)
        second = _complex_coordinate_data(
            m, n, c, z, spheroid, precision, :radial, 2, false, normalization)
        W = [a[1]*b[2]-a[2]*b[1] for (a, b) in zip(first.states, second.states)]
        form===:raw && return Complex{R}.(W)
        factor = Complex{_SWFloat}.(z) .^ 2 .- (spheroid===:prolate ? 1 : -1)
        normalization===:standard && (factor .*= first.plan.c)
        normalized = factor .* W
        form===:normalized ? Complex{R}.(normalized) : R.(abs.(normalized .- 1))
    end
end

function accuracy(
        m::Integer, n::Integer, c::Union{Real, Complex}, z::AbstractVector{<:Number};
        spheroid::Symbol = :prolate, precision::Symbol = :double, target::Symbol = :radial,
        kind::Integer = 1, normalize::Bool = false, normalization::Symbol = :standard,
        diagnostics::Bool = false, precision_bits = nothing, max_terms::Integer = 512)
    target in (:angular, :radial) ||
        throw(ArgumentError("target must be :angular or :radial"))
    precision_bits === nothing || return _accuracy_at_precision(
        m, n, c, z, spheroid, precision, target, kind, normalize, normalization,
        diagnostics, precision_bits, max_terms)
    return _complex_coordinate_accuracy(m, n, c, z, spheroid, precision, target,
        kind, normalize, normalization, diagnostics)
end

include("degree_ranges.jl")
include("precision_waves.jl")
include("precision_radial.jl")
include("precision_derivatives.jl")

function _initialize_backends!(configure_jll = _configure_backends_from_jll!,
        configure_local = _configure_backends_from_local_build!,
        configure_env = _configure_backends_from_env!)
    try
        # Default path for end users: SpheroidalWaves_jll.
        configure_jll()
        # Developer fallback for locally compiled sources.
        configure_local()
        # Overrides for CI/power users.
        configure_env()
    catch e
        @warn "Failed to configure backend libraries during module initialization: $e" maxlog=1
    end
end

__init__() = _initialize_backends!()

@setup_workload begin
    # Use the distributed libraries while building a portable package cache.
    # Runtime initialization still applies local and environment overrides.
    _configure_backends_from_jll!()
    try
        @compile_workload begin
            # Default scalar calls also cover integer endpoint coordinates.
            smn(2, 3, 0.65, 1)
            smn(2, 3, 0.65, 1.0)
            rmn(0, 1, 1.25, 2)
            rmn(0, 1, 1.25, 2.0)
            eigenvalue(0, 1, 1.25)
            for precision in (:double, :quad), spheroid in (:prolate, :oblate)
                # Exercise native, spherical, guarded, and endpoint angular paths.
                smn(2, 3, 0.65, [-1.0, 0.3, 1.0]; spheroid, precision)
                smn(0, 1, 0.0, [0.3]; spheroid, precision)
                smn(0, 0, 2.0, [0.3]; spheroid, precision)
                smn(0, 0:2, 1.25, [0.3]; spheroid, precision)
                rmn(0, 1, 1.25, [2.0]; spheroid, precision, kind = 3)
                rmn(0, 0:2, 1.25, [2.0]; spheroid, precision)
                eigenvalue(0, 1, 1.25; spheroid, precision)
                smn(0, 1, 1.25+0.125im, [0.3]; spheroid, precision)
                rmn(0, 1, 1.25+0.125im, [2.0]; spheroid, precision)
                eigenvalue(0, 1, 1.25+0.125im; spheroid, precision)
            end
        end
    finally
        # Dynamic-library handles and paths belong to this process only.
        for handle in values(_backend_handles)
            Libdl.dlclose(handle)
        end
        empty!(_backend_handles)
        _backend_libraries[:double] = nothing
        _backend_libraries[:quad] = nothing
        _backend_libraries[:mpfr] = nothing
    end
end

end
