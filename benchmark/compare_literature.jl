# Run with julia --project=. -O1 benchmark/compare_literature.jl
# Derived Wronskians use both tabulated radial functions and both derivatives.
using SpheroidalWaves

# Lytle and Deadrick list ten eigenvalues per parity in order of increasing real part.
const spectra = Dict()
function ordered_eigenvalue(m, n, c)
    first = m + mod(n - m, 2)
    spectrum = get!(spectra, (m, first, c)) do
        values = [only(eigenvalue_sweep(m, j, [c]; precision = :quad, branch_lock = false).lambda)
                  for j in first:2:first+18]
        sort(values; by = real)
    end
    return spectrum[(n - first) ÷ 2 + 1]
end

# Stratton et al., pp. 56–57. The angular coefficients sum to one after weighting.
function stratton_coefficient(m, n, c, k, radial, opts)
    d = dmn(m, n, c; opts..., derivatives = false)
    weight(j) = prod(big(j + i) for i in 1:2m; init = big(1))
    total = sum(a * weight(l - m) for (a, l) in zip(d.coefficients, d.degrees))
    a = d.coefficients[findfirst(==(m + k), d.degrees)] / total
    return radial ? (-1)^((n - m - k) ÷ 2) * weight(k) * a : weight(n - m) * a
end

function tabulated(q, convention, spheroid, m, n, c, x; precision_bits = nothing)
    opts = if precision_bits !== nothing
        (; spheroid, precision_bits)
    elseif (c isa Complex && convention == "default") || startswith(q, "fourier")
        (; spheroid, precision = :double)
    else
        (; spheroid, precision = :quad)
    end
    if q == "eigenvalue"
        convention == "real_order" && return ordered_eigenvalue(m, n, c)
        value = eigenvalue(m, n, c; opts...)
        if convention == "Stratton"
            shift = (2n * (n + 1) - 2m^2 - 1) // ((2n - 1) * (2n + 3))
            return (value - n * (n + 1)) / (spheroid == :prolate ? c^2 : -c^2) - shift
        end
        convention == "offset" && return value - m * (m + 1)
        if convention == "scaled_offset"
            return (value - m * (m + 1)) / (spheroid == :prolate ? c : c^2)
        end
        return convention == "Wolfram" ? value - (spheroid == :prolate ? c^2 : -c^2) : value
    end
    if startswith(q, "fourier")
        lambda = eigenvalue(m, n, c; opts..., operator = :fourier)
        q == "fourier_magnitude" && return abs(lambda)
        return lambda * only(smn(m, n, c, x; opts..., normalize = true).value)
    end
    q == "concentration" && return eigenvalue(m, n, c; opts..., operator = :concentration)
    q == "joining" && convention == "default" && return kmn(m, n, c; opts...)
    q == "normalization" && return amn(m, n, c; opts...)
    q == "wronskian" && return only(radial_wronskian(m, n, c, x; opts...))
    if q == "coefficient" && startswith(convention, "Stratton")
        return stratton_coefficient(m, n, c, Int(x), convention == "StrattonRadial", opts)
    end

    scale = convention == "VanBuren" ? (-1)^(n ÷ 2) : 1
    if convention == "full_line"
        scale = sqrt(eigenvalue(m, n, c; opts..., operator = :concentration))
    end
    if convention == "Flammer"
        # Match the phase-free Legendre value or slope at the origin.
        anchor(s) = only(iseven(n - m) ? s.value : s.derivative)
        scale = (-1)^m * anchor(smn(m, n, 0, 0; opts...)) /
                anchor(smn(m, n, c, 0; opts..., normalize = true))
        q == "joining" && return (-1)^m * scale / kmn(m, n, c; opts..., normalize = true)
        q == "angular_norm" && return scale^2
        if q == "coefficient"
            d = dmn(m, n, c; opts..., normalize = true, derivatives = false)
            return (-1)^m * scale * d.coefficients[findfirst(==(m+x), d.degrees)]
        end
    end
    if startswith(q, "angular")
        wave = smn(m, n, c, x; opts..., kind = startswith(q, "angular2") ? 2 : 1,
            normalize = convention in ("unit", "full_line", "Flammer"))
    elseif startswith(q, "radial")
        wave = rmn(m, n, c, x; opts..., kind = startswith(q, "radial2") ? 2 : 1)
        if convention == "Miles"
            scale = q == "radial1" ? (x - 1)^(-m // 2) : -(x - 1)^(m // 2)
        end
    else
        error("Unknown quantity $q")
    end
    return scale * only(endswith(q, "_derivative") ? wave.derivative : wave.value)
end

function number(s)
    s == "." && return nothing
    startswith(s, "1/") && return inv(parse(BigFloat, s[3:end]))
    startswith(s, "sqrt(") && return sqrt(parse(BigFloat, s[6:end-1]))
    startswith(s, "cosd(") && return cospi(parse(BigFloat, s[6:end-1]) / 180)
    return parse(endswith(s, "im") ? Complex{BigFloat} : BigFloat, s)
end

function compare(file)
    path = joinpath(@__DIR__, replace(basename(file), "literature_" => "comparison_"))
    lines = eachline(file)
    errors = 0
    open(path, "w") do io
        write(io, first(lines), "\tjulia_real\tjulia_imag\tmax_component_error\tstatus\tmessage\n")
        for line in lines
            source, _, _, q, convention, geometry, m, n, c, x, re, im, atol = split(line, '\t')
            expected = complex(number(re), number(im))
            if startswith(q, "fourier") && number(c) > 500
                write(io, line, "\t\t\t\treference_only\tBandwidth exceeds 500\n")
                continue
            end
            try
                y = tabulated(q, convention, Symbol(geometry), parse(Int, m), parse(Int, n),
                    number(c), number(x); precision_bits = source == "Kirby2006" ? 256 : nothing)
                delta = max(abs(real(y - expected)), abs(imag(y - expected)))
                status = delta <= number(atol) ? "match" : "difference"
                write(io, join((line, real(y), imag(y), delta, status, ""), '\t'), "\n")
            catch err
                err isa InterruptException && rethrow()
                errors += 1
                write(io, line, "\t\t\t\terror\t", replace(sprint(showerror, err), r"\s+" => " "), "\n")
            end
        end
    end
    iszero(errors) || @warn "Evaluation errors" path errors
end

data = joinpath(@__DIR__, "data")
isdir(data) || error("Extract benchmark-data.zip into benchmark/ first.")
for file in readdir(data; join = true)
    occursin(r"^literature_.*\.tsv$", basename(file)) && compare(file)
end
