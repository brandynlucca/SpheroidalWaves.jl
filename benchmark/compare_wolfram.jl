# Run with julia --project=. benchmark/compare_wolfram.jl
using SpheroidalWaves

function evaluate(name, geometry, m, n, c, x)
    opts = (; spheroid = Symbol(geometry), precision = :quad)
    name == "Eigenvalue" && return eigenvalue(m, n, c; opts...)
    wave = startswith(name, "S") ? rmn : smn
    kind = startswith(name, "QS") || startswith(name, "S2") ? 2 : 1
    result = wave(m, n, c, parse(BigFloat, x); kind, opts...)
    return only(endswith(name, "Prime") ? result.derivative : result.value)
end

source = joinpath(@__DIR__, "data", "wolfram.tsv")
isfile(source) || error("Extract benchmark-data.zip into benchmark/ first.")
output = joinpath(@__DIR__, "comparison_wolfram.tsv")
open(source) do input
    open(output, "w") do io
        write(io, readline(input), "\tjulia_real\tjulia_imag\tmax_component_error\tstatus\n")
        for line in eachline(input)
            name, geometry, m, n, c, x, re, im, atol, command = split(line, '\t')
            parameter = parse(endswith(c, "im") ? Complex{BigFloat} : BigFloat, c)
            y = evaluate(name, geometry, parse(Int, m), parse(Int, n), parameter, x)
            delta = max(abs(real(y) - parse(BigFloat, re)), abs(imag(y) - parse(BigFloat, im)))
            status = delta <= parse(BigFloat, atol) ? "match" : "difference"
            write(io, join((line, real(y), imag(y), delta, status), '\t'), "\n")
        end
    end
end
