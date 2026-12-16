using Documenter
using SpheroidalWaves

# The precision_bits examples need the MPFR backend, first shipped in SpheroidalWaves_jll 0.7.
SpheroidalWaves.backend_library(; precision=:mpfr) === nothing &&
    error("The documentation examples need the MPFR backend from SpheroidalWaves_jll 0.7 or later.")

DocMeta.setdocmeta!(SpheroidalWaves, :DocTestSetup, :(using SpheroidalWaves); recursive=true)

makedocs(
    sitename = "SpheroidalWaves.jl",
    modules = [SpheroidalWaves],
    checkdocs = :exports,
    authors = "SpheroidalWaves contributors",
    remotes = nothing,
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true",
        repolink = nothing,
        edit_link = nothing,
        assets = ["assets/branding.css"]
    ),
    pages = [
        "Home" => "index.md",
        "API" => "api.md",
        "Math and Usage" => "math-and-usage.md",
        "Mathematical Tools" => "mathematical-tools.md",
        "Validation" => "validation.md"
    ]
)

deploydocs(
    repo = "github.com/brandynlucca/SpheroidalWaves.jl.git",
    devbranch = "main"
)
