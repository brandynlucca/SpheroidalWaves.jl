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
    pagesonly = true,
    doctest = true,
    warnonly = false,
    authors = "SpheroidalWaves contributors",
    remotes = nothing,
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", "false") == "true",
        edit_link = nothing,
        assets = ["assets/branding.css"],
        sidebar_sitename = false,
        footer = "Powered by [Documenter.jl](https://github.com/JuliaDocs/Documenter.jl). " *
                 "[Logo attribution and license]("*
                 "https://github.com/brandynlucca/SpheroidalWaves.jl/blob/main/" *
                 "docs/src/assets/LICENSE).",
        repolink = "https://github.com/brandynlucca/SpheroidalWaves.jl"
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
