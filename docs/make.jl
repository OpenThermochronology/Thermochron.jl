using Thermochron
using Documenter

DocMeta.setdocmeta!(Thermochron, :DocTestSetup, :(using Thermochron); recursive=true)

# The inversion page is built by `web/build.jl` (which needs Julia 1.14) into `src/inversion`. Without it there is no link to it, which is
# what a local build of the docs does: but on CI a missing page is a failed build, not one that is quietly left out of the website.
const WEB_FILES = [joinpath("inversion", f) for f in ("constkinetics.html", "varkinetics.html", "build/thermochron.wasm")]
web_missing = filter(f -> !isfile(joinpath(@__DIR__, "src", f)), WEB_FILES)
if get(ENV, "CI", "false") == "true" && !isempty(web_missing)
    error("the inversion page was not built: missing ", join(web_missing, ", "), " in docs/src (see docs/web/build.jl)")
end

makedocs(;
    modules=[Thermochron],
    authors="C. Brenhin Keller",
    repo="https://github.com/OpenThermochronology/Thermochron.jl/blob/{commit}{path}#{line}",
    sitename="Thermochron.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://openthermochronology.github.io/Thermochron.jl/",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        # (the page that this links to is built by `web/build.jl`: without it there is no link)
        (isempty(web_missing) ? ["Inversion in the browser" => "web.md"] : [])...,
    ],
    pagesonly=true,
)

deploydocs(;
    repo="github.com/OpenThermochronology/Thermochron.jl",
    devbranch = "main",
    # (one commit on `gh-pages`: the WebAssembly of the inversion page is several MB, and each deploy would otherwise keep a copy of it in the history)
    forcepush = true,
)
