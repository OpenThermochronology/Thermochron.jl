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

# The landing page is a copy of the README, made here so that the two do not differ: its links to the documentation of a type are cross-references, those to the
# pages of the inversion in the browser (where they were built) and to the files of the repository are relative to the documentation and to GitHub, and its math is that of Documenter.
function landing_page()
    readme = read(joinpath(@__DIR__, "..", "README.md"), String)
    site = "https://openthermochronology.github.io/Thermochron.jl/dev/"
    repo = "https://github.com/OpenThermochronology/Thermochron.jl/tree/main/"
    readme = replace(readme, Regex("\\]\\(" * site * "#(Thermochron\\.[A-Za-z0-9_!]+)\\)") => s"](@ref \1)")
    isempty(web_missing) && (readme = replace(readme, site * "inversion/" => "inversion/")) # (the pages are not here in a build without them, and the link stays that of the website)
    readme = replace(readme, r"\]\((?!https?:|@ref|#|inversion/|osf_io)([^)]+)\)" => SubstitutionString("](" * repo * "\\1)"))
    # (`$x$` is ``x`` for Documenter, outside of code blocks)
    parts = split(readme, "```")
    for i in 1:2:length(parts)
        parts[i] = replace(parts[i], r"\$([^$\n]+)\$" => s"``\1``")
    end
    cp(joinpath(@__DIR__, "..", "osf_io_WQ2U5.svg"), joinpath(@__DIR__, "src", "osf_io_WQ2U5.svg"); force=true)
    write(joinpath(@__DIR__, "src", "index.md"), "```@meta\nCurrentModule = Thermochron\n```\n\n", join(parts, "```"))
end
landing_page()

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
        (isempty(web_missing) ? ["Inversion in the browser" => "browser.md"] : [])...,
        "API Reference" => "api.md",
    ],
    pagesonly=true,
)

deploydocs(;
    repo="github.com/OpenThermochronology/Thermochron.jl",
    devbranch = "main",
    # (one commit on `gh-pages`: the WebAssembly of the inversion page is several MB, and each deploy would otherwise keep a copy of it in the history)
    forcepush = true,
)
