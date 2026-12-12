# Thermochron.jl

[![DOI](osf_io_WQ2U5.svg)](https://doi.org/10.17605/OSF.IO/WQ2U5)
[![Dev][docs-dev-img]][docs-dev-url]
[![CI][ci-img]][ci-url]
[![CI (Julia nightly)][ci-nightly-img]][ci-nightly-url]
[![codecov.io][codecov-img]][codecov-url]

Open-source time-Temperature inversion of thermochronometric data. 

**New:** an experimental [in-browser version of the inversion](https://openthermochronology.github.io/Thermochron.jl/dev/inversion/varkinetics.html) (no installation required) that runs entirely on your own machine, via compilation of this package to WebAssembly with [StaticRuntime.jl](https://github.com/brenhinkeller/StaticRuntime.jl). See [Usage](#usage) below.

Implements a transdimensional Bayesian Markov chain Monte Carlo (MCMC) time-Temperature inversion with optional Simulated Annealing (e.g., [1](https://en.wikipedia.org/wiki/Simulated_annealing), [2](https://doi.org/10.1007/978-94-015-7744-1_2)) and kinetic uncertainty propagation/inversion.

Currently, this package supports the inversion of mineral helium and argon ages using a spherical Crank-Nicolson forward diffusion model following the equations of [Gallagher 1995](https://doi.org/10.1016/0012-821X(95)00197-K) and [Ketcham 2005](https://doi.org/10.2138/rmg.2005.58.11) along with the damage and annealing model of [Guenthner et al. 2013](https://doi.org/10.2475/03.2013.01) for zircon U-Th/He (ZRDAAM), the damage and annealing model of [Flowers et al. 2009](https://doi.org/10.1016/j.gca.2009.01.015) for apatite U-Th/He (RDAAM), or any constant user-specified $D_0$ and $E_a$ for any other generic He or Ar chronometer. The K-feldspar multi-diffusion domain (MDD) method of [Lovera et al. 1989](https://doi.org/10.1029/JB094iB12p17917) is also included. 

Apatite fission track age and fission track length data are supported with the annealing models of [Ketcham et al. 1999](https://doi.org/10.2138/am-1999-0903) and [Ketcham et al. 2007](https://doi.org/10.2138/am.2007.2281), while zircon fission track data are supported with the annealing model of [Yamada et al. 2007](https://doi.org/10.1016/j.chemgeo.2006.09.002) and the simultaneous-fit fanning curvilinear ZFT annealing model from [Guenthner et al. 2013](https://doi.org/10.2475/03.2013.01), discussed further by [Ketcham 2019](https://doi.org/10.1007/978-3-319-89421-8_3) (sec. 3.8, pgs. 65-67). Monazite fission track is also included with the re-fit annealing model of [Jones et al. 2021](https://doi.org/10.5194/gchron-3-89-2021). 

Supported chronometers include:

Diffusion-based chronometers
| Chronometer                  | Mineral  | System         | Geometry   | Diffusion and/or annealing model(s)   |
| :---                         | :---     | :---           | :---       | :---                                  |
| [`ZirconHe`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ZirconHe) | zircon | helium | spherical  | [`ZRDAAM`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ZRDAAM) |
| [`ApatiteHe`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ApatiteHe) | apatite  | helium  | spherical | [`RDAAM`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.RDAAM) |
| [`SphericalHe`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.SphericalHe) | any | helium | spherical | [`Diffusivity`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Diffusivity) (user-specified D₀, Eₐ) |
| [`PlanarHe`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.PlanarHe) | any | helium | slab | [`Diffusivity`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Diffusivity) (user-specified D₀, Eₐ) |
| [`SphericalAr`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.SphericalAr) | any | argon | spherical | [`Diffusivity`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Diffusivity) (user-specified D₀, Eₐ) |
| [`PlanarAr`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.PlanarAr) | any | argon | slab | [`Diffusivity`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Diffusivity) (user-specified D₀, Eₐ) |
| [`SingleDomain{<:Chronometer}`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.SingleDomain) | any | as wrapped | as wrapped | [`SDiffusivity`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.SDiffusivity) |
| [`MultipleDomain{<:Chronometer}`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.MultipleDomain) | any | as wrapped | as wrapped| [`MDiffusivity`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.MDiffusivity), [`MSDiffusivity`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.MSDiffusivity) |

Of these, 
the last two types can be used to wrap any of the previous diffusive (He or Ar) 
chronometer types for the purpose of modelling step heating data, 
particularly including 4He/3He and 40Ar/39Ar degassing curves.

Non-diffusive chronometers:
| Chronometer                  | Mineral  | System            | Annealing model(s)                  |
| :---                         | :---     | :---              | :---                                |
| [`ZirconFT`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ZirconFT) | zircon | fission track age | [`Yamada2007PC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Yamada2007PC),[`Guenthner2013FC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Guenthner2013FC) |
| [`MonaziteFT`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.MonaziteFT) | monazite | fission track age | [`Jones2021FA`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Jones2021FA) |
| [`ApatiteFT`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ApatiteFT) | apatite  | fission track age | [`Ketcham1999FC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Ketcham1999FC) [`Ketcham2007FC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Ketcham2007FC) |
| [`ZirconTrackLength`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ZirconTrackLength) | zircon | track length | [`Yamada2007PC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Yamada2007PC), [`Guenthner2013FC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Guenthner2013FC) |
| [`MonaziteTrackLength`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.MonaziteTrackLength)  | monazite | track length | [`Jones2021FA`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Jones2021FA) |
| [`ApatiteTrackLength`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ApatiteTrackLength)  | apatite | track length | [`Ketcham1999FC(:unoriented)`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Ketcham1999FC) |
| [`ApatiteTrackLengthOriented`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.ApatiteTrackLengthOriented) | apatite  | track length | [`Ketcham1999FC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Ketcham1999FC), [`Ketcham2007FC`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.Ketcham2007FC) |
| [`VitriniteRo`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.VitriniteRo) | vitrinite  | vitrinite reflectance | [`NielsenBasinRo`](https://openthermochronology.github.io/Thermochron.jl/dev/#Thermochron.NielsenBasinRo) |

Inversions may include any combination of chronometers.

Additional systems and models are expected to be added in future releases.

## Installation
Thermochron.jl is written in the open-source programming language Julia, for which installation instructions are available at [julialang.org/install](https://julialang.org/install/).
As a registered Julia package, Thermochron.jl can by installed by typing
```julia
] add Thermochron
```
at the Julia REPL (where `]` enters `Pkg` (package manager) mode, backspace to exit), or alternatively
```julia
using Pkg
Pkg.add("Thermochron")
```

After installation, you can check that everything is working properly by running the [unit test suite](test) (again from `Pkg` mode)
```
test Thermochron
```

## Usage
### In the browser
For a quick inversion without installing anything, you can use the [web interface](https://openthermochronology.github.io/Thermochron.jl/dev/inversion/varkinetics.html), which inverts for the diffusion and annealing kinetics along with the time-Temperature history, or its [constant-kinetics variant](https://openthermochronology.github.io/Thermochron.jl/dev/inversion/constkinetics.html), which holds all kinetics fixed. Paste or upload a CSV file with the same columns as the [example data](examples/exampledata) (e.g. [manitoba.csv](examples/exampledata/manitoba.csv)), draw any constraint boxes, and run; the resulting figure can be downloaded as an SVG or PNG. Everything is calculated directly in your own browser, using Julia code compiled to [WebAssembly](https://en.wikipedia.org/wiki/WebAssembly), rather than on a server; you should not even need an internet connection once the page has loaded. This version supports a subset of the chronometers above (zircon and apatite He, generic He and Ar in a sphere or slab, and apatite, zircon and monazite fission track), and is slightly slower  but otherwise identical to the native Julia inversion.

### In Julia
Usage is via a [tTinversion.jl](examples/tTinversion.jl) script, an example of which may be donwloaded from the [examples](examples) folder, along with any relevant data files. 

This script may be run either from the command line (e.g., `julia ./tTinversion.jl`) or interactively via your favorite Julia-connected editor or IDE (e.g., [vscode/vscodium](https://github.com/julia-vscode/julia-vscode#installing-juliavs-codevs-code-julia-extension)). A Manifest.toml is also provided in the examples folder, which you may optionally `Pkg.instantiate` to ensure you have the same versions of all relevant packages that the example was built for.

Several example input data files are also provided in the [examples](examples) folder, including [generic.csv](examples/generic.csv), which illustrates the full range of possible chronometers.

## Citation
Thermochron.jl may be cited as:
> Keller, C.B., McDannell, K.T., Guenthner, W.R., and Shuster, D.L. (2022). *Thermochron.jl: Open-source time-Temperature inversion of thermochronometric data.* [10.17605/osf.io/wq2U5](https://doi.org/10.17605/osf.io/wq2U5)

## Acknowledgments
The development of Thermochron.jl has been supported in part by National Science Foundation under grant EAR-2044800.

[docs-stable-img]: https://img.shields.io/badge/docs-stable-blue.svg
[docs-stable-url]: https://OpenThermochronology.github.io/Thermochron.jl/stable/
[docs-dev-img]: https://img.shields.io/badge/docs-dev-blue.svg
[docs-dev-url]: https://OpenThermochronology.github.io/Thermochron.jl/dev/
[ci-img]: https://github.com/OpenThermochronology/Thermochron.jl/actions/workflows/CI.yml/badge.svg?branch=main
[ci-url]: https://github.com/OpenThermochronology/Thermochron.jl/actions/workflows/CI.yml
[ci-nightly-img]: https://github.com/OpenThermochronology/Thermochron.jl/workflows/CI%20(Julia%20nightly)/badge.svg
[ci-nightly-url]: https://github.com/OpenThermochronology/Thermochron.jl/actions/workflows/CI-julia-nightly.yml
[codecov-img]: https://codecov.io/gh/OpenThermochronology/Thermochron.jl/branch/main/graph/badge.svg
[codecov-url]: http://codecov.io/github/OpenThermochronology/Thermochron.jl?branch=main
