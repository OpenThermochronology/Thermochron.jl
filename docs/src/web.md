# Inversion in the browser

Experimental: [MCMC inversion in the browser](inversion/varkinetics.html), via [StaticRuntime.jl](https://github.com/brenhinkeller/StaticRuntime.jl) compilation of Thermochron.jl to WebAssembly. The default above jointly inverts for the time-Temperature profile along with the diffusion and annealing kinetics; alternatively the [constkinetics](inversion/constkinetics.html) version holds all diffusion and annealing kinetics constant.

The current version supports zircon and apatite (U-Th)/He, generic spherical or planar He and Ar (with the diffusion kinetics given), and apatite, monazite, and zircon fission track analyses.
For all other analyses (and for faster inversions), see the native Julia version in `examples/tTinversion.jl`

The default example run is 50,000 burn-in and 50,000 collection steps, which takes minutes; a real inversion needs more than 500,000 of each.