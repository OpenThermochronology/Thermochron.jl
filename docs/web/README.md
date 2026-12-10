# Time-temperature inversion in a web browser

Two pages that invert thermochronometric data for their thermal history, with Thermochron.jl compiled to
WebAssembly by [StaticRuntime.jl](https://github.com/brenhinkeller/StaticRuntime.jl). 
Everything runs in the browser of whoever opens the page, which shows the t-T paths while the Markov chain runs.

* `varkinetics.html` is the recommended inversion type; this inverts for the diffusion and annealing kinetics as well as the t-T path (i.e., `Thermochron.MCMC_varkinetics`)
* `constkinetics.html` keeps the kinetics constant (i.e., `ThermochronMCMC`): it is quicker, and shows the thermal history for the default kinetics.

Either approach currently supports zircon and apatite helium and fission track chronometers, as well as generic spherical helium and monazite fission track.

Each inversion model has its own WebAssembly library (`build/thermochron-varkinetics.wasm` and `build/thermochron.wasm`) and worker (`build/*.worker.mjs`, which `compile_shlib` writes: nothing is written by hand), and they share the rest (`page.js`, which reads the data and draws what the calculation sends).

## Building and running

Requires Julia 1.14, for StaticRuntime.jl. StaticRuntime is currently taken from its `main` branch (see `Project.toml`). 

These pages hould be build atutomatically in CI and linked to docs. 
However, if you wish to compile and test locally:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. build.jl          # writes build/thermochron.wasm and build/thermochron-varkinetics.wasm, and the JavaScript that loads them
python3 -m http.server              # a page of modules is not read from a file
```

Then open <http://localhost:8000/varkinetics.html> (or <http://localhost:8000/constkinetics.html>). 
The browser must support 64-bit WebAssembly (a recent Firefox or Chrome should work).
Appending `?run` after the address the page runs the example by itself, and (e.g.) `?example=manitoba.csv` specifies an existing example file.

CI should build the inversion pages into `docs/src/inversion` before Documenter runs.
To do the same by hand, from the top folder of the package:

```sh
julia --project=docs/web docs/web/build.jl docs/src/inversion
```

## What is where

* `build.jl`: the calculations (`invert`, and `invert_varkinetics`, which also sends the posteriors of the kinetic parameters), in Julia, and their compilation
* `build/thermochron.worker.mjs` and `build/thermochron-varkinetics.worker.mjs` (made by `build.jl`, with the library): run the functions in a Web Worker, so that the page does not freeze, and can stop it. The page calls them as `await julia.invert(...)`, and the functions that `build.jl` declares with `@jsimport` are the handlers that it gives `new Julia(...)`
* `constkinetics.html`, `varkinetics.html` and `page.js`: the pages, and what they have in common: they read the table of grains and draw what the calculation sends: the paths (with the median and the 95% interval of the temperature at each age, which can be
  downloaded as a table), the log likelihood, the model values, and plots of how the model ages compare with the observed ones, and with the eU of the He ages
* `minnesota.csv` and `manitoba.csv`: the example data of Thermochron, from `../../examples/exampledata` (Guenthner et al., 2013; McDannell & Keller, 2022). They are copied here by `build.jl` (and are not kept in git), and are what the example list of the pages loads

The live plot is made with `LivePlot`, which counts the t-T paths in Julia and calls a function to draw each image:
here one that sends it to the page, and in `liveplot()` one that draws with Plots.

## Limits

Currently supports only: (U-Th)/He zircon (ZRDAAM) and apatites(RDAAM); He ages of any other mineral in a sphere; fission track ages and lengths of apatite, zircon, and monazite. Performance may lag that of native Julia thermochron.jl

Data input format should match that of Thermochron.jl itself.