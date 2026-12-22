# Why Julia for EEG Research?

Most EEG analysis today happens in MATLAB (EEGLAB, FieldTrip, ERPLAB) or Python (MNE-Python). Those are mature packages with years of development, large user communities, and broader feature sets than EegFun.jl. Each ecosystem has clear strengths, and researchers should pick the tool that best fits their work. This page outlines why EegFun.jl is written in Julia and where the trade-offs lie.

## Strengths

### Open-source language and libraries

Julia and its package ecosystem are open source. MATLAB toolboxes such as EEGLAB, FieldTrip, and ERPLAB are open source, but still require a commercial MATLAB license. GNU Octave offers a free alternative, though toolbox compatibility, performance, and graphics support can differ.

### Single language from scripts to numerics

Scientific software often splits into a high-level scripting language backed by C, C++, or Fortran kernels (R with Rcpp, Python with NumPy/SciPy/Cython, MATLAB with MEX files). Julia compiles user-level code directly to native machine code, so EegFun.jl has no hidden C or Fortran layer: the analysis code you read is the code that runs.

### Native speed for numerical loops

Julia's JIT compiler specializes functions to the argument types you pass. Numerically intensive EEG operations (filtering, time-frequency decomposition, permutation testing, mass-univariate mixed models) run at C/Fortran speed without writing vectorization workarounds or compiled extensions.

### Multiple dispatch

Functions extend naturally across data types via multiple dispatch. In EegFun.jl, the same `lowpass_filter!` function works on continuous data, epoched data, and ERP averages without separate function names.

### Built-in package manager and reproducibility

Every Julia project records exact dependency versions in `Manifest.toml`. Collaborators can reproduce an environment with `Pkg.instantiate()`, without managing separate conda environments or containers.

## Trade-offs

### Time to first execution (TTFX)

Julia compiles each method the first time it is called in a session, so the first call takes noticeably longer than subsequent calls. Python users familiar with Numba will recognize this pattern, except in Julia it applies to all code rather than decorated functions. Compilation latency has improved substantially in recent releases (1.9+ package images through 1.13), though it remains more noticeable than starting a Python or R script. Most users keep a single Julia REPL session open while working.

### Smaller EEG ecosystem

Julia's EEG ecosystem is young compared to MATLAB and Python. Packages like EEGLAB (2004), FieldTrip (2011), and MNE-Python (2014) have over a decade of development, large communities, and specialized methods that EegFun.jl does not yet cover.

### Maturing IDE tooling

Editor support, debugging, and profiling tools exist (VS Code with the Julia extension works well), but they are less mature than the MATLAB IDE or established Python toolchains (PyCharm, Jupyter). The debugger, in particular, can be slow on large codebases.

### Package load time

Packages with many dependencies take time to load (`using EegFun` is not instant). The first `using EegFun` after installation is slowest because Julia precompiles the package and its dependencies (a one-time cost). Subsequent sessions load much faster, though still slower than `import mne` in Python.

> [!TIP]
> If you are coming from MATLAB or Python, the [MATLAB–Python–Julia cheat sheet](https://cheatsheets.quantecon.org/) is a helpful reference for translating idioms.
