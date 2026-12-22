# Getting Started with EegFun.jl

## Installing Julia

EegFun.jl requires [Julia](https://julialang.org/) 1.13.

The recommended way to install and manage Julia versions is with **[juliaup](https://github.com/JuliaLang/juliaup)**.
Alternatively, download an installer directly from the [Julia Downloads page](https://julialang.org/downloads/).

## The Julia REPL

Julia is an interactive language built around a Read-Eval-Print Loop (REPL). The REPL provides different modes accessed by special keys:

| Key | Mode | Purpose |
| --- | --- | --- |
| (default) | Julia mode | Execute Julia code |
| `]` | Package mode | Install and manage packages |
| `?` | Help mode | Access inline documentation |
| `;` | Shell mode | Run shell commands |

Press `Backspace` to return to Julia mode from any other mode.

## IDE Workflows

Most users pair the REPL with an editor that adds syntax highlighting and lets you send code directly to a live Julia REPL session.
See [**IDE Workflows**](ide-workflows.md) for a comparison of VS Code/VSCodium, Positron, JetBrains, and the Neovim + Iron.nvim terminal workflow.

## Installing EegFun

You can install EegFun.jl through the standard Julia package manager.

### Standard Installation

From the Julia REPL, enter Pkg mode by pressing `]` and run:

```julia
add EegFun
```

Or using `Pkg` in the code:

```julia
using Pkg
Pkg.add("EegFun")
```

**Note for plotting:** `EegFun.jl` uses [Makie.jl](https://docs.makie.org/) for visualizations. To display plots or use the interactive GUIs, you must also install a Makie backend of your choice:
*   `add GLMakie` (Recommended for interactive GUIs and the Data Browser)
*   `add CairoMakie` (Recommended for static vector/raster figures or headless servers)

### Development Version (via GitHub)

To install the latest development version directly from GitHub:

```julia
using Pkg
Pkg.add(url="https://github.com/igmmgi/EegFun.jl")
```

Then load the package in any Julia REPL session:

```julia
using EegFun
```

## First Steps

All EegFun functions are called with the `EegFun.` prefix. The fastest way to get started is to use our built-in tutorial datasets:

```julia
using EegFun
using GLMakie # Required for interactive plotting

# 1. Automatically download the tutorial datasets
data_dir = EegFun.download_eegfun_datasets()
file_path = joinpath(data_dir, "example1.bdf")

# 2. Load the raw recording
dat = EegFun.read_raw_data(file_path)

# 3. Attach an electrode layout
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)
dat = EegFun.create_eegfun_data(dat, layout)

# 4. Browse the raw data interactively
EegFun.plot_databrowser(dat)
```

> [!NOTE]
> To load your own data, replace `file_path` with the path to your file on disk (e.g., `EegFun.read_raw_data("C:/EEG/participant1.bdf")`).

> [!TIP]
> Functions ending with `!` (e.g. `highpass_filter!`) mutate their input in-place. Functions without `!` return a new copy. Functions starting with `_` are internal helpers and not part of the public API.

## Design Approach

EegFun.jl is designed to be usable without extensive programming experience. While it includes interactive GUIs for data browsing and inspection, it is not a point-and-click application; the core workflow is script-based so analyses stay reproducible.

The package mixes high-level batch pipelines (from raw files to cleaned ERPs) with lower-level functions for custom steps. Most day-to-day analyses consist of calling EegFun functions in the Julia REPL or chaining them in short, readable scripts.

## Supported Data Formats

| Format | Extension(s) | Notes |
| --- | --- | --- |
| BioSemi | `.bdf` | via [BiosemiDataFormat.jl](https://github.com/igmmgi/BiosemiDataFormat.jl) |
| BrainVision | `.vhdr` / `.eeg` / `.vmrk` | via [BrainVisionDataFormat.jl](https://github.com/igmmgi/BrainVisionDataFormat.jl) |
| European Data Format | `.edf` | EDF / EDF+ via `EuropeanDataFormat.jl` |
| Neuromag / MNE | `.fif` | Raw, Epochs, and Evoked via `FunctionalImageFormat.jl` |
| Lab Streaming Layer | `.xdf` / `.xdf.gz` | via `ExtensibleDataFormat.jl` |
| EEGLAB | `.set` / `.fdt` | Continuous, epoched, and ICA metadata |
| FieldTrip | `.mat` | Continuous, epoched, and timelocked ERPs |
| BIDS | directory | `EegFun.read_bids` and `EegFun.export_bids` |

> [!NOTE]
> Additional file format support is planned for future releases. The format-specific packages are automatically installed as dependencies of EegFun.jl.

## Next Steps and Resources

| Resource | Link |
| --- | --- |
| EegFun.jl GitHub | [github.com/igmmgi/EegFun.jl](https://github.com/igmmgi/EegFun.jl) |
| Manual Preprocessing tutorial | [Manual Preprocessing](manual-preprocessing.md) |
| All how-to guides | [How-to Guides](../tutorials/workflows/preprocessing_workflow.md) |
| Julia learning resources | [julialang.org/learning](https://julialang.org/learning/) |
| Julia cheat sheet | [cheatsheet.juliadocs.org](https://cheatsheet.juliadocs.org/) |
| MATLAB–Python–Julia cheat sheet | [cheatsheets.quantecon.org](https://cheatsheets.quantecon.org/) |
| Makie.jl (plotting) | [docs.makie.org](https://docs.makie.org/) |
| DataFrames.jl | [dataframes.juliadata.org](https://dataframes.juliadata.org/) |
