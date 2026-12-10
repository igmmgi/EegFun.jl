# EegFun.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://igmmgi.github.io/EegFun.jl/dev/)
[![CI](https://github.com/igmmgi/EegFun.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/igmmgi/EegFun.jl/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/igmmgi/EegFun.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/igmmgi/EegFun.jl)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
![Julia 1.13+](https://img.shields.io/badge/julia-v1.13+-blue.svg)
![Status: Beta](https://img.shields.io/badge/Status-Beta-blue.svg)

<img src="images/readme/EegFunLogo.png" alt="EegFun Logo" width="150"/>

A Julia package for EEG/ERP data analysis, visualization, and psychophysiology teaching. Currently under active development.

## Documentation

[**View the full documentation →**](https://igmmgi.github.io/EegFun.jl/dev/)

The documentation includes:

- Installation instructions and getting started guide
- Tutorials and Demos
- Complete API reference

## Installation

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

- `add GLMakie` (Recommended for interactive GUIs and the Data Browser)
- `add CairoMakie` (Recommended for static, publication-quality plots or headless servers)

### Development Version (via GitHub)

To install the latest development version directly from GitHub:

```julia
using Pkg
Pkg.add(url="https://github.com/igmmgi/EegFun.jl")
```

## Features

- **EEG/ERP Analysis**
- **EEG/ERP Interactive Plots (via Makie.jl)**
- **Time-Frequency Analysis**
- **Raw data to full ERP batch preprocessing pipelines**
- **Interactive psychophysiology & signal-processing teaching demos (EEG, EOG, EMG, ECG, EDA)**

## Showcase

### Data Browser

<details>
<summary>Show Code</summary>

```julia
using EegFun
using GLMakie

raw = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)

dat = EegFun.create_eegfun_data(raw, layout)
EegFun.plot_databrowser(dat)
```

</details>

![Data Browser](images/readme/data_browser.png)

### ICA Data Browser

<details>
<summary>Show Code</summary>

```julia
using EegFun
using GLMakie

raw = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
layout = EegFun.read_layout("biosemi72")
EegFun.polar_to_cartesian_xy!(layout)

dat = EegFun.create_eegfun_data(raw, layout)
EegFun.rereference!(dat, :avg)
EegFun.highpass_filter!(dat, 1.0)

EegFun.channel_difference!(
    dat;
    channel_selection1 = EegFun.channels([:Fp1, :Fp2]),
    channel_selection2 = EegFun.channels([:IO1, :IO2]),
    channel_out = :vEOG,
)
EegFun.channel_difference!(
    dat;
    channel_selection1 = EegFun.channels([:F9]),
    channel_selection2 = EegFun.channels([:F10]),
    channel_out = :hEOG,
)

EegFun.is_extreme_value!(dat, 200)
ica_result = EegFun.run_ica(dat; sample_selection = EegFun.samples_not(:is_extreme_value_200))

EegFun.plot_ica_component_activation(dat, ica_result; additional_channels = :vEOG)
```

</details>

![ICA Component Activation](images/readme/ica_components_activation.png)

### Plot Gallery

| **ERP (Topo Layout)** | **ERP Statistics (Cluster Permutation)** |
| :---: | :---: |
| ![ERP Topo Layout](images/readme/erp_topo_layout.png) | ![ERP Statistics](images/readme/erp_stats.png) |
| **Topographic Cluster Statistics** | **ERP Image (Topo Layout)** |
| ![Topographic Cluster Statistics](images/readme/erp_topography_stats.png) | ![ERP Image Topo Layout](images/readme/erp_image_topo_layout.png) |
| **Epochs (Grid Layout)** | **MVPA Decoding** |
| ![Epochs Grid Layout](images/readme/epochs_grid_layout.png) | ![MVPA Decoding](images/readme/decoding.png) |
| **ICA Component Topographies** | **Time-Frequency Analysis** |
| ![ICA Component Topographies](images/readme/ica_components_topography.png) | ![Time-Frequency Analysis](images/readme/tf.png) |

<details>
<summary>More Plot Examples</summary>

#### Representational Similarity Analysis (RDM)

![RSA RDM](images/readme/rsa_rdm.png)

| **ICA Component Spectra** | **Artifact Detection** |
| :---: | :---: |
| ![ICA Component Spectra](images/readme/ica_components_spectrum.png) | ![Artifact Detection](images/readme/artifact_detection.png) |
| **ERP Measurement GUI** | **ERP Filter GUI** |
| ![ERP Measurement GUI](images/readme/erp_measurement_gui.png) | ![ERP Filter GUI](images/readme/erp_filter.png) |
| **Triggers** | **Plot GUI** |
| ![Triggers](images/readme/triggers.png) | ![Plot GUI](images/readme/plot_gui.png) |

</details>
