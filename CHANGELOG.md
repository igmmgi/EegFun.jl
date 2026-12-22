# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to (well, attempts to :-)) [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.10.0] - 2026-12-22

### Added

- Direct per-channel value overloads on `plot_topography` and `plot_topography!` accepting `AbstractVector{<:Real}`, `AbstractDict{<:Union{Symbol,AbstractString},<:Real}`, or wide/long `DataFrame` paired with a `Layout` (supporting `channel_col` and `value_col` for tidy tables).
- `sort_channels` keyword argument on `plot_stat_heatmap` and `plot_stat_heatmap!` (`:none`, `:posterior_anterior`, `:anterior_posterior`, or an explicit `Vector{Symbol}`) for both `StatsResult` and `LmmStatsResult`.
- Non-mutating `neighbor_criterion` keyword argument on `permutation_test` (ERP and TF) and `fit_mass_lmm` (including the 3D array method with `layout`) to override `layout.neighbors` radius without mutating `layout`.
- Single-pass `batch_transform(fn, file_pattern; input_dir, output_dir, participant_selection, overwrite = false, ...)` for chaining in-memory transforms per `.jld2` file with skip-before-read caching when `overwrite = false`.
- Trial-level `metadata::Union{Nothing,DataFrame}` (and optional `metadata_on`) in `fit_mass_lmm` for `EpochData` and `AbstractVector{<:EpochData}`, supporting keyed joins (`[:participant, :condition, :epoch]`, `[:participant, :trial]`, etc.) and positional row alignment.
- Multi-correction support in `fit_mass_lmm`: passing a `Tuple` or `Vector` of unique symbols (e.g., `correction_method = (:cluster, :tfce)`) reuses the fitted LMMs and sign-flip null array in one pass and returns a `NamedTuple` keyed by correction method.
- Focal-energy + channel-variance channel-noise IC detector (`identify_channel_noise_components`, `plot_channel_noise_components`).
- `criterion_latency` ERP measurement type and optional `epoch_conditions` parameter in `preprocess`.
- `algorithm` (`:infomax`, `:infomax_extended`, `:picard`, `:picard_extended`, `:amica`), optional training-only `sample_rate`, and per-category artifact removal toggles (`remove_eog`, `remove_ecg`, `remove_line_noise`, `remove_channel_noise`, all defaulting to `true`) in `[preprocess.ica]`, plus `false` category skip support in `identify_components`.
- `clip_to_head = true` option on topographic plots (`plot_topography`, `plot_topography!`, `plot_topography_stats`, `plot_topography_stats!`), in-place `plot_topography_stats!(fig, ax, result; ...)` for multi-panel statistical topographies, and `to_data_frame(::PermutationResult)` for exporting cluster summaries.

### Changed

- Widened `AnovaFun` compatibility bound to `"0.5, 0.6"`.
- Mutating plot functions (`plot_erp!`, `plot_erp_errorbar!`, `plot_stat_heatmap!`, `plot_topography!`, `plot_topography_stats!`) now preserve caller-configured `Axis` styling (`title`, `titlesize`, `xlabel`, `ylabel`, font sizes, grids, ticks, and limits) unless explicitly overridden via keyword arguments.

### Fixed

- Fixed `plot_stat_heatmap(::LmmStatsResult)` clearing its default axis title and `plot_erp_filter_gui` having per-subplot empty labels overwritten by `plot_erp!`.
- Fixed false-positive brain-component removal in `identify_line_noise_components` (requiring `min_line_power_fraction = 0.25`, reported as `:line_power_fraction`), `identify_spatial_kurtosis_components` (requiring an absolute excess-kurtosis floor `min_kurtosis = 10.0`), and two-step `identify_eog_components` (requiring spatially matched secondary EOG components to also show direct or lagged temporal correlation `>= min_secondary_temporal` (default `0.25`) with `z > z_threshold`, preserving frontal cortical dipoles).
- Fixed `plot_erp!` to render `highlight_regions` (matching `plot_erp`).

## [0.9.1] - 2026-12-11

### Changed

- Pipeline ICA (`preprocess`) now excludes temporarily interpolated continuous bad channels from ICA decomposition (fitting ICA on physically measured good channels only, while retaining the balanced pre-ICA average reference) and re-interpolates those channels from the ICA-cleaned good channels after artifact component removal.

### Fixed

- Fixed continuous-level `channel_repairable!(::ContinuousRepairInfo, ...)` so `:spherical_spline` no longer gates repair on neighbor counts (matching epoch-level spherical spline repair).

## [0.9.0] - 2026-12-10

### Added

- Inter-trial phase coherence (ITC): `output = :itc` in `tf_morlet` / `tf_stft`, and `tf_itc` for single-trial `TimeFreqEpochData`. ITC results are `TimeFreqData`, so `plot_tf`, topographies, averaging, and TF statistics work on them directly.
- Mass-univariate linear mixed models (`fit_mass_lmm`, `LmmStatsResult`, `extract_predictor_stats`) via a `MixedModels` / `StatsModels` package extension, with whole-block sign-flip permutation FWER correction (`:maxt`, `:cluster`, `:tfce`), `StatsAPI` methods, ERP/heatmap/topography plotting, and direct `AbstractVector{<:EpochData}` stacking with `condition_selection`.
- `save_data(filepath, data; overwrite = true)` as the JLD2 persistence counterpart to `read_data` / `read_all_data`.
- `detrend` and `detrend!` methods on `ContinuousData`, `ErpData`, `EpochData`, and vectors of EEG datasets (`type = :linear` or `:constant`, supporting `channel_selection` and `interval_selection`).
- Interactive Electrodermal Activity (EDA) psychophysiology demos (`signal_example_eda_scr` and `signal_example_eda_habituation`).

### Changed

- Standardized statistical keyword names (`n_permutations`, `correction_method`, `show_progress` in `fit_mass_lmm` and `generate_permutation_matrix`; `correlation_method` in `compare_models(!)`), keeping previous keyword names as fallback aliases.
- Added `components(::ArtifactComponents)`, positional `show_parameter_info(::AbstractString)`, `EegFunData` subtyping (enabling `read_data` on `.jld2` files) for `StatisticalData`, `TFStatisticalData`, and `DecodingStatisticsResult`, and `public` declarations for `AllSelection`, `TimeSelection`, and `subsection`.
- Updated `BiosemiDataFormat` compatibility bounds to `0.2, 0.3`.

### Fixed

- Fixed in-memory `jackknife_average(erps)` to group ERPs by condition and apply `condition_selection` per condition rather than pooling conditions together.
- Fixed `create_custom_layout` rendering across ERP, epoch, and time-frequency plots, supporting both positive integer `(row, col)` grid positions and continuous `(x, y)` canvas positions.
- Fixed `prepare_stats` condition selection with named/predicate selectors, out-of-order paired participants, and single-participant paired guard.
- Fixed `NaN` z-score poisoning in ICA artifact identification and `detect_bad_epochs_automatic` when a single ICA component or epoch segment has zero variance.
- Fixed BIDS `export_bids` / `read_bids` spherical electrode coordinate round-trip, BrainVision multi-file (`.vhdr`/`.eeg`/`.vmrk`) and `.xdf.gz` export, optional BIDS filename entities, and categorical `trial_type` trigger code assignment.
- Fixed `read_fieldtrip` `cfg.event` struct-of-arrays parsing and trailing `"Status"` channel stripping on epoched data.
- Fixed `EegFunMetalExt` to declare `supports_fft = false` so `tf_morlet`, `tf_stft`, and `tf_multitaper` fall back to CPU instead of calling unsupported `MtlArray` FFT plans.
- Added multi-condition structure, frequency-vector, and non-empty trial validation in `decode_libsvm`, `libsvm_classifier`, `rsa`, and `n_epochs(::TimeFreqEpochData)`.
- Restricted time-domain `baseline(!)` and `freq_spectrum` to `Union{ContinuousData,ErpData,EpochData}`, added `Nothing` and `Function` interval support to TF `baseline(!)`, defaulted ITC baseline normalization to `:absolute`, and fixed zero-power sample handling in `tf_itc`.
- Fixed `StatsAPI.stderror(::StatsResult)` to return the analysis-window standard error (`res.se`), unwrapped `phase_delay` in `get_filter_characteristics`, and added zero-denominator guards in AMICA.
- Fixed `:avg` rereferencing channel selection, `repair_channels!(dat, ::ContinuousRepairInfo)` default dispatch, `subset` channel-order syncing, and the multithreaded fast path in `channel_summary`.
- Fixed targeted plotting and GUI edge cases (`plot_triggers`, `plot_ica_component_activation`, `plot_databrowser`, `plot_topography`, `grid_skip_positions`, `plot_erp_measurements`, `plot_erp_image`, `plot_ecg_component_features`).
- Fixed broken cheatsheet and tutorial examples (`realign.jl`, `plot_artifacts.jl`, `tf_stats_test.jl`, `artifact-handling.md`), restored `"Explanations"` in PDF builds (`docs/make.jl`), and removed duplicate sidebar mounts and stale tutorial files.
- Fixed `autoreject` bad-channel masking during epoch repair, `tf_itc` trial retention after `tf_baseline!`, even-window carrier centering in `tf_stft` and `tf_multitaper`, and TF decoding grid validation.
- Fixed multi-participant and named `condition_selection` matching across `conditions()`, `condition_combine`, `condition_average`, `condition_difference`, and `lrp`, `:epoch` renumbering in `condition_combine`, equatorial ROI layout preservation and `extra_labels` ordering in `channel_average!`, `:trigger_info` preservation in `resample!`, RIDE `woody_filter` peak selection and latency bounds, `realign!` interval validation, and ICA rank reduction in `preprocess`.
- Fixed continuous EEGLAB string events, BIDS `.fdt` companion naming, BrainVision `V`/`mV` unit scaling, and XDF categorical/out-of-bounds markers in `create_eegfun_data` and `trigger_count`.
- Added BDF file byte-size and header integrity checks in `check_raw_data` and `preprocess` dry-run validation (`validate_config`) so truncated, unfinalized, or corrupt `.bdf` files are flagged and reported with actual on-disk durations.

## [0.8.0] - 2026-11-12

### Added

- `Base` array/`copy`, `StatsBase.mean`, `Tables.jl`, and `DimensionalData.DimArray` interfaces for EEG data types.
- BIDS layout import (`electrodes.tsv` / `coordsystem.json`), `list_bids_runs`, and `.jld2` format versioning.
- 1-pass zero-phase FIR filtering (`filter_func = :filt_zerophase`) and FIR delay readout in `plot_erp_filter_gui`.
- `tf_baseline` support for `TimeFreqEpochData`, jackknife `pseudovalues`, and `erp_measurements` `area_boundary` / `peak_polarity` options.
- Decoupled `alpha` / `cluster_alpha` keywords in `permutation_test` and explicit `rng` support across statistics, decoding, and RSA.
- Standardized plot title controls (`window_title`, `figure_title`, `plot_title`) and interactive GUI tutorial scripts (`tutorials/gui/`).

### Changed

- Bumped minimum Julia version to `1.13` and updated `[compat]` bounds (`AnovaFun` `0.5`).
- Switched to a zero-export API using `public` declarations (`EegFun.<name>`).
- Standardized `neighbour*` identifiers and config keys to US English (`Neighbors`, `neighbor_criterion`).
- Standardized `plot_*` return values to `(; fig, axes, ...)` and per-figure `theme_eegfun()` styling.
- Aligned time-frequency (`tf_morlet`, `tf_stft`, `tf_multitaper`) and FIR filter defaults with MNE/EEGLAB conventions.
- Defaulted `analytic_test` `correction_method` to `:none`.
- Reduced allocations across processing, ICA, statistics, time-frequency, decoding/RSA, and plotting paths.

### Fixed

- Fixed cross-validation leakage in `decode_libsvm` and updated `rsa_crossvalidated` to unbiased cross-fold Crossnobis RDMs and Mantel permutations.
- Fixed circular FFT boundary bleed, multitaper phase extraction, and per-epoch Welch spectrum averaging.
- Fixed two-sided cluster permutation p-values, centered variance calculation on CPU/GPU, and thread-safe permutation buffers.
- Fixed ICA (`infomax_extended_ica`, `picard_ica`, `amica_ica`), spherical-spline repair/CSD conditioning, and non-mutating wrapper copy isolation.
- Fixed EEGLAB, FieldTrip, and BIDS import edge cases and interactive Makie GUI state handling.

### Removed

- Legacy/duplicate bindings (`read_fieldtrip_csv`, `get_all_components`, `signal_example_eog`, `plot_layout`, `plot_layout!`) and deprecated keyword/spelling aliases.
- Implicit `convert(Matrix/Array/DataFrame, dat)` methods (use `Matrix(dat)`, `Array(dat)`, or `DataFrame(dat)`).

## [0.7.0] - 2026-08-07

### Changed

- Made `EegFun.jl` plotting backend-agnostic by removing direct `GLMakie` and `CairoMakie` dependencies. Users must now explicitly load their preferred Makie backend (e.g., `using GLMakie`) alongside `EegFun.jl`.
- Updated all documentation, tutorials, and quickstart examples to reflect the new `using GLMakie` requirement for interactive plotting.
- Transitioned filter configurations and keyword arguments to use Julia `Symbol`s instead of strings for better performance and consistency.
- Minor code tidy and formatting improvements.

## [0.6.0] - 2026-08-03

### Added

- Integrated Native AMICA algorithm with GPU support.
- Added GPU support for time-frequency (TF) analysis and statistics.
- Added `check_raw_data` utility function.
- Added validation to ensure the data file contains all channels required by the layout.

### Changed

- Changed saving default flags
- Improved and optimized PICARD ICA implementation, including GPU support.
- Updated tutorial code examples and documentation formatting.

## [0.5.0] - 2026-07-22

### Added

- Added `skip_existing` flag to the `preprocess` pipeline, allowing users to safely recover and resume interrupted batch jobs without reprocessing files.
- Added `dry_run` mode to the `preprocess` pipeline to validate configurations and file paths before running processing.
- Added elapsed time and dynamic ETA tracking to the batch processing loop.
- Added `ARCHITECTURE.md` documenting the directory structure and pipeline data flow.
- Ported the Chronux/EEGLAB adaptive multi-taper line noise removal algorithm (`cleanline!`).
- Integrated `cleanline!` into the automated processing pipeline (`pipeline.jl`).
- Added multi-threading support and DC spectral leakage protection (window mean-centering) to `cleanline!` for unfiltered raw data.
- Added `[preprocess.resample]` block to the automated `pipeline.toml` configuration to allow downsampling data early in the pipeline, reducing memory usage and speeding up ICA.
- Added `[preprocess.eeg.artifact_interval_start]` and `[preprocess.eeg.artifact_interval_end]` to the `pipeline.toml` to allow users to define a smaller time-window for artifact rejection within an oversized epoch.
- Ported the Residue Iteration Decomposition (RIDE) algorithm for latency-variable ERP component separation (`compute_ride`).
- Implemented Woody filtering (`_woody_filter`) and component iterative updating for RIDE using a zero-allocation windowing approach.
- Implemented Current Source Density (CSD) / Surface Laplacian (`compute_csd!`) using Perrin et al. (1989) spherical splines, verified for parity against MNE-Python.
- Added zero-allocation virtual padding in time-frequency pipelines (`tf_morlet`, `tf_stft`, `tf_multitaper`) to reduce memory usage and improve speed.
- Added interactive "Topoplot 3D" plotting option to the Data Browser's selected region popup menu.
- Added keyboard interactivity (Up/Down arrow keys) to dynamically scale colormap limits in 3D topographic plots (`LScene`/`Mesh` support).

### Changed

- Consolidated EOG detection by replacing `detect_eog_signals!` with `detect_eog_onsets!` via multiple dispatch.
- Renamed ICA component functions: `remove_ica_components` is now `subtract_ica_components`, and `restore_ica_components` is now `add_ica_components`.
- Refactored `interval_selection` predicate logic to use type-stable `AbstractSelection` types (`AllSelection`, `TimeSelection`) instead of returning implicit `nothing` or `Tuple` values via `times()`.
- Decoupled `baseline_interval` parameters from the `times()` default across all plotting functions (`plot_erp`, `plot_topography`, `plot_tf`, etc.), standardizing `nothing` as the explicit default for "no baseline correction."
- `resample` API has transitioned to using an explicit `target_rate` argument (e.g., target sample rate in Hz) instead of a downsampling `factor`.

### Removed

- Removed old `factor`-based resampling logic and corresponding test validations.

### Fixed

- Eliminated a silent participant ID collision risk in the batch pipeline's ID fallback generator by increasing the hash modulo from 10,000 to one billion.
- Fixed TOML serialization logic for nested array configurations (e.g., `vEOG_channels`), which previously generated invalid config templates.
- Resolved `MethodError` exceptions during artifact rejection by relaxing type constraints from `Vector` to `AbstractVector` across core analytical functions (e.g., `_calculate_epoch_metrics`, `channel_repairable!`), allowing zero-allocation subsets and ranges (like `UnitRange`) to be passed without crashes.
- Fixed TOML serialization crashes for `nothing` configuration values during `pipeline.toml` template generation, correctly generating commented-out defaults to ensure valid `.toml` output parsing.
- Fixed metadata preservation (`:time` and `condition` columns) edge cases during Time-Frequency data extraction.
- Fixed `plot_topography` contour scaling issues that previously resulted in white rendering artifacts for peak values outside of standard ranges.
