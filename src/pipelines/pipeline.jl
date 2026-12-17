# Automated end-to-end EEG preprocessing pipeline (`preprocess`).

######################################
########### User Functions ###########
######################################

"""
    preprocess(config::AbstractString; base_dir = nothing, epoch_conditions = nothing, log_level = :info, skip_existing = false, dry_run = false, report = nothing)

Run the EEG preprocessing pipeline defined by TOML file `config`.

# Keyword Arguments
- `base_dir::Union{String,Nothing} = nothing`: Base directory for relative paths in `config` (defaults to `dirname(abspath(config))`).
- `epoch_conditions::Union{Nothing,AbstractVector{EpochCondition},Function} = nothing`: Optional override for `files.input.epoch_condition_file`. Pass either a `Vector{EpochCondition}` or a callback function called per file (receiving `participant::Int`, `(participant::Int, file::String)`, or `file::String`) returning a `Vector{EpochCondition}` or a path to an epoch TOML file.
- `log_level::Symbol = :info`: Logging verbosity (`:debug`, `:info`, `:warn`, `:error`).
- `skip_existing::Bool = false`: Skip files whose final `_epochs.jld2` already exists.
- `dry_run::Bool = false`: Validate configuration, paths, and input files without writing outputs or processing data.
- `report::Union{Bool,Nothing} = nothing`: Override `files.output.save_report` (`true` to generate `pipeline_report.html` + CSV, `false` to skip, `nothing` to use the TOML setting).
"""
function preprocess(
    config::AbstractString;
    base_dir::Union{AbstractString,Nothing} = nothing,
    epoch_conditions::Union{Nothing,AbstractVector{EpochCondition},Function} = nothing,
    log_level::Symbol = :info,
    skip_existing::Bool = false,
    dry_run::Bool = false,
    report::Union{Bool,Nothing} = nothing,
)
    config_s = String(config)
    base_dir_s = isnothing(base_dir) ? abspath(dirname(abspath(config_s))) : String(base_dir)
    @info "Using base directory for relative paths: $base_dir_s"

    log_filename = "preprocess_log_$(Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")).txt"
    setup_global_logging(log_filename; log_level = log_level)

    output_directory_ref = Ref("")
    all_epoch_counts = DataFrame[]

    try
        setup = _pipeline_setup(config_s, base_dir_s, dry_run, output_directory_ref, epoch_conditions)
        output_directory = setup.output_directory
        raw_data_files = setup.raw_data_files
        should_report = something(report, setup.files_cfg.output.save_report)

        if dry_run
            _pipeline_dry_run_summary(
                setup.input_directory,
                output_directory,
                setup.layout_file_path,
                setup.layout,
                setup.epoch_source,
                setup.epoch_cfgs_by_file,
                raw_data_files,
                setup.preprocess_cfg,
                setup.files_cfg,
                should_report,
            )
            return nothing
        end

        processed_files = 0
        skipped_files = 0
        failed_files = String[]
        total_processing_time = 0.0
        n_processed_for_eta = 0
        n_total = length(raw_data_files)

        for (file_idx, data_file) in enumerate(raw_data_files)
            if skip_existing && isfile(_make_output_filename(output_directory, data_file, "_epochs"))
                @info "Skipping file $file_idx/$n_total: $(basename(data_file)) (already processed)"
                skipped_files += 1
                continue
            end

            file_start_time = time()
            eta_str =
                n_processed_for_eta > 0 ? _format_time((total_processing_time / n_processed_for_eta) * (n_total - file_idx + 1)) :
                "calculating..."
            @info "Processing file $file_idx/$n_total: $(basename(data_file)) (ETA: $eta_str)"

            try
                _pipeline_process_file!(
                    data_file,
                    setup.layout,
                    setup.preprocess_cfg,
                    setup.files_cfg,
                    setup.epoch_cfgs_by_file[data_file],
                    output_directory,
                    log_level,
                    all_epoch_counts,
                )
                file_elapsed = time() - file_start_time
                total_processing_time += file_elapsed
                n_processed_for_eta += 1
                @info "Successfully processed file $file_idx/$n_total: $(basename(data_file)) in $(_format_time(file_elapsed))"
                processed_files += 1
            catch e
                @minimal_stacktrace "Error processing $data_file" e 5
                push!(failed_files, data_file)
            finally
                close_logging()
            end
        end

        _pipeline_final_summary(processed_files, skipped_files, failed_files, output_directory, all_epoch_counts)

        if should_report && (processed_files > 0 || (skipped_files > 0 && !isfile(joinpath(output_directory, "pipeline_report.html"))))
            try
                pipeline_report(output_directory)
            catch e
                @minimal_warning "Failed to generate pipeline report: $(sprint(showerror, e))"
            end
        end
    finally
        close_global_logging()
        _pipeline_finalize_log(log_filename, output_directory_ref[])
    end
end

"""
    validate_config(config::AbstractString; base_dir = nothing, epoch_conditions = nothing)

Validate a preprocessing pipeline configuration file (`dry_run = true`) without processing data or writing output files.
"""
function validate_config(
    config::AbstractString;
    base_dir::Union{AbstractString,Nothing} = nothing,
    epoch_conditions::Union{Nothing,AbstractVector{EpochCondition},Function} = nothing,
)
    preprocess(config; base_dir = base_dir, epoch_conditions = epoch_conditions, log_level = :info, dry_run = true)
end

######################################
######### Internal Functions #########
######################################

function _format_time(seconds::Real)
    seconds < 60 && return "$(round(seconds; digits = 1))s"
    if seconds < 3600
        return "$(floor(Int, seconds / 60))m $(floor(Int, seconds % 60))s"
    end
    return "$(floor(Int, seconds / 3600))h $(floor(Int, (seconds % 3600) / 60))m"
end

@inline function _save_pipeline_jld2(output_directory::String, data_file::String, suffix::String, obj, msg::String)
    @info msg
    jldsave(_make_output_filename(output_directory, data_file, suffix); data = obj, format_version = EEGFUN_FORMAT_VERSION)
end

function _resolve_file_epoch_conditions(fn::Function, data_file::String, base_dir::String)::Vector{EpochCondition}
    pid = _extract_participant_id(basename(data_file))
    raw_result = if applicable(fn, pid, data_file) && !applicable(fn, pid)
        fn(pid, data_file)
    elseif applicable(fn, pid)
        fn(pid)
    elseif applicable(fn, data_file)
        fn(data_file)
    else
        @minimal_error("epoch_conditions callback must accept (participant::Int), (participant::Int, file::String), or (file::String)",)
    end

    if raw_result isa AbstractVector{EpochCondition}
        return collect(EpochCondition, raw_result)
    elseif raw_result isa AbstractString
        toml_path = isabspath(raw_result) ? String(raw_result) : joinpath(base_dir, String(raw_result))
        !isfile(toml_path) && @minimal_error "Epoch condition file returned by callback does not exist: $toml_path"
        return condition_parse_epoch(TOML.parsefile(toml_path))
    else
        @minimal_error(
            "epoch_conditions callback for $(basename(data_file)) must return Vector{EpochCondition} or a TOML path String, got $(typeof(raw_result))",
        )
    end
end

function _pipeline_setup(
    config::String,
    base_dir::String,
    dry_run::Bool,
    output_directory_ref::Ref{String},
    epoch_conditions::Union{Nothing,AbstractVector{EpochCondition},Function} = nothing,
)
    @info section("Setup")
    @info "Configuration Files:"
    cfg = read_config(config)
    isnothing(cfg) && @minimal_error "Failed to load configuration from: $config"

    resolve_path(path::String) = isabspath(path) ? path : joinpath(base_dir, path)

    pipeline_cfg = PipelineConfig(cfg)
    preprocess_cfg = pipeline_cfg.preprocess
    files_cfg = pipeline_cfg.files

    input_directory = resolve_path(files_cfg.input.directory)
    !isdir(input_directory) && @minimal_error "Input directory does not exist: $input_directory"

    output_directory = resolve_path(files_cfg.output.directory)
    output_directory_ref[] = output_directory
    !dry_run && !isdir(output_directory) && mkpath(output_directory)

    layout_file_path = resolve_path(files_cfg.input.layout_file)
    if !isfile(layout_file_path)
        layout_file = _find_bundled_layout(files_cfg.input.layout_file)
        !isnothing(layout_file) && (layout_file_path = layout_file)
    end
    !isfile(layout_file_path) && @minimal_error "Layout file not found: $layout_file_path"
    layout = read_layout(layout_file_path)

    raw_data_files = get_files(input_directory, files_cfg.input.raw_data_files; recursive = files_cfg.input.recursive)
    !check_files_exist(raw_data_files) && @minimal_error "Missing raw data files requested within TOML file!"
    isempty(raw_data_files) &&
        @minimal_error "No files found in '$input_directory' matching pattern '$(files_cfg.input.raw_data_files)'. Check the 'directory' and 'raw_data_files' settings in your pipeline.toml."
    stems = basename_without_ext.(raw_data_files)
    if length(stems) != length(unique(stems))
        dup_stems = unique([s for s in stems if count(==(s), stems) > 1])
        @minimal_error "Duplicate raw file basenames detected ($(join(dup_stems, ", "))); output files in '$output_directory' would overwrite each other."
    end
    @info "Found $(length(raw_data_files)) files: $(_print_vector(basename.(raw_data_files)))"

    epoch_cfgs_by_file = Dict{String,Vector{EpochCondition}}()
    epoch_source = if isnothing(epoch_conditions)
        isempty(strip(files_cfg.input.epoch_condition_file)) &&
            @minimal_error "Either files.input.epoch_condition_file or the epoch_conditions keyword argument must be specified"
        epoch_condition_file = resolve_path(files_cfg.input.epoch_condition_file)
        !isfile(epoch_condition_file) && @minimal_error "File missing: $epoch_condition_file"
        static_cfgs = condition_parse_epoch(TOML.parsefile(epoch_condition_file))
        for f in raw_data_files
            epoch_cfgs_by_file[f] = static_cfgs
        end
        @info "Loading/parsing epoch file: $epoch_condition_file"
        epoch_condition_file
    elseif epoch_conditions isa AbstractVector{EpochCondition}
        static_cfgs = collect(EpochCondition, epoch_conditions)
        for f in raw_data_files
            epoch_cfgs_by_file[f] = static_cfgs
        end
        @info "Using provided epoch_conditions ($(length(static_cfgs)) condition(s))"
        "custom Vector{EpochCondition}"
    else
        for f in raw_data_files
            epoch_cfgs_by_file[f] = _resolve_file_epoch_conditions(epoch_conditions, f, base_dir)
        end
        @info "Resolved per-file epoch_conditions via $(nameof(epoch_conditions)) for $(length(raw_data_files)) file(s)"
        "callback ($(nameof(epoch_conditions)))"
    end
    @info "Output directory: $output_directory"

    !dry_run && print_config(cfg, joinpath(output_directory, "config.toml"))

    polar_to_cartesian_xy!(layout)
    polar_to_cartesian_xyz!(layout)
    get_neighbors_xy!(layout, preprocess_cfg.neighbor_criterion)
    !dry_run && print_layout_neighbors(layout, joinpath(output_directory, "neighbors.toml"))

    return (;
        cfg,
        preprocess_cfg,
        files_cfg,
        input_directory,
        output_directory,
        layout_file_path,
        layout,
        epoch_source,
        epoch_cfgs_by_file,
        raw_data_files,
    )
end

function _pipeline_process_file!(
    data_file::String,
    layout::Layout,
    preprocess_cfg::PreprocessConfig,
    files_cfg::FilesConfig,
    epoch_cfgs,
    output_directory::String,
    log_level::Symbol,
    all_epoch_counts::Vector{DataFrame},
)
    @info section("Processing")
    @info "File: $data_file"
    setup_logging(joinpath(output_directory, "$(basename_without_ext(data_file))_log.txt"); log_level = log_level)

    @info section("Raw Data")
    dat = create_eegfun_data(read_raw_data(data_file), layout; reference_channel = files_cfg.input.reference_channel)

    missing_channels = setdiff(layout.data.label, channel_labels(dat))
    !isempty(missing_channels) && @minimal_error "Data file is missing channels defined in layout: $(join(missing_channels, ", "))"

    files_cfg.output.save_continuous_data_raw &&
        _save_pipeline_jld2(output_directory, data_file, "_continuous_raw", dat, "Saving continuous data (original)")

    @info section("Marking epoch intervals")
    @info "Epoch intervals: $([preprocess_cfg.epoch_start, preprocess_cfg.epoch_end])"
    mark_epoch_intervals!(dat, epoch_cfgs, [preprocess_cfg.epoch_start, preprocess_cfg.epoch_end])

    _pipeline_initial_filters!(dat, preprocess_cfg)
    hEOG_vEOG_cm_epoch = _pipeline_eog!(dat, preprocess_cfg)
    continuous_repair_info = _pipeline_continuous_artifacts!(dat, preprocess_cfg, hEOG_vEOG_cm_epoch)

    @info section("Rereference")
    if preprocess_cfg.reference_channel != :none
        rereference!(dat, preprocess_cfg.reference_channel)
    else
        @info "Skipping rereferencing (reference_channel = none)"
    end

    @info section("Initial Epoch Extraction (Pre-ICA)")
    epochs_raw = extract_epochs(dat, epoch_cfgs, (preprocess_cfg.epoch_start, preprocess_cfg.epoch_end))

    files_cfg.output.save_epoch_data_raw &&
        _save_pipeline_jld2(output_directory, data_file, "_epochs_raw", epochs_raw, "Saving epoch data (original)")
    if files_cfg.output.save_erp_data_raw
        erps_raw = _safe_average_epochs(epochs_raw)
        !isempty(erps_raw) && _save_pipeline_jld2(output_directory, data_file, "_erps_raw", erps_raw, "Saving ERP data (original)")
    end

    component_artifacts = _pipeline_ica!(dat, preprocess_cfg, continuous_repair_info, output_directory, data_file, files_cfg)

    _pipeline_epoch_and_reject!(
        dat,
        preprocess_cfg,
        epoch_cfgs,
        continuous_repair_info,
        component_artifacts,
        output_directory,
        data_file,
        files_cfg,
        epochs_raw,
        all_epoch_counts,
    )
    return nothing
end

function _pipeline_final_summary(
    processed_files::Int,
    skipped_files::Int,
    failed_files::Vector{String},
    output_directory::String,
    all_epoch_counts::Vector{DataFrame},
)
    @info section("Summary")
    @info "$processed_files success, $(length(failed_files)) fail$(skipped_files > 0 ? ", $skipped_files skipped" : "")"
    !isempty(failed_files) && @info "Failed files: $(join(failed_files, ", "))"

    @info subsection("Electrode Repair Summary Across All Participants (Continuous Level Only)")
    electrode_per_file, electrode_summary = summarize_electrode_repairs("_artifact_info"; input_dir = output_directory)
    !isempty(electrode_per_file) && log_pretty_table(electrode_per_file; title = "Electrode Repairs per Participant:")
    !isempty(electrode_summary) && log_pretty_table(electrode_summary; title = "Electrode Repairs: Number of Participants Affected")

    @info subsection("ICA Component Removal Summary")
    ica_per_file, ica_avg = summarize_ica_components("_artifact_info"; input_dir = output_directory)
    if !isempty(ica_per_file)
        log_pretty_table(ica_per_file; title = "ICA Components Removed per Participant", alignment = [:l, :r, :r, :r, :r, :r, :r])
        log_pretty_table(ica_avg; title = "Average ICA Components Removed per Participant", alignment = [:l, :r])
    end

    if !isempty(all_epoch_counts)
        epoch_summary, file_summary = _epoch_and_file_summary(all_epoch_counts)
        merged_epoch_summary, merged_file_summary = _merge_summaries(epoch_summary, file_summary, output_directory)
        log_pretty_table(merged_epoch_summary; title = "Combined epoch counts across all files:", alignment = [:l, :r, :l, :r, :r, :r])
        log_pretty_table(
            merged_file_summary;
            title = "Average percentage per condition (averaged across conditions):",
            alignment = [:l, :r],
        )
        @info "Mean percentage (averaged across all conditions and files): $(round(mean(merged_file_summary.percentage); digits = 1)) %"
        jldsave(joinpath(output_directory, "epoch_summary.jld2"); data = merged_epoch_summary, format_version = EEGFUN_FORMAT_VERSION)
        jldsave(joinpath(output_directory, "file_summary.jld2"); data = merged_file_summary, format_version = EEGFUN_FORMAT_VERSION)
    end
    return nothing
end

function _pipeline_finalize_log(log_filename::String, output_directory::String)
    if !isempty(output_directory) && isdir(output_directory) && isfile(log_filename)
        log_destination = joinpath(output_directory, log_filename)
        log_filename != log_destination && mv(log_filename, log_destination; force = true)
    elseif isfile(log_filename)
        rm(log_filename; force = true)
    end
    return nothing
end

function _pipeline_dry_run_summary(
    input_directory,
    output_directory,
    layout_file_path,
    layout,
    epoch_source,
    epoch_cfgs_by_file::Dict{String,Vector{EpochCondition}},
    raw_data_files,
    preprocess_cfg::PreprocessConfig,
    files_cfg::FilesConfig,
    should_report::Bool = files_cfg.output.save_report,
)
    @info section("Dry Run Summary")
    @info "Configuration loaded and validated"
    @info "Input directory: $input_directory"
    @info "Output directory: $output_directory"
    @info "Layout file: $layout_file_path ($(length(layout.data.label)) channels)"
    cond_counts = unique(length(epoch_cfgs_by_file[f]) for f in raw_data_files)
    cond_str = length(cond_counts) == 1 ? "$(cond_counts[1]) condition(s)" : "$(minimum(cond_counts))–$(maximum(cond_counts)) condition(s)"
    @info "Epoch conditions: $epoch_source ($cond_str)"
    @info "Found $(length(raw_data_files)) file(s) to process:"
    for (i, f) in enumerate(raw_data_files)
        status = isfile(_make_output_filename(output_directory, f, "_epochs")) ? "(already processed)" : "(pending)"
        bdf_note = ""
        if _get_file_extension(f) == ".bdf"
            info = _bdf_file_integrity(f)
            if info.status == :truncated
                act_mb = round(info.actual_bytes / (1024 * 1024); digits = 2)
                exp_mb = round(info.expected_bytes / (1024 * 1024); digits = 2)
                bdf_note = " [TRUNCATED: $act_mb / $exp_mb MiB]"
                @minimal_warning "BDF file $(basename(f)) is truncated on disk ($act_mb / $exp_mb MiB; $(info.actual_records) / $(info.header_records) complete records)."
            elseif info.status == :corrupt_header
                bdf_note = " [CORRUPT HEADER]"
                @minimal_warning "BDF file $(basename(f)) has a truncated or unreadable header."
            elseif info.status == :unfinalized
                bdf_note = " [unfinalized header: ~$(info.actual_records) records]"
                @minimal_warning "BDF file $(basename(f)) has unfinalized header record count ($(info.header_records)); ~$(info.actual_records) complete records on disk."
            end
        end
        @info "  $i. $(basename(f)) $status$bdf_note"
    end
    @info ""
    @info subsection("Preprocessing Settings")
    @info "  Reference: $(preprocess_cfg.reference_channel)"
    @info "  Epoch window: $(preprocess_cfg.epoch_start)s to $(preprocess_cfg.epoch_end)s"
    @info "  Highpass filter: $(preprocess_cfg.filter.highpass.apply ? "$(preprocess_cfg.filter.highpass.freq) Hz" : "off")"
    @info "  Lowpass filter: $(preprocess_cfg.filter.lowpass.apply ? "$(preprocess_cfg.filter.lowpass.freq) Hz" : "off")"
    ica_sr_info = isnothing(preprocess_cfg.ica.sample_rate) ? "" : ", $(preprocess_cfg.ica.sample_rate) Hz"
    @info "  ICA: $(preprocess_cfg.ica.apply ? "on ($(preprocess_cfg.ica.algorithm), $(preprocess_cfg.ica.percentage_of_data)% of data$ica_sr_info)" : "off")"
    @info "  CleanLine: $(preprocess_cfg.cleanline.apply ? "on ($(preprocess_cfg.cleanline.line_frequencies) Hz)" : "off")"
    @info "  Resampling: $(preprocess_cfg.resample.apply ? "on ($(preprocess_cfg.resample.target_rate) Hz)" : "off")"
    @info "  Artifact threshold (abs): $(preprocess_cfg.eeg.artifact_value_abs_criterion) μV"
    @info "  Artifact threshold (z): $(preprocess_cfg.eeg.artifact_value_z_criterion == 0 ? "off" : preprocess_cfg.eeg.artifact_value_z_criterion)"
    @info "  Extreme value threshold: $(preprocess_cfg.eeg.extreme_value_abs_criterion) μV"
    @info "  Interactive continuous: $(preprocess_cfg.interactive_continuous)"
    @info "  Interactive ICA: $(preprocess_cfg.interactive_ica)"
    @info "  Interactive epochs: $(preprocess_cfg.interactive_epochs)"
    @info ""
    @info subsection("Output Files")
    for (label, flag) in (
        ("Continuous (raw)", files_cfg.output.save_continuous_data_raw),
        ("Continuous (corrected)", files_cfg.output.save_continuous_data_corrected),
        ("ICA data", files_cfg.output.save_ica_data),
        ("Epochs (raw)", files_cfg.output.save_epoch_data_raw),
        ("Epochs (corrected)", files_cfg.output.save_epoch_data_corrected),
        ("Epochs (final)", files_cfg.output.save_epoch_data),
        ("ERPs (raw)", files_cfg.output.save_erp_data_raw),
        ("ERPs (corrected)", files_cfg.output.save_erp_data_corrected),
        ("ERPs (final)", files_cfg.output.save_erp_data),
        ("QC report (HTML + CSV)", should_report),
    )
        @info "  [$(flag ? "x" : " ")] $label"
    end
    @info ""
    @info "Dry run complete. No data was processed."
    return nothing
end

function _pipeline_initial_filters!(dat::ContinuousData, preprocess_cfg::PreprocessConfig)
    @info section("Initial Filters")
    highpass_filter!(dat, preprocess_cfg.filter)
    lowpass_filter!(dat, preprocess_cfg.filter)

    if preprocess_cfg.resample.apply
        @info section("Resampling")
        @info "Resampling data to $(preprocess_cfg.resample.target_rate) Hz"
        resample!(dat, preprocess_cfg.resample.target_rate)
    end

    if preprocess_cfg.cleanline.apply
        @info section("Line Noise Removal (CleanLine)")
        cleanline!(
            dat;
            line_frequencies = preprocess_cfg.cleanline.line_frequencies,
            bandwidth = preprocess_cfg.cleanline.bandwidth,
            sliding_win_length = preprocess_cfg.cleanline.sliding_win_length,
            sliding_win_step = preprocess_cfg.cleanline.sliding_win_step,
            time_bandwidth = preprocess_cfg.cleanline.time_bandwidth,
            k_tapers = preprocess_cfg.cleanline.k_tapers,
            p_value = preprocess_cfg.cleanline.p_value,
            pad = preprocess_cfg.cleanline.pad,
        )
    end
end

function _pipeline_eog!(dat::ContinuousData, preprocess_cfg::PreprocessConfig)
    @info section("EOG")
    @info subsection("Calculating EOG (vEOG/hEOG) channels")
    calculate_eog_channels!(dat, preprocess_cfg.eog)

    @info subsection("Detecting EOG (vEOG/hEOG) onsets")
    detect_eog_onsets!(dat, preprocess_cfg.eog)

    @info subsection("Channel x vEOG/hEOG Correlation Matrix")
    hEOG_vEOG_cm = correlation_matrix_eog(dat, preprocess_cfg.eog)
    add_zscore_columns!(hEOG_vEOG_cm)
    log_pretty_table(hEOG_vEOG_cm; title = "Channel x vEOG/hEOG Correlation Matrix (whole dataset)")

    @info subsection("Channel x vEOG/hEOG Correlation Matrix (epoch interval)")
    hEOG_vEOG_cm_epoch = correlation_matrix_eog(dat, preprocess_cfg.eog; sample_selection = samples(:epoch_interval))
    add_zscore_columns!(hEOG_vEOG_cm_epoch)
    log_pretty_table(hEOG_vEOG_cm_epoch; title = "Channel x vEOG/hEOG Correlation Matrix (epoch interval)")
    return hEOG_vEOG_cm_epoch
end

function _wait_interactive_figure(fig::Figure, screen = nothing)
    if !isnothing(screen) && applicable(wait, screen)
        wait(screen)
        return nothing
    end
    for scr in fig.scene.current_screens
        applicable(wait, scr) && wait(scr)
    end
    return nothing
end

function _pipeline_continuous_artifacts!(dat::ContinuousData, preprocess_cfg::PreprocessConfig, hEOG_vEOG_cm_epoch::DataFrame)
    @info section("Artifact Detection: Continuous Data")

    @info subsection("Channel Summary")
    active_ref = dat.analysis_info.reference
    metric_channels = (active_ref != :none && active_ref in channel_labels(dat)) ? channels_not(active_ref) : channels()
    summary_whole = channel_summary(dat; channel_selection = metric_channels)
    log_pretty_table(summary_whole; title = "Channel Summary (whole dataset)")
    summary_epoch = channel_summary(dat; sample_selection = samples(:epoch_interval), channel_selection = metric_channels)
    log_pretty_table(summary_epoch; title = "Channel Summary (epoch interval)")

    @info subsection("Artifact Detection (extreme values)")
    @info "Detecting extreme values: $(preprocess_cfg.eeg.extreme_value_abs_criterion) μV"
    is_extreme_value!(
        dat,
        preprocess_cfg.eeg.extreme_value_abs_criterion;
        channel_out = _flag_symbol("is_extreme_value", preprocess_cfg.eeg.extreme_value_abs_criterion),
    )

    @info subsection("Artifact Detection (criterion values)")
    @info "Detecting artifact values: $(preprocess_cfg.eeg.artifact_value_abs_criterion) μV"
    is_extreme_value!(
        dat,
        preprocess_cfg.eeg.artifact_value_abs_criterion;
        channel_out = _flag_symbol("is_artifact_value", preprocess_cfg.eeg.artifact_value_abs_criterion),
    )

    @info subsection("Bad Channel Detection using Channel Joint Probability + Z-Score Variance")
    cjp_whole = channel_joint_probability(dat; channel_selection = metric_channels)
    log_pretty_table(cjp_whole; title = "Channel Joint Probability (whole dataset)")
    cjp_epoch = channel_joint_probability(dat; sample_selection = samples(:epoch_interval), channel_selection = metric_channels)
    log_pretty_table(cjp_epoch; title = "Channel Joint Probability (epoch interval)")

    @info subsubsection("Bad Channels")
    bad_channels = intersect(identify_bad_channels(summary_whole, cjp_whole), identify_bad_channels(summary_epoch, cjp_epoch))

    bad_non_eog, bad_eog = partition_channels_by_eog_correlation(
        bad_channels,
        hEOG_vEOG_cm_epoch;
        eog_channels = [:hEOG, :vEOG],
        threshold = 0.3,
        use_z = false,
    )
    @info "Bad channels (non-EOG related): $(length(bad_non_eog)) channels - $(bad_non_eog)"
    @info "Bad channels (EOG related): $(length(bad_eog)) channels - $(bad_eog)"

    repair_method = preprocess_cfg.channel_repair_method
    channels_to_repair = copy(bad_non_eog)
    repair_info_name = "continuous_repair"

    interactive_settings = nothing
    if preprocess_cfg.interactive_continuous
        @info section("Interactive Continuous Data Review")
        @info "Reviewing continuous data before ICA. Close the window to continue."
        res = plot_databrowser(dat)
        _wait_interactive_figure(res.fig, res.screen)

        settings = res.analysis_settings[]
        interactive_settings = settings
        if !isempty(settings.repaired_channels)
            @info "Manually marked channels for repair: $(settings.repaired_channels)"
            isempty(channels_to_repair) && (repair_info_name = "continuous_repair_manual")
            settings.repair_method != :none && (repair_method = settings.repair_method)
            append!(channels_to_repair, settings.repaired_channels)
            unique!(channels_to_repair)
        end
        @info "Continuous data review complete."
    end

    continuous_repair_info = nothing
    if !isempty(channels_to_repair)
        continuous_repair_info = create_continuous_repair_info(repair_method; name = repair_info_name)
        channel_repairable!(continuous_repair_info, channels_to_repair, dat.layout)

        @info section("Channel Repair")
        repair_channels!(dat, continuous_repair_info; method = repair_method)
        @info continuous_repair_info
    end

    if !isnothing(interactive_settings)
        apply_analysis_settings!(
            dat,
            AnalysisSettings(
                hp_filter = interactive_settings.hp_filter,
                lp_filter = interactive_settings.lp_filter,
                reference = preprocess_cfg.reference_channel == :none ? interactive_settings.reference : :none,
                repaired_channels = Symbol[],
                repair_method = :none,
                selected_regions = interactive_settings.selected_regions,
                removed_ica_components = interactive_settings.removed_ica_components,
                reference_channels = interactive_settings.reference_channels,
            ),
        )
    end

    return continuous_repair_info
end

function _ica_reference_rank_deficit(dat::EegData, reference_selection)::Int
    ref_channels = _get_reference_channels(dat, reference_selection)
    isempty(ref_channels) && return 0
    layout_set = Set(channel_labels(dat))
    return all(in(layout_set), ref_channels) ? 1 : 0
end

function _pipeline_ica!(
    dat::ContinuousData,
    preprocess_cfg::PreprocessConfig,
    continuous_repair_info::Union{ContinuousRepairInfo,Nothing},
    output_directory::String,
    data_file::String,
    files_cfg::FilesConfig,
)
    preprocess_cfg.ica.apply || return nothing
    @info section("ICA")

    dat_ica = copy(dat)
    @info subsection("ICA filters")
    highpass_filter!(dat_ica, preprocess_cfg.filter; section = :ica_highpass)
    lowpass_filter!(dat_ica, preprocess_cfg.filter; section = :ica_lowpass)

    if !isnothing(preprocess_cfg.ica.sample_rate)
        if preprocess_cfg.ica.sample_rate < dat_ica.sample_rate
            @info "Resampling ICA training copy from $(dat_ica.sample_rate) Hz to $(preprocess_cfg.ica.sample_rate) Hz"
            resample!(dat_ica, preprocess_cfg.ica.sample_rate)
        elseif preprocess_cfg.ica.sample_rate > dat_ica.sample_rate
            @info "Skipping ICA resampling: requested $(preprocess_cfg.ica.sample_rate) Hz exceeds data rate ($(dat_ica.sample_rate) Hz)"
        end
    end

    artifact_flags = [_flag_symbol("is_extreme_value", preprocess_cfg.eeg.extreme_value_abs_criterion)]
    hasproperty(dat_ica.data, :selected_region) && push!(artifact_flags, :selected_region)

    @info subsection("Running ICA")
    all_chs = channel_labels(dat_ica)
    repaired_chs = isnothing(continuous_repair_info) ? Symbol[] : [ch for ch in continuous_repair_info.repaired if ch in all_chs]
    ica_channel_selection = isempty(repaired_chs) ? channels() : channels_not(repaired_chs)
    n_good = length(all_chs) - length(repaired_chs)
    eff_ref = preprocess_cfg.reference_channel != :none ? preprocess_cfg.reference_channel : dat_ica.analysis_info.reference
    n_ref = _ica_reference_rank_deficit(dat_ica, eff_ref)
    n_comps = max(1, n_good - n_ref)

    if !isempty(repaired_chs)
        @info "Excluding $(length(repaired_chs)) temporarily interpolated channel(s) from ICA: $(repaired_chs)"
    end

    ica = run_ica(
        dat_ica;
        channel_selection = ica_channel_selection,
        n_components = n_comps,
        sample_selection = samples_or_not(artifact_flags),
        percentage_of_data = preprocess_cfg.ica.percentage_of_data,
        algorithm = preprocess_cfg.ica.algorithm,
    )

    @info subsection("Component Identification")
    component_artifacts, component_metrics = identify_components(
        dat,
        ica;
        method = preprocess_cfg.ica.component_method,
        sample_selection = samples_or_not(artifact_flags),
        eog = preprocess_cfg.ica.remove_eog ? (;) : false,
        ecg = preprocess_cfg.ica.remove_ecg ? (;) : false,
        line_noise = preprocess_cfg.ica.remove_line_noise ? (;) : false,
        channel_noise = preprocess_cfg.ica.remove_channel_noise ? (;) : false,
    )

    !isempty(component_metrics[:eog_metrics]) && log_pretty_table(component_metrics[:eog_metrics]; title = "EOG Component Metrics")
    !isempty(component_metrics[:ecg_metrics]) && log_pretty_table(component_metrics[:ecg_metrics]; title = "ECG Component Metrics")
    !isempty(component_metrics[:line_noise_metrics]) &&
        log_pretty_table(component_metrics[:line_noise_metrics]; title = "Line Noise Component Metrics")
    !isempty(component_metrics[:channel_noise_metrics]) &&
        log_pretty_table(component_metrics[:channel_noise_metrics]; title = "Channel Noise Component Metrics")

    if preprocess_cfg.interactive_ica
        @info section("Interactive ICA Component Review")
        @info "Use the databrowser ICA menu to review and manually select components to remove. Close the window to continue."
        res = plot_databrowser(dat, ica)
        _wait_interactive_figure(res.fig, res.screen)

        manual_removals = res.analysis_settings[].removed_ica_components
        if !isempty(manual_removals)
            @info "Manually removed components: $manual_removals"
            append!(component_artifacts.manual, manual_removals)
            unique!(component_artifacts.manual)
        end
    end

    @info subsection("Removing ICA components")
    all_removed_components = get_all_ica_components(component_artifacts)
    @info "Removed $(length(all_removed_components)) ICA components" component_artifacts
    !isempty(all_removed_components) && subtract_ica_components!(dat, ica; component_selection = components(all_removed_components))

    if !isempty(repaired_chs)
        @info subsection("Re-interpolating bad channels after ICA")
        repair_channels!(dat, continuous_repair_info; method = continuous_repair_info.method)
    end

    files_cfg.output.save_ica_data && _save_pipeline_jld2(output_directory, data_file, "_ica", ica, "Saving ica data")
    return component_artifacts
end

function _pipeline_epoch_and_reject!(
    dat::ContinuousData,
    preprocess_cfg::PreprocessConfig,
    epoch_cfgs::Vector{EpochCondition},
    continuous_repair_info::Union{ContinuousRepairInfo,Nothing},
    component_artifacts::Union{ArtifactComponents,Nothing},
    output_directory::String,
    data_file::String,
    files_cfg::FilesConfig,
    epochs_raw::Vector{EpochData},
    all_epoch_counts::Vector{DataFrame},
)
    @info section("EOG Recalculation")
    @info subsection("Recalculating EOG (vEOG/hEOG) channels after ICA and repair")
    calculate_eog_channels!(dat, preprocess_cfg.eog)

    @info section("Detecting artifact values in continuous data")
    is_extreme_value!(
        dat,
        preprocess_cfg.eeg.artifact_value_abs_criterion;
        channel_out = _flag_symbol("is_artifact_value", preprocess_cfg.eeg.artifact_value_abs_criterion),
    )

    files_cfg.output.save_continuous_data_corrected &&
        _save_pipeline_jld2(output_directory, data_file, "_continuous_corrected", dat, "Saving continuous data")

    @info section("Extracting cleaned epoched data")
    epochs = extract_epochs(dat, epoch_cfgs, (preprocess_cfg.epoch_start, preprocess_cfg.epoch_end))

    empty_conds = [ep.condition_name for ep in epochs if isempty(ep.data)]
    !isempty(empty_conds) && @minimal_error(
        "Epoch extraction resulted in empty epochs for conditions: $(join(empty_conds, ", ")). Check epoch interval parameters and trigger locations.",
    )

    @info section("Baseline whole epochs")
    baseline!(epochs)

    rej_interval = if !isnothing(preprocess_cfg.eeg.artifact_interval_start) && !isnothing(preprocess_cfg.eeg.artifact_interval_end)
        @info "Restricting artifact rejection to window: $(preprocess_cfg.eeg.artifact_interval_start)s to $(preprocess_cfg.eeg.artifact_interval_end)s"
        times(preprocess_cfg.eeg.artifact_interval_start, preprocess_cfg.eeg.artifact_interval_end)
    else
        times()
    end

    local rejection_info_step1::Vector{EpochRejectionInfo}
    local rejection_info_step2::Vector{EpochRejectionInfo}

    if preprocess_cfg.autoreject.apply
        @info section("Adaptive Artifact Handling (Autoreject)")
        autoreject_res = autoreject!(
            epochs;
            mode = preprocess_cfg.autoreject.mode,
            interval_selection = rej_interval,
            n_folds = preprocess_cfg.autoreject.n_folds,
            n_candidates = preprocess_cfg.autoreject.n_candidates,
            consensus_perc = preprocess_cfg.autoreject.consensus_perc,
            max_repair_perc = preprocess_cfg.autoreject.max_repair_perc,
            repair_method = preprocess_cfg.autoreject.repair_method,
            seed = preprocess_cfg.autoreject.seed,
            reject = false,
        )
        log_pretty_table(autoreject_res.summary_table; title = "Autoreject: Summary")
        log_pretty_table(autoreject_res.channel_table; title = "Autoreject: Learned Channel Thresholds")
        rejection_info_step1 = autoreject_res.rejection_info
        rejection_info_step2 = autoreject_res.rejection_info
    else
        @info section("Automatic epoch detection")
        rejection_info_step1 = detect_bad_epochs_automatic(
            epochs;
            z_criterion = preprocess_cfg.eeg.artifact_value_z_criterion,
            abs_criterion = preprocess_cfg.eeg.artifact_value_abs_criterion,
            interval_selection = rej_interval,
            name = "rejection_step1",
        )
        preprocess_cfg.channel_repair_method == :neighbor_interpolation && channel_repairable!(rejection_info_step1, epochs[1].layout)
        @info ""
        @info rejection_info_step1

        @info section("Channel Repair per Epoch")
        repair_artifacts!(
            epochs,
            rejection_info_step1;
            method = preprocess_cfg.channel_repair_method,
            max_repair_perc = preprocess_cfg.channel_repair_max_perc,
        )

        @info subsection("Re-detecting artifacts after repair")
        rejection_info_step2 = detect_bad_epochs_automatic(
            epochs;
            z_criterion = preprocess_cfg.eeg.artifact_value_z_criterion,
            abs_criterion = preprocess_cfg.eeg.artifact_value_abs_criterion,
            interval_selection = rej_interval,
            name = "rejection_step2",
        )
        preprocess_cfg.channel_repair_method == :neighbor_interpolation && channel_repairable!(rejection_info_step2, epochs[1].layout)
        @info ""
        @info rejection_info_step2

        @info subsection("Rejection Step Comparison (before vs after repair)")
        log_pretty_table(
            compare_rejections(rejection_info_step1, rejection_info_step2);
            title = "Rejection Step Comparison: Effectiveness of Channel Repair",
        )
    end

    files_cfg.output.save_epoch_data_corrected &&
        _save_pipeline_jld2(output_directory, data_file, "_epochs_corrected", epochs, "Saving epoch data (cleaned)")

    if preprocess_cfg.interactive_epochs
        @info section("Interactive Epoch Rejection Review")
        @info "Review epoch artifacts. Checked epochs will be rejected. Close the window to continue."
        states = detect_bad_epochs_interactive(epochs; artifact_info = rejection_info_step2)
        for st in (states isa AbstractVector ? states : (states,))
            _wait_interactive_figure(st.fig)
        end
        rejection_info_step2 = states isa AbstractVector ? _to_rejection_info(states) : [_to_rejection_info(states)]
    end

    if files_cfg.output.save_erp_data_corrected
        erps_corr = _safe_average_epochs(epochs)
        !isempty(erps_corr) && _save_pipeline_jld2(output_directory, data_file, "_erps_corrected", erps_corr, "Saving ERP data (cleaned)")
    end

    @info subsection("Rejecting bad epochs")
    epochs = reject_epochs(epochs, rejection_info_step2)

    @info subsection("Artifact Information")
    saved_epoch_rejections =
        rejection_info_step1 === rejection_info_step2 ? copy(rejection_info_step2) : vcat(rejection_info_step1, rejection_info_step2)
    artifact_info = ArtifactInfo(
        !isnothing(continuous_repair_info) ? [continuous_repair_info] : ContinuousRepairInfo[],
        saved_epoch_rejections,
        component_artifacts,
    )
    jldsave(
        _make_output_filename(output_directory, data_file, "_artifact_info");
        data = artifact_info,
        format_version = EEGFUN_FORMAT_VERSION,
    )
    @info "Saved artifact info: $(artifact_info)"

    push!(all_epoch_counts, log_epochs_table(epochs_raw, epochs; title = "Epoch counts per condition (after repair and rejection):"))

    files_cfg.output.save_epoch_data && _save_pipeline_jld2(output_directory, data_file, "_epochs", epochs, "Saving epoch data (good)")
    if files_cfg.output.save_erp_data
        erps_good = _safe_average_epochs(epochs)
        !isempty(erps_good) && _save_pipeline_jld2(output_directory, data_file, "_erps", erps_good, "Saving ERP data (good)")
    end

    @info section("End of Processing")
end

function _safe_average_epochs(epochs::AbstractVector{<:EpochData})::Vector{ErpData}
    out = ErpData[]
    for ep in epochs
        if isempty(ep.data)
            @minimal_warning "Condition $(ep.condition) ($(ep.condition_name)) has 0 surviving epochs; skipping ERP average for this condition."
        else
            push!(out, average_epochs(ep))
        end
    end
    return out
end
