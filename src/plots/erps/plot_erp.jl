# Single-channel, grid, and topographic ERP waveform plotting functions.

######################################
########### User Functions ###########
######################################

"""
    plot_erp(dat::ErpData; kwargs...)
    plot_erp(datasets::AbstractVector{<:ErpData}; condition_selection = conditions(), kwargs...)
    plot_erp(filepath::String; input_dir = pwd(), participant_selection = participants(), kwargs...)

Plot ERP waveforms across `:single`, `:grid`, `:topo`, or custom `PlotLayout` layouts from in-memory `ErpData`
or a `.jld2` filepath / filename pattern.

# Arguments
- `dat` / `datasets` / `filepath`: `ErpData`, vector of `ErpData`, `.jld2` file path, or filename pattern in `input_dir`.
- `layout::Union{Symbol,PlotLayout} = :single`: Layout specification (`:single`, `:grid`, `:topo`, or `PlotLayout`).
- `condition_selection = conditions()`: Predicate filtering conditions.
- `channel_selection = channels()`: Predicate or channel symbol(s) filtering channels.
- `channel_plot_order = nothing`: Optional explicit channel plot order.
- `sample_selection = samples()`, `interval_selection::Interval = times()`: Sample/time range selectors.
- `baseline_interval::Interval = nothing`: Optional baseline subtraction window `(start, stop)` in seconds.

$(_generate_kwargs_doc(PLOT_ERP_KWARGS))

# Examples
```julia
plot_erp(erps, channel_selection = channels([:PO7, :PO8]), layout = :grid)
plot_erp("grand_average_erps_final.jld2")
plot_erp("erps_final", participant_selection = participants(1))
```
"""
function plot_erp(
    dat::ErpData;
    layout::Union{Symbol,PlotLayout} = :single,
    channel_selection = channels(),
    channel_plot_order::Union{Nothing,AbstractVector} = nothing,
    sample_selection = samples(),
    interval_selection::Interval = times(),
    baseline_interval::Interval = nothing,
    kwargs...,
)
    return plot_erp(
        [dat];
        layout = layout,
        condition_selection = conditions(),
        channel_selection = channel_selection,
        channel_plot_order = channel_plot_order,
        sample_selection = sample_selection,
        interval_selection = interval_selection,
        baseline_interval = baseline_interval,
        kwargs...,
    )
end

function plot_erp(res::RideResult; kwargs...)
    isnothing(res.erps) && @minimal_error("plot_erp(::RideResult) requires ErpData waveforms from extract_ride(epochs, comps).")
    return plot_erp(res.erps; kwargs...)
end

function plot_erp(
    datasets::AbstractVector{<:ErpData};
    layout::Union{Symbol,PlotLayout} = :single,
    condition_selection = conditions(),
    channel_selection = channels(),
    channel_plot_order::Union{Nothing,AbstractVector} = nothing,
    sample_selection = samples(),
    interval_selection::Interval = times(),
    baseline_interval::Interval = nothing,
    kwargs...,
)
    part_keys = unique(_participant_group_key(d) for d in datasets)
    if length(part_keys) > 1
        return NamedTuple[
            plot_erp(
                filter(d -> _participant_group_key(d) == part_key, datasets);
                layout = layout,
                condition_selection = condition_selection,
                channel_selection = channel_selection,
                channel_plot_order = channel_plot_order,
                sample_selection = sample_selection,
                interval_selection = interval_selection,
                baseline_interval = baseline_interval,
                kwargs...,
            ) for part_key in part_keys
        ]
    end

    plot_kwargs, user_provided_color = _prepare_plot_kwargs(kwargs)
    dat_subset, all_channels, channel_selection_func, original_channels = _prepare_erp_data(
        datasets,
        plot_kwargs;
        condition_selection = condition_selection,
        channel_selection = channel_selection,
        sample_selection = sample_selection,
        interval_selection = interval_selection,
        baseline_interval = baseline_interval,
    )

    return _plot_erp_core(
        dat_subset,
        all_channels,
        channel_selection_func,
        original_channels,
        Dict{Int,Tuple{DataFrames.DataFrame,Int}}(),
        plot_kwargs,
        user_provided_color,
        layout,
        baseline_interval,
        channel_plot_order,
    )
end

"""
    plot_erp!(fig::Figure, ax::Axis, dat::ErpData; kwargs...)
    plot_erp!(fig::Figure, ax::Axis, datasets::AbstractVector{<:ErpData}; kwargs...)

Plot ERP data on an existing axis, mutating the figure and axis. Caller-configured `Axis`
styling (labels, title, font sizes, ticks, grids, limits) is preserved unless explicitly
overridden via keyword arguments. Returns `ax`.
"""
plot_erp!(fig::Figure, ax::Axis, dat::ErpData; kwargs...) = plot_erp!(fig, ax, [dat]; kwargs...)

plot_erp!(fig::Figure, ax::Axis, datasets::AbstractVector{<:ErpData}; kwargs...) =
    _plot_erp_on_existing_axis!(ax, datasets; dynamic_grand_avg = false, kwargs...)

function plot_erp(filepath::String; input_dir::String = pwd(), participant_selection = participants(), kwargs...)
    return _dispatch_plot_filepath(
        data -> plot_erp(data; kwargs...),
        filepath;
        input_dir = input_dir,
        participant_selection = participant_selection,
        kind = "ERP",
    )
end

"""
    plot_erp_errorbar(dataset::ErpData; kwargs...)
    plot_erp_errorbar(datasets::AbstractVector{<:ErpData}; kwargs...)
    plot_erp_errorbar(filepath::String; kwargs...)

Plot grand-averaged ERP waveforms with across-participant error ribbons (`:sem`, `:within_sem`, or `:ci95`).
"""
function plot_erp_errorbar(
    dat::ErpData;
    layout::Union{Symbol,PlotLayout} = :single,
    channel_selection = channels(),
    channel_plot_order::Union{Nothing,AbstractVector} = nothing,
    sample_selection = samples(),
    interval_selection::Interval = times(),
    baseline_interval::Interval = nothing,
    kwargs...,
)
    return plot_erp_errorbar(
        [dat];
        layout = layout,
        condition_selection = conditions(),
        channel_selection = channel_selection,
        channel_plot_order = channel_plot_order,
        sample_selection = sample_selection,
        interval_selection = interval_selection,
        baseline_interval = baseline_interval,
        kwargs...,
    )
end

function plot_erp_errorbar(
    datasets::AbstractVector{<:ErpData};
    layout::Union{Symbol,PlotLayout} = :single,
    condition_selection = conditions(),
    channel_selection = channels(),
    channel_plot_order::Union{Nothing,AbstractVector} = nothing,
    sample_selection = samples(),
    interval_selection::Interval = times(),
    baseline_interval::Interval = nothing,
    kwargs...,
)
    plot_kwargs, user_provided_color = _prepare_plot_kwargs(kwargs)
    dat_subset, all_channels, channel_selection_func, original_channels = _prepare_erp_data(
        datasets,
        plot_kwargs;
        condition_selection = condition_selection,
        channel_selection = channel_selection,
        sample_selection = sample_selection,
        interval_selection = interval_selection,
        baseline_interval = baseline_interval,
    )

    @info "Averaging across participants dynamically..."
    dat_subset, variances_dict = _compute_dynamic_grand_averages(dat_subset, plot_kwargs[:error_bars])

    return _plot_erp_core(
        dat_subset,
        all_channels,
        channel_selection_func,
        original_channels,
        variances_dict,
        plot_kwargs,
        user_provided_color,
        layout,
        baseline_interval,
        channel_plot_order,
    )
end

"""
    plot_erp_errorbar!(fig::Figure, ax::Axis, dat::ErpData; kwargs...)
    plot_erp_errorbar!(fig::Figure, ax::Axis, datasets::AbstractVector{<:ErpData}; kwargs...)

In-place [`plot_erp_errorbar`](@ref) onto `ax`, preserving caller `Axis` styling unless overridden.
"""
plot_erp_errorbar!(fig::Figure, ax::Axis, dat::ErpData; kwargs...) = plot_erp_errorbar!(fig, ax, [dat]; kwargs...)

plot_erp_errorbar!(fig::Figure, ax::Axis, datasets::AbstractVector{<:ErpData}; kwargs...) =
    _plot_erp_on_existing_axis!(ax, datasets; dynamic_grand_avg = true, kwargs...)

function plot_erp_errorbar(filepath::String; input_dir::String = pwd(), participant_selection = participants(), kwargs...)
    if endswith(filepath, ".jld2")
        data = _read_plot_file(_resolve_input_filepath(filepath, input_dir))
        return plot_erp_errorbar(data isa ErpData ? [data] : data; kwargs...)
    end

    files = _require_batch_files(filepath, input_dir, participant_selection; kind = "ERP")
    datasets = ErpData[]
    for file in files
        @info "Loading: $file"
        data = read_data(joinpath(input_dir, file))
        isnothing(data) && continue
        data isa Vector{ErpData} ? append!(datasets, data) : push!(datasets, data)
    end
    isempty(datasets) && @minimal_error "No data loaded from pattern: $filepath"
    return plot_erp_errorbar(datasets; kwargs...)
end

######################################
######### Internal Functions #########
######################################

function _order_plot_channels(selected_channels, all_channels, channel_plot_order)
    plot_chs = [ch for ch in selected_channels if ch in all_channels]
    if !isnothing(channel_plot_order)
        ordered = Symbol[Symbol(ch) for ch in channel_plot_order if Symbol(ch) in plot_chs]
        !isempty(ordered) && (plot_chs = ordered)
    end
    return plot_chs
end

function _plot_erp_core(
    dat_subset,
    all_channels,
    channel_selection_func,
    original_channels,
    variances_dict,
    plot_kwargs,
    user_provided_color,
    layout,
    baseline_interval,
    channel_plot_order,
)
    selected_channels = get_selected_channels(first(dat_subset), channel_selection_func; include_meta = false, include_extra = true)
    all_plot_channels = _order_plot_channels(selected_channels, all_channels, channel_plot_order)
    isempty(all_plot_channels) &&
        @minimal_error "No valid channels found. Selected channels: $selected_channels, Available channels: $all_channels"

    if isnothing(plot_kwargs[:plot_title]) && layout == :single
        plot_kwargs[:plot_title] = if plot_kwargs[:average_channels]
            "Avg: $(_print_vector(original_channels))"
        elseif length(all_plot_channels) == 1
            string(all_plot_channels[1])
        else
            "$(_print_vector(all_plot_channels))"
        end
    end

    title_str = !isempty(plot_kwargs[:window_title]) ? plot_kwargs[:window_title] : _generate_window_title(dat_subset)
    _set_window_title(title_str)

    try
        layout_kwargs = get(plot_kwargs, :layout_kwargs, (;))
        fontsize_kw = isnothing(plot_kwargs[:theme_fontsize]) ? (;) : (; fontsize = plot_kwargs[:theme_fontsize])
        fig = _eegfun_figure(; title = title_str, figure_padding = plot_kwargs[:figure_padding], fontsize_kw...)

        plot_layout = create_layout(layout, all_plot_channels, first(dat_subset).layout; layout_kwargs...)

        if plot_layout.type == :topo && isempty(plot_kwargs[:legend_channel]) && !isempty(all_plot_channels)
            plot_kwargs[:legend_channel] = [all_plot_channels[end]]
            plot_kwargs[:legend_position] = (5, -2)
        end
        axes, channels = _apply_layout!(fig, plot_layout; plot_kwargs...)

        is_interactive = plot_kwargs[:interactive]
        line_refs = is_interactive ? [Dict{Int,Dict{Symbol,Any}}() for _ in axes] : nothing
        legend_refs = is_interactive ? Vector{Union{Legend,Nothing}}(undef, length(axes)) : nothing

        @info "plot_erp ($layout): $(_print_vector(all_plot_channels))"

        for (ax_idx, (ax, channel)) in enumerate(zip(axes, channels))
            channels_to_plot = plot_layout.type == :single ? all_plot_channels : [channel]
            ax_line_refs = is_interactive ? line_refs[ax_idx] : nothing
            leg = _plot_erp!(
                ax,
                dat_subset,
                channels_to_plot,
                plot_kwargs;
                line_refs = ax_line_refs,
                user_provided_color = user_provided_color,
                variances_dict = variances_dict,
            )
            if is_interactive && !isnothing(legend_refs)
                legend_refs[ax_idx] = leg
            end
        end

        if !isnothing(plot_kwargs[:highlight_regions])
            for ax in axes
                _draw_highlight_regions!(ax, plot_kwargs[:highlight_regions])
            end
        end

        _apply_axis_properties!.(axes; plot_kwargs...)
        _apply_layout_axis_properties!(axes, plot_layout; plot_kwargs...)
        length(axes) > 1 && linkaxes!(axes...)

        if is_interactive
            _setup_shared_interactivity!(fig, axes, :erp; zoom_step = plot_kwargs[:zoom_step])
            for ax in axes
                deregister_interaction!(ax, :rectanglezoom)
            end

            selection_state =
                SharedSelectionState(axes; selection_color = plot_kwargs[:selection_color], selection_alpha = plot_kwargs[:selection_alpha])

            condition_checked_ref = Ref{Union{Vector{Observable{Bool}},Nothing}}(nothing)
            _setup_erp_control_panel!(fig, dat_subset, axes, baseline_interval, line_refs, condition_checked_ref, legend_refs)

            right_click_handler =
                (sel, mouse_x, data) ->
                    _handle_waveform_right_click!(sel, mouse_x, data, condition_checked_ref; window_title = "ERP Context Menu")
            _setup_unified_selection!(fig, axes, selection_state, dat_subset, right_click_handler)

            if plot_layout.type in (:topo, :grid, :custom)
                channel_rc_handler = (selected_chs, data) -> _show_channel_average_menu!(selected_chs, data, condition_checked_ref)
                _setup_channel_selection_events!(
                    fig,
                    selection_state,
                    plot_layout,
                    dat_subset,
                    axes;
                    channel_right_click_handler = channel_rc_handler,
                )
            end
        end

        if !isempty(plot_kwargs[:figure_title])
            Label(fig[0, :], plot_kwargs[:figure_title], fontsize = plot_kwargs[:figure_title_fontsize], font = :bold, tellwidth = false)
        end

        plot_kwargs[:display_plot] && _display_figure(fig)
        return (fig = fig, axes = axes, line_refs = line_refs)
    finally
        _set_window_title("Makie")
    end
end

function _plot_erp_on_existing_axis!(ax::Axis, datasets::AbstractVector{<:ErpData}; dynamic_grand_avg::Bool = false, kwargs...)
    condition_selection = get(kwargs, :condition_selection, conditions())
    channel_selection_func = get(kwargs, :channel_selection, channels())
    channel_plot_order = get(kwargs, :channel_plot_order, nothing)
    sample_selection = get(kwargs, :sample_selection, samples())
    interval_selection = get(kwargs, :interval_selection, times())
    baseline_interval = get(kwargs, :baseline_interval, nothing)

    stripped_keys =
        (:condition_selection, :channel_selection, :channel_plot_order, :sample_selection, :interval_selection, :baseline_interval)
    filtered_kwargs = pairs(NamedTuple(filter(p -> p[1] ∉ stripped_keys, pairs(kwargs))))
    plot_kwargs, user_provided_color = _prepare_plot_kwargs(filtered_kwargs)

    dat_subset, all_channels, updated_channel_selection, _ = _prepare_erp_data(
        datasets,
        plot_kwargs;
        condition_selection = condition_selection,
        channel_selection = channel_selection_func,
        sample_selection = sample_selection,
        interval_selection = interval_selection,
        baseline_interval = baseline_interval,
    )

    if dynamic_grand_avg
        @info "Averaging across participants dynamically..."
        dat_subset, variances_dict = _compute_dynamic_grand_averages(dat_subset, plot_kwargs[:error_bars])
    else
        variances_dict = Dict{Int,Tuple{DataFrames.DataFrame,Int}}()
    end

    selected_channels = get_selected_channels(first(dat_subset), updated_channel_selection; include_meta = false, include_extra = true)
    all_plot_channels = _order_plot_channels(selected_channels, all_channels, channel_plot_order)

    !isnothing(plot_kwargs[:highlight_regions]) && _draw_highlight_regions!(ax, plot_kwargs[:highlight_regions])
    _plot_erp!(
        ax,
        dat_subset,
        all_plot_channels,
        plot_kwargs;
        user_provided_color = user_provided_color,
        variances_dict = variances_dict,
        raw_kwargs = filtered_kwargs,
    )
    return ax
end

function _plot_erp!(
    ax::Axis,
    datasets::AbstractVector{<:ErpData},
    channels::AbstractVector{Symbol},
    plot_kwargs::Dict{Symbol,Any};
    condition_mask::AbstractVector{Bool} = Bool[],
    line_refs = nothing,
    user_provided_color::Bool = false,
    variances_dict::Dict{Int,Tuple{DataFrames.DataFrame,Int}} = Dict{Int,Tuple{DataFrames.DataFrame,Int}}(),
    raw_kwargs = nothing,
)
    def_theme = Makie.current_default_theme()
    color_cycle = haskey(def_theme, :palette) ? def_theme[:palette][:color][] : Makie.wong_colors()
    resolved_colormap = _resolve_theme_colormap(ax, plot_kwargs[:colormap], nothing)
    n_datasets = length(datasets)
    n_channels = length(channels)
    all_colors = _compute_dataset_colors(plot_kwargs[:color], n_datasets, n_channels, resolved_colormap, user_provided_color, color_cycle)
    all_linestyles = _compute_dataset_linestyles(plot_kwargs[:linestyle], n_datasets)
    lw = _resolve_theme_linewidth(ax, plot_kwargs[:linewidth], 2)
    legend_labels = plot_kwargs[:legend_labels]
    error_type = plot_kwargs[:error_bars]

    for (dataset_idx, dat) in enumerate(datasets)
        time_col = dat.data[!, :time]
        condition_visible = isempty(condition_mask) || dataset_idx > length(condition_mask) ? true : condition_mask[dataset_idx]
        base_label = isempty(legend_labels) ? dat.condition_name : legend_labels[dataset_idx]
        has_var = error_type != :none && haskey(variances_dict, dataset_idx)

        for (channel_idx, channel) in enumerate(channels)
            label = n_channels > 1 ? "$base_label ($channel)" : base_label
            color_idx = (dataset_idx - 1) * n_channels + channel_idx
            y_obs = Observable(dat.data[!, channel])

            if has_var
                var_df, n_stat = variances_dict[dataset_idx]
                if hasproperty(var_df, channel)
                    var_col = var_df[!, channel]
                    inv_sqrt_n = (error_type == :ci95 ? 1.96 : 1.0) / sqrt(n_stat)
                    err_val = [sqrt(v) * inv_sqrt_n for v in var_col]

                    lower_bound = lift(y -> y .- err_val, y_obs)
                    upper_bound = lift(y -> y .+ err_val, y_obs)
                    band_color = to_color(all_colors[color_idx])
                    band!(
                        ax,
                        time_col,
                        lower_bound,
                        upper_bound,
                        color = RGBAf(band_color.r, band_color.g, band_color.b, 0.2),
                        visible = condition_visible,
                    )
                end
            end

            line = lines!(
                ax,
                time_col,
                y_obs,
                linewidth = lw,
                color = all_colors[color_idx],
                linestyle = all_linestyles[dataset_idx],
                label = label,
                visible = condition_visible,
            )

            if !isnothing(line_refs)
                ds_refs = get!(line_refs, dataset_idx) do
                    Dict{Symbol,Tuple{Any,Observable}}()
                end
                ds_refs[channel] = (line, y_obs)
            end
        end
    end

    if isnothing(raw_kwargs)
        _set_axis_properties!(
            ax;
            xlim = plot_kwargs[:xlim],
            ylim = plot_kwargs[:ylim],
            xlabel = plot_kwargs[:xlabel],
            ylabel = plot_kwargs[:ylabel],
            yreversed = plot_kwargs[:yreversed],
            scale_x_value = plot_kwargs[:scale_x_value],
            scale_y_value = plot_kwargs[:scale_y_value],
        )
        _set_axis_grid!(
            ax;
            xgrid = plot_kwargs[:xgrid],
            ygrid = plot_kwargs[:ygrid],
            xminorgrid = plot_kwargs[:xminorgrid],
            yminorgrid = plot_kwargs[:yminorgrid],
        )
    else
        _apply_explicit_axis_properties!(ax, raw_kwargs, plot_kwargs; apply_time_unit_formatter = true)
    end
    _set_origin_lines!(ax; add_xy_origin = plot_kwargs[:add_xy_origin])
    _add_origin_scale_indicator!(
        ax;
        axis_type = plot_kwargs[:axis_type],
        scale_x_value = plot_kwargs[:scale_x_value],
        scale_y_value = plot_kwargs[:scale_y_value],
        xlabel = (!isnothing(raw_kwargs) && !haskey(raw_kwargs, :xlabel)) ? ax.xlabel[] : plot_kwargs[:xlabel],
        ylabel = (!isnothing(raw_kwargs) && !haskey(raw_kwargs, :ylabel)) ? ax.ylabel[] : plot_kwargs[:ylabel],
    )
    return _add_legend!(ax, channels, datasets, plot_kwargs)
end

function _prepare_plot_kwargs(kwargs)
    return _merge_plot_kwargs(PLOT_ERP_KWARGS, kwargs), haskey(kwargs, :color)
end

function _prepare_erp_data(
    datasets::AbstractVector{<:ErpData},
    plot_kwargs;
    condition_selection = conditions(),
    channel_selection = channels(),
    sample_selection = samples(),
    interval_selection::Interval = times(),
    baseline_interval::Interval = nothing,
)
    dat_subset = subset(
        datasets;
        condition_selection = condition_selection,
        channel_selection = channels(),
        sample_selection = sample_selection,
        interval_selection = interval_selection,
        include_extra = true,
    )

    if isempty(dat_subset)
        n_conditions = length(datasets)
        if n_conditions == 0
            @minimal_error "No data available (empty dataset)"
        else
            @minimal_error "No data matched the selection criteria. Available condition indices: 1:$n_conditions"
        end
    end

    if !isnothing(baseline_interval)
        @info "Applying baseline correction to $(length(dat_subset)) datasets"
        baseline!.(dat_subset, Ref(baseline_interval))
    end

    all_channels = vcat(channel_labels(dat_subset), extra_labels(dat_subset))
    selected_channels = get_selected_channels(first(dat_subset), channel_selection; include_meta = false, include_extra = true)
    all_plot_channels = [ch for ch in selected_channels if ch in all_channels]

    original_channels = nothing
    if plot_kwargs[:average_channels]
        @info "Averaging channels for $(length(dat_subset)) datasets"
        original_channels = all_plot_channels
        ch_sel = [channels(all_plot_channels)]
        for dat in dat_subset
            channel_average!(dat; channel_selections = ch_sel, output_labels = [:avg], reduce = false)
        end
        all_channels = [:avg]
        channel_selection = channels(:avg)
    end

    return dat_subset, all_channels, channel_selection, original_channels
end

@inline function _accum_sqdiff!(var_buf::Vector{Float64}, col::AbstractVector, avg_buf::Vector{Float64})
    @inbounds @simd for i in eachindex(var_buf)
        diff = col[i] - avg_buf[i]
        var_buf[i] += diff * diff
    end
end

@inline function _accum_within_sqdiff!(
    var_buf::Vector{Float64},
    col::AbstractVector,
    p_mean::Vector{Float64},
    g_mean::Vector{Float64},
    avg_buf::Vector{Float64},
)
    @inbounds @simd for i in eachindex(var_buf)
        diff = (col[i] - p_mean[i] + g_mean[i]) - avg_buf[i]
        var_buf[i] += diff * diff
    end
end

function _compute_dynamic_grand_averages(datasets::Vector{ErpData}, error_bars::Symbol)
    if all(dat -> dat.file == "grand_avg", datasets)
        @minimal_warning "Datasets are already grand averages. Skipping dynamic participant averaging."
        return datasets, Dict{Int,Tuple{DataFrames.DataFrame,Int}}()
    end

    erps_by_condition = OrderedDict{Int,Vector{ErpData}}()
    for dat in datasets
        push!(get!(erps_by_condition, dat.condition, ErpData[]), dat)
    end

    grand_averages = ErpData[]
    variances_dict = Dict{Int,Tuple{DataFrames.DataFrame,Int}}()

    participant_global_means = Dict{Any,DataFrames.DataFrame}()
    grand_global_mean = DataFrames.DataFrame()
    use_positional_within = false
    if error_bars == :within_sem
        participant_erps = Dict{Any,Vector{ErpData}}()
        for erp in datasets
            push!(get!(participant_erps, _participant_group_key(erp), ErpData[]), erp)
        end
        cond_lengths = [length(v) for v in values(erps_by_condition)]
        if length(participant_erps) == 1 && !isempty(cond_lengths) && first(cond_lengths) > 1 && allequal(cond_lengths)
            use_positional_within = true
            empty!(participant_erps)
            for erps in values(erps_by_condition), (p_idx, erp) in enumerate(erps)
                push!(get!(participant_erps, p_idx, ErpData[]), erp)
            end
        end

        first_erp = datasets[1]
        metadata_cols = meta_labels(first_erp)
        eeg_channels = collect(intersect((setdiff(propertynames(erp.data), metadata_cols) for erp in datasets)...))
        n_points = n_samples(first_erp)

        for (pid, erplist) in participant_erps
            df_mean = DataFrames.DataFrame()
            inv_n_p = 1.0 / length(erplist)
            for ch in eeg_channels
                avg_buf = zeros(Float64, n_points)
                for erp in erplist
                    _accum_col!(avg_buf, erp.data[!, ch])
                end
                avg_buf .*= inv_n_p
                df_mean[!, ch] = avg_buf
            end
            participant_global_means[pid] = df_mean
        end

        n_participants = length(participant_global_means)
        if n_participants > 0
            inv_np = 1.0 / n_participants
            for ch in eeg_channels
                avg_buf = zeros(Float64, n_points)
                for df_mean in values(participant_global_means)
                    _accum_col!(avg_buf, df_mean[!, ch]::Vector{Float64})
                end
                avg_buf .*= inv_np
                grand_global_mean[!, ch] = avg_buf
            end
        end
    end

    K_conditions = length(erps_by_condition)
    cm_correction = K_conditions > 1 ? (K_conditions / (K_conditions - 1)) : 1.0

    for (dataset_idx, cond_num) in enumerate(sort!(collect(keys(erps_by_condition))))
        erps = erps_by_condition[cond_num]
        first_erp = erps[1]
        metadata_cols = meta_labels(first_erp)
        eeg_channels = collect(intersect((setdiff(propertynames(erp.data), metadata_cols) for erp in erps)...))

        grand_avg_data = copy(first_erp.data)
        var_df = DataFrames.DataFrame()
        for col in metadata_cols
            hasproperty(grand_avg_data, col) && (var_df[!, col] = grand_avg_data[!, col])
        end

        n_points = nrow(grand_avg_data)
        n_erps = length(erps)
        inv_n = 1.0 / n_erps
        avg_buf = Vector{Float64}(undef, n_points)

        for ch in eeg_channels
            fill!(avg_buf, 0.0)
            for erp in erps
                _accum_col!(avg_buf, erp.data[!, ch])
            end
            avg_buf .*= inv_n
            grand_avg_data[!, ch] = copy(avg_buf)

            if n_erps > 1 && error_bars != :none
                var_buf = zeros(Float64, n_points)
                if error_bars == :within_sem
                    g_mean = grand_global_mean[!, ch]::Vector{Float64}
                    for (p_idx, erp) in enumerate(erps)
                        pkey = use_positional_within ? p_idx : _participant_group_key(erp)
                        _accum_within_sqdiff!(
                            var_buf,
                            erp.data[!, ch],
                            participant_global_means[pkey][!, ch]::Vector{Float64},
                            g_mean,
                            avg_buf,
                        )
                    end
                    var_buf .*= (cm_correction / (n_erps - 1))
                else
                    for erp in erps
                        _accum_sqdiff!(var_buf, erp.data[!, ch], avg_buf)
                    end
                    var_buf ./= (n_erps - 1)
                end
                var_df[!, ch] = var_buf
            end
        end

        push!(
            grand_averages,
            ErpData(
                "grand_avg",
                cond_num,
                "grand_avg_$(first_erp.condition_name)",
                grand_avg_data,
                copy(first_erp.layout),
                first_erp.sample_rate,
                copy(first_erp.analysis_info),
                sum(erp.n_epochs for erp in erps),
            ),
        )
        error_bars != :none && n_erps > 1 && (variances_dict[dataset_idx] = (var_df, n_erps))
    end

    return grand_averages, variances_dict
end

function _average_conditions(erps::Vector{ErpData})
    isempty(erps) && @minimal_error("Cannot average empty ERP list")
    length(erps) == 1 && return erps[1]

    avg_erp = _create_grand_average(erps, first(erps).condition)
    avg_cond_name = "avg_" * join((erp.condition_name for erp in erps), "_")
    return ErpData(
        avg_erp.file,
        avg_erp.condition,
        avg_cond_name,
        avg_erp.data,
        avg_erp.layout,
        avg_erp.sample_rate,
        avg_erp.analysis_info,
        avg_erp.n_epochs,
    )
end

_average_conditions(erp::ErpData) = erp

function _show_channel_average_menu!(selected_channels, data, condition_checked_ref)
    _set_window_title("Channel Selection Menu")
    menu_fig = _eegfun_figure(size = (300, 150))
    data_to_plot = _filter_visible_conditions(data, condition_checked_ref)

    btn = Button(menu_fig[1, 1], label = "Plot Average of Selected ($(length(selected_channels)) ch)")
    on(btn.clicks) do _
        plot_erp(data_to_plot; channel_selection = channels(selected_channels), average_channels = true)
    end
    _display_in_screen(menu_fig; size = (300, 150))
end

function _draw_highlight_regions!(ax::Axis, regions)
    region_list = regions isa AbstractVector ? regions : (regions,)
    for region in region_list
        x1, x2 = region.x1, region.x2
        color = get(region, :color, :gray)
        alpha = get(region, :alpha, 0.3)
        if haskey(region, :y1) || haskey(region, :y2)
            y1 = get(region, :y1, -1e10)
            y2 = get(region, :y2, 1e10)
            poly!(ax, Point2f[(x1, y1), (x2, y1), (x2, y2), (x1, y2)], color = (color, alpha), strokewidth = 0)
        else
            vspan!(ax, x1, x2, color = (color, alpha))
        end
    end
end

function _compute_dataset_colors(color_val, n_datasets::Int, n_channels::Int, colormap, user_provided_color::Bool, color_cycle)
    n_total = n_datasets * n_channels
    if color_val isa Vector
        return [color_val[mod1(i, length(color_val))] for i = 1:n_total]
    elseif user_provided_color && !isnothing(color_val)
        return fill(color_val, n_total)
    elseif n_total > 1 && !isnothing(colormap) && colormap != Makie.automatic
        gradient = Makie.cgrad(colormap, n_total, categorical = true)
        return [gradient[i] for i = 1:n_total]
    else
        return [color_cycle[mod1(i, length(color_cycle))] for i = 1:n_total]
    end
end

function _compute_dataset_linestyles(linestyle_val, n_datasets::Int)
    if linestyle_val isa Vector
        return [linestyle_val[mod1(i, length(linestyle_val))] for i = 1:n_datasets]
    elseif isnothing(linestyle_val) || linestyle_val == Makie.automatic
        return fill(nothing, n_datasets)
    else
        return fill(linestyle_val, n_datasets)
    end
end

function _setup_linked_legend_interactions!(line_refs::Vector{<:Dict})
    length(line_refs) > 1 || return

    dataset_lines = Dict{Any,Vector{Any}}()
    for ax_line_refs in line_refs
        for (dataset_idx, channel_lines) in ax_line_refs
            if length(channel_lines) == 1
                push!(get!(dataset_lines, dataset_idx, Any[]), first(values(channel_lines))[1])
            elseif length(channel_lines) > 1
                for (ch, line_data) in channel_lines
                    push!(get!(dataset_lines, (dataset_idx, ch), Any[]), line_data[1])
                end
            end
        end
    end

    foreach(_sync_lines!, values(dataset_lines))
end

function _setup_erp_control_panel!(
    fig::Figure,
    dat_subset::Vector{ErpData},
    axes::Vector{Axis},
    baseline_interval::Interval,
    line_refs::Union{Vector{<:Dict},Nothing} = nothing,
    condition_checked_ref::Ref{Union{Vector{Observable{Bool}},Nothing}} = Ref{Union{Vector{Observable{Bool}},Nothing}}(nothing),
    legend_refs = nothing,
)
    !isnothing(line_refs) && _setup_linked_legend_interactions!(line_refs)
    _setup_waveform_control_panel!(
        fig,
        dat_subset,
        baseline_interval,
        condition_checked_ref,
        legend_refs;
        panel_title = "ERP Control Panel",
    ) do baseline_changed, baseline_interval_new, condition_mask
        baseline_changed && baseline!.(dat_subset, Ref(baseline_interval_new))
        isnothing(line_refs) && return
        for (ax_idx, ax_line_refs) in enumerate(line_refs)
            ax_idx > length(axes) && continue
            for (dataset_idx, channel_lines) in ax_line_refs
                dataset_idx > length(dat_subset) && continue
                dat = dat_subset[dataset_idx]
                new_vis = dataset_idx <= length(condition_mask) ? condition_mask[dataset_idx] : true
                for (channel, (line, y_obs)) in channel_lines
                    baseline_changed && (y_obs[] = dat.data[!, channel])
                    line.visible[] != new_vis && (line.visible = new_vis)
                end
            end
        end
    end
end
