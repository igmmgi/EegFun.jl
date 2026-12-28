# ERP statistical waveform, t-value, SEM, and significance interval plots.

######################################
########### User Functions ###########
######################################

"""
    plot_erp_stats(result::StatsResult;
                   layout::Union{Symbol,PlotLayout} = :single,
                   condition_selection = conditions(),
                   channel_selection = channels(),
                   channel_plot_order = nothing,
                   plot_erp::Bool = true,
                   plot_difference::Bool = false,
                   plot_tvalues::Bool = false,
                   plot_significance::Bool = false,
                   plot_critical_t::Bool = false,
                   plot_se::Bool = false,
                   difference_offset::Real = 0.0,
                   significance_position::Union{Symbol,Real} = :auto,
                   significance_color = (:gray, 0.6),
                   kwargs...)

Plot ERP waveforms and statistical results for `AnalyticResult` or `PermutationResult`
across `:single`, `:grid`, `:topo`, or custom `PlotLayout` layouts.

# Arguments
- `result::StatsResult`: Result from `analytic_test` or `permutation_test`.
- `layout`: `:single` (default), `:grid`, `:topo`, or a `PlotLayout`.
- `condition_selection`: Predicate to select conditions when `plot_erp = true`.
- `channel_selection`: Predicate, symbol(s), or name(s) selecting channels (default: `channels()`).
- `channel_plot_order`: Optional vector overriding channel plot order.
- `plot_erp`: Plot condition average waveforms (default: `true`).
- `plot_difference`: Plot difference wave `A - B` (default: `false`).
- `plot_tvalues`: Plot t-statistics (default: `false`; auto-enabled when `plot_critical_t = true`).
- `plot_significance`: Highlight significant time intervals (default: `false`).
- `plot_critical_t`: Plot critical t thresholds (default: `false`).
- `plot_se`: Plot ±1 SEM bands around condition and difference waveforms (default: `false`).
- `difference_offset`: Vertical offset for the difference wave (default: `0.0`).
- `significance_position`: `:auto` (default), `:zero`, `:bottom`, or custom `Real` y-coordinate.
- `significance_color`: Color for significance bars (default: `(:gray, 0.6)`).

$(_generate_kwargs_doc(PLOT_ERP_KWARGS))

# Returns
- Named tuple `(fig, axes)`
"""
function plot_erp_stats(
    result::StatsResult;
    layout::Union{Symbol,PlotLayout} = :single,
    condition_selection = nothing,
    channel_selection = channels(),
    channel_plot_order::Union{Nothing,AbstractVector} = nothing,
    plot_erp::Bool = true,
    plot_difference::Bool = false,
    plot_tvalues::Bool = false,
    plot_significance::Bool = false,
    plot_critical_t::Bool = false,
    plot_se::Bool = false,
    difference_offset::Real = 0.0,
    significance_position::Union{Symbol,Real} = :auto,
    significance_color = (:gray, 0.6),
    kwargs...,
)
    result isa TFStatsResult &&
        @minimal_error("plot_erp_stats only supports 2D ERP statistical results; use plot_tf_stats for TFStatsResult.")
    plot_tvalues = plot_tvalues || plot_critical_t
    (plot_erp || plot_difference || plot_tvalues) ||
        @minimal_error("At least one of plot_erp, plot_difference, or plot_tvalues must be true")

    plot_kwargs = _merge_plot_kwargs(PLOT_ERP_KWARGS, kwargs)
    plot_kwargs[:window_title] = get(kwargs, :window_title, "ERP Stats")

    default_stats_colors = Any[:blue, :red, :black, :purple]
    user_color = plot_kwargs[:color]
    stats_colors = if user_color isa Vector
        Any[i <= length(user_color) ? user_color[i] : default_stats_colors[i] for i = 1:4]
    elseif haskey(kwargs, :color) && !isnothing(user_color)
        Any[user_color, user_color, :black, :purple]
    else
        default_stats_colors
    end

    all_electrodes = result.electrodes
    selected_channels = all_electrodes[_to_channel_func(channel_selection)(all_electrodes)]
    isempty(selected_channels) && @minimal_error("No channels matched the selection. Available channels: $(all_electrodes)")

    if !isnothing(channel_plot_order)
        ordered = Symbol[Symbol(ch) for ch in channel_plot_order if Symbol(ch) in selected_channels]
        isempty(ordered) && @minimal_error(
            "No channels in channel_plot_order matched the selection. Selected: $(selected_channels), Requested order: $(channel_plot_order)",
        )
        selected_channels = ordered
    end

    title_suffix = if result isa AnalyticResult
        "Analytic Test ($(result.test_info.correction_method))"
    else
        "Permutation Test ($(result.test_info.cluster_info.threshold_method))"
    end

    if !haskey(kwargs, :ylabel)
        plot_kwargs[:ylabel] = if plot_tvalues && (plot_erp || plot_difference)
            "Amplitude (μV) / t-statistic"
        elseif plot_tvalues
            "t-statistic"
        else
            "Amplitude (μV)"
        end
    end

    if layout == :single && isnothing(plot_kwargs[:plot_title])
        ch_label = length(selected_channels) == 1 ? string(selected_channels[1]) : _print_vector(selected_channels)
        plot_kwargs[:plot_title] = "$ch_label - $title_suffix"
    end

    layout_kwargs = pop!(plot_kwargs, :layout_kwargs, (;))
    fig = _eegfun_figure(size = (800, 600), title = plot_kwargs[:window_title], figure_padding = plot_kwargs[:figure_padding])

    plot_layout = create_layout(layout, selected_channels, result.data[1].layout; layout_kwargs...)
    axes, layout_channels = _apply_layout!(fig, plot_layout; plot_kwargs...)

    cond_indices = if !plot_erp
        Int[]
    elseif result.test_info.type in (:LMM, :onesample) && isnothing(condition_selection)
        Int[1]
    else
        get_selected_conditions(result.data, something(condition_selection, conditions()))
    end
    elec_index_map = Dict{Symbol,Int}(ch => i for (i, ch) in enumerate(all_electrodes))

    for (ax, channel) in zip(axes, layout_channels)
        channels_to_plot = plot_layout.type == :single ? selected_channels : Symbol[channel]
        first_ch = first(channels_to_plot)
        for ch in channels_to_plot
            channel_idx = get(elec_index_map, ch, 0)
            channel_idx == 0 && continue
            _plot_erp_stats_channel!(
                ax,
                result,
                channel_idx,
                ch,
                cond_indices;
                plot_erp = plot_erp,
                plot_difference = plot_difference,
                plot_tvalues = plot_tvalues,
                plot_significance = plot_significance,
                plot_critical_t = plot_critical_t,
                plot_se = plot_se,
                colors = stats_colors,
                difference_offset = difference_offset,
                significance_position = significance_position,
                significance_color = significance_color,
                linewidth = plot_kwargs[:linewidth],
                legend_labels = plot_kwargs[:legend_labels],
                add_labels = (ch === first_ch),
            )
        end
    end

    for ax in axes
        _apply_axis_properties!(ax; plot_kwargs...)
    end
    _apply_layout_axis_properties!(axes, plot_layout; plot_kwargs...)

    length(axes) > 1 && linkaxes!(axes...)

    if plot_kwargs[:add_xy_origin]
        for ax in axes
            _set_origin_lines!(ax)
        end
    end

    if !isempty(axes) && plot_kwargs[:legend]
        axislegend(axes[1], position = plot_kwargs[:legend_position], framevisible = plot_kwargs[:legend_framevisible])
    end

    if !isempty(plot_kwargs[:figure_title])
        Label(fig[0, :], plot_kwargs[:figure_title], fontsize = plot_kwargs[:figure_title_fontsize], font = :bold, tellwidth = false)
    end

    plot_kwargs[:display_plot] && _display_figure(fig)
    return (fig = fig, axes = axes)
end

"""
    plot_erp_stats(result::LmmStatsResult; coef = 2, alpha::Real = 0.05, kwargs...)

Plot the fitted fixed-effect waveform (`β̂`), SE band, z-values, and permutation significance
for one predictor of an [`LmmStatsResult`](@ref) via [`extract_predictor_stats`](@ref).
"""
function plot_erp_stats(result::LmmStatsResult; coef = 2, coef_idx::Union{Nothing,Int} = nothing, alpha::Real = 0.05, kwargs...)
    c_idx = _resolve_lmm_coef_idx(result, something(coef_idx, coef))
    stats_res =
        (
            !isnothing(result.p_corrected) &&
            (c_idx in result.tested) &&
            (result.inference.correction !== :cluster || !isnothing(result.inference.spatial_connectivity) || !isnothing(result.layout))
        ) ? extract_predictor_stats(result, result.coefficients[c_idx]; alpha = alpha) :
        _lmm_to_analytic_result(result, c_idx, Float64(alpha))
    return plot_erp_stats(stats_res; kwargs...)
end

"""
    plot_stat_heatmap(result::StatsResult; sort_channels = :none, kwargs...)

Plot a 2D heatmap of t-statistics (`Channels × Time`) from an analytic or permutation test.

# Keyword Arguments
- `sort_channels = :none`: Channel row ordering: `:none` (default), `:posterior_anterior` or
  `:anterior_posterior` (sorted by layout `(y2, x2)` coordinates), or an explicit `Vector{Symbol}`
  to select and reorder channels.
"""
function plot_stat_heatmap(result::StatsResult; sort_channels = :none, kwargs...)
    result isa TFStatsResult &&
        @minimal_error("plot_stat_heatmap only supports 2D ERP statistical results; use plot_tf_stats for TFStatsResult.")
    plot_kwargs = _merge_plot_kwargs(PLOT_ERP_KWARGS, kwargs; validate = false)
    window_title = get(kwargs, :window_title, "T-Statistic Heatmap")
    xlabel = get(kwargs, :xlabel, get(kwargs, :time_unit, :s) == :ms ? "Time (ms)" : "Time (s)")
    ylabel = get(kwargs, :ylabel, "Channels")

    fig = _eegfun_figure(size = (850, 600), title = window_title, figure_padding = plot_kwargs[:figure_padding])
    ax = Axis(fig[1, 1], xlabel = xlabel, ylabel = ylabel, xgridvisible = false, ygridvisible = false)

    plot_stat_heatmap!(fig, ax, result; sort_channels = sort_channels, kwargs...)

    if !isempty(plot_kwargs[:figure_title])
        Label(fig[0, :], plot_kwargs[:figure_title], fontsize = plot_kwargs[:figure_title_fontsize], font = :bold, tellwidth = false)
    end
    plot_kwargs[:display_plot] && _display_figure(fig)
    return (fig = fig, axes = [ax])
end

"""
    plot_stat_heatmap(result::LmmStatsResult; coef = 2, cluster_thresh::Real = 2.0, threshold_p = nothing, sort_channels = :none, kwargs...)

Plot a 2D spatiotemporal heatmap (`Channels × Time`) of test statistics for a Linear Mixed-Effects Model predictor.
Supports `sort_channels = :none`, `:posterior_anterior`, `:anterior_posterior`, or an explicit `Vector{Symbol}`.
"""
function plot_stat_heatmap(
    result::LmmStatsResult;
    coef = 2,
    coef_idx::Union{Nothing,Int} = nothing,
    cluster_thresh::Real = 2.0,
    threshold_p = nothing,
    sort_channels = :none,
    kwargs...,
)
    c_idx = _resolve_lmm_coef_idx(result, something(coef_idx, coef))
    plot_kwargs = _merge_plot_kwargs(PLOT_ERP_KWARGS, kwargs; validate = false)
    coef_name = result.coefficients[c_idx]
    window_title = get(kwargs, :window_title, "LMM Heatmap: $(coef_name)")
    xlabel_def = get(kwargs, :time_unit, :s) == :ms ? "Time (ms)" : "Time (s)"
    xlabel = get(kwargs, :xlabel, xlabel_def)
    ylabel = get(kwargs, :ylabel, "Channels")
    title_str = get(kwargs, :plot_title, "LMM Heatmap: $(coef_name)")

    fig = _eegfun_figure(size = (900, 600), title = window_title, figure_padding = plot_kwargs[:figure_padding])
    ax = Axis(fig[1, 1], xlabel = xlabel, ylabel = ylabel, title = title_str, xgridvisible = false, ygridvisible = false)

    plot_stat_heatmap!(
        fig,
        ax,
        result;
        coef_idx = c_idx,
        cluster_thresh = cluster_thresh,
        threshold_p = threshold_p,
        sort_channels = sort_channels,
        kwargs...,
    )

    if !isempty(plot_kwargs[:figure_title])
        Label(fig[0, :], plot_kwargs[:figure_title], fontsize = plot_kwargs[:figure_title_fontsize], font = :bold, tellwidth = false)
    end

    plot_kwargs[:display_plot] && _display_figure(fig)
    return (fig = fig, axes = [ax])
end

"""
    plot_stat_heatmap!(fig, ax, result::StatsResult; sort_channels = :none, kwargs...)

Mutating variant of `plot_stat_heatmap` to draw a 2D statistical heatmap into an existing `Axis`,
preserving caller-configured `Axis` styling unless explicitly overridden.
"""
function plot_stat_heatmap!(fig::Union{Figure,Nothing}, ax::Axis, result::StatsResult; sort_channels = :none, kwargs...)
    t_values = result.stat_matrix.t
    has_masks = hasproperty(result, :masks) && !isnothing(result.masks)
    mask = has_masks ? (result.masks.positive .| result.masks.negative) : trues(size(t_values))
    layout = isempty(result.data) ? nothing : result.data[1].layout
    return _plot_stat_heatmap_core!(
        fig,
        ax,
        result.time_points,
        result.electrodes,
        t_values,
        mask;
        layout = layout,
        sort_channels = sort_channels,
        kwargs...,
    )
end

"""
    plot_stat_heatmap!(fig, ax, result::LmmStatsResult; coef = 2, cluster_thresh::Real = 2.0, threshold_p = nothing, sort_channels = :none, kwargs...)

Mutating variant of `plot_stat_heatmap` for `LmmStatsResult`, preserving caller-configured `Axis` styling.
"""
function plot_stat_heatmap!(
    fig::Union{Figure,Nothing},
    ax::Axis,
    result::LmmStatsResult;
    coef = 2,
    coef_idx::Union{Nothing,Int} = nothing,
    cluster_thresh::Real = 2.0,
    threshold_p = nothing,
    sort_channels = :none,
    kwargs...,
)
    c_idx = _resolve_lmm_coef_idx(result, something(coef_idx, coef))
    time_points = result.time_points
    electrodes = result.channels
    t_values = Matrix{Float64}(_lmm_stat_slice(result, c_idx))

    # threshold_p masks on the corrected p-values when permutation inference was run, otherwise on
    # the uncorrected p-values (never silently mixing the two)
    mask = if !isnothing(threshold_p)
        p = (!isnothing(result.p_corrected) && c_idx in result.tested) ? result.p_corrected : result.p_parametric
        p[:, :, c_idx] .<= threshold_p
    else
        abs.(t_values) .>= cluster_thresh
    end

    return _plot_stat_heatmap_core!(
        fig,
        ax,
        time_points,
        electrodes,
        t_values,
        mask;
        layout = result.layout,
        sort_channels = sort_channels,
        kwargs...,
    )
end

######################################
######### Internal Functions #########
######################################

function _plot_erp_stats_channel!(
    ax::Axis,
    result::StatsResult,
    channel_idx::Int,
    channel_sym::Symbol,
    cond_indices::Vector{Int};
    plot_erp::Bool = true,
    plot_difference::Bool = false,
    plot_tvalues::Bool = false,
    plot_significance::Bool = false,
    plot_critical_t::Bool = false,
    plot_se::Bool = false,
    colors::Vector = Any[:blue, :red, :black, :purple],
    difference_offset::Real = 0.0,
    significance_position::Union{Symbol,Real} = :auto,
    significance_color = (:gray, 0.6),
    linewidth = 2,
    legend_labels::Vector = [],
    add_labels::Bool = true,
)
    time_points = result.time_points
    t_values = @view result.stat_matrix.t[channel_idx, :]
    lw = _resolve_theme_linewidth(ax, linewidth, 2)

    cond_A_erp = result.data[1]
    cond_B_erp = result.data[2]
    channel_sym ∉ cond_A_erp && @minimal_error("Channel $channel_sym not found in result data")
    cond_A_avg = cond_A_erp.data[!, channel_sym]
    cond_B_avg = cond_B_erp.data[!, channel_sym]
    erp_time_points = cond_A_erp.data[!, :time]

    critical_t_pos = nothing
    critical_t_neg = nothing
    if plot_critical_t && plot_tvalues
        crit = result.critical_t
        tail_sym = result.test_info.tail
        n_tp = length(time_points)
        if crit isa Real
            c_abs = abs(Float64(crit))
            tail_sym != :left && (critical_t_pos = fill(c_abs, n_tp))
            tail_sym != :right && (critical_t_neg = fill(-c_abs, n_tp))
        elseif crit isa Tuple{<:Real,<:Real}
            tail_sym != :left && (critical_t_pos = fill(Float64(crit[1]), n_tp))
            tail_sym != :right && (critical_t_neg = fill(Float64(crit[2]), n_tp))
        elseif crit isa Tuple{<:AbstractMatrix,<:AbstractMatrix}
            tail_sym != :left && (critical_t_pos = Float64.(@view crit[1][channel_idx, :]))
            tail_sym != :right && (critical_t_neg = Float64.(@view crit[2][channel_idx, :]))
        elseif crit isa AbstractMatrix
            c_vec = abs.(Float64.(@view crit[channel_idx, :]))
            tail_sym != :left && (critical_t_pos = c_vec)
            tail_sym != :right && (critical_t_neg = .-c_vec)
        end
    end

    if plot_erp
        for (i, orig_idx) in enumerate(cond_indices)
            erp = result.data[orig_idx]
            erp_name = (isempty(legend_labels) || i > length(legend_labels)) ? erp.condition_name : legend_labels[i]
            erp_avg = erp.data[!, channel_sym]
            lines!(ax, erp_time_points, erp_avg, color = colors[i], linewidth = lw, label = add_labels ? erp_name : nothing)
            if plot_se && (orig_idx == 1 || orig_idx == 2)
                se_mat = orig_idx == 1 ? result.se_cond1 : result.se_cond2
                se_data = @view se_mat[channel_idx, :]
                band!(ax, erp_time_points, erp_avg .- se_data, erp_avg .+ se_data, color = (colors[i], 0.15))
            end
        end
    end

    diff_wave_plot = nothing
    if plot_difference || plot_significance
        diff_wave = cond_A_avg .- cond_B_avg
        diff_wave_plot = difference_offset != 0.0 && plot_difference ? (diff_wave .+ difference_offset) : diff_wave
    end

    if plot_difference
        diff_label = if difference_offset != 0.0
            hlines!(ax, [difference_offset], color = (:gray, 0.7), linewidth = 1)
            text!(
                ax,
                erp_time_points[end] * 0.98,
                difference_offset,
                text = "0 μV",
                align = (:right, :center),
                color = :gray,
                fontsize = 18,
            )
            "Difference (offset=$(difference_offset))"
        else
            length(legend_labels) >= 3 ? legend_labels[3] : "Difference"
        end
        lines!(ax, erp_time_points, diff_wave_plot, color = colors[3], linewidth = lw, label = add_labels ? diff_label : nothing)
        if plot_se
            se_diff_channel = @view result.se_diff[channel_idx, :]
            band!(
                ax,
                erp_time_points,
                diff_wave_plot .- se_diff_channel,
                diff_wave_plot .+ se_diff_channel,
                color = (colors[3], 0.15),
                label = "±1 SEM",
            )
        end
    end

    plot_tvalues && lines!(ax, time_points, t_values, color = colors[4], linewidth = lw, label = "t-statistic")

    if plot_significance
        sig_pos = @view result.masks.positive[channel_idx, :]
        sig_neg = @view result.masks.negative[channel_idx, :]
        if any(sig_pos) || any(sig_neg)
            sig_regions = _find_continuous_regions(sig_pos .| sig_neg, time_points)
            bar_y, bar_height = _compute_significance_position(
                significance_position,
                plot_erp,
                plot_difference,
                plot_tvalues,
                cond_A_avg,
                cond_B_avg,
                diff_wave_plot,
                t_values,
            )
            for (t_start, t_end) in sig_regions
                poly!(
                    ax,
                    Point2f[
                        Point2f(t_start, bar_y),
                        Point2f(t_end, bar_y),
                        Point2f(t_end, bar_y + bar_height),
                        Point2f(t_start, bar_y + bar_height),
                    ],
                    color = significance_color,
                    strokewidth = 0,
                )
            end
        end
    end

    if plot_critical_t && plot_tvalues && !isnothing(critical_t_pos)
        any(!isnan, critical_t_pos) &&
            lines!(ax, time_points, critical_t_pos, color = :grey, linewidth = lw, linestyle = :dashdot, label = "Critical t+")
        !isnothing(critical_t_neg) &&
            any(!isnan, critical_t_neg) &&
            lines!(ax, time_points, critical_t_neg, color = :grey, linewidth = lw, linestyle = :dashdot, label = "Critical t-")
    end

    return nothing
end

function _nonnan_extrema(v::AbstractVector)
    lo = Inf
    hi = -Inf
    @inbounds for x in v
        val = Float64(x)
        if !isnan(val)
            val < lo && (lo = val)
            val > hi && (hi = val)
        end
    end
    return lo <= hi ? (lo, hi) : (0.0, 1.0)
end

function _amp_extrema(plot_erp::Bool, plot_difference::Bool, cond_A_avg, cond_B_avg, diff_wave_plot)
    if plot_erp
        a_min, a_max = extrema(cond_A_avg)
        b_min, b_max = extrema(cond_B_avg)
        return min(a_min, b_min), max(a_max, b_max)
    elseif plot_difference && !isnothing(diff_wave_plot)
        return extrema(diff_wave_plot)
    end
    return 0.0, 0.0
end

function _compute_significance_position(position, plot_erp, plot_difference, plot_tvalues, cond_A_avg, cond_B_avg, diff_wave_plot, t_values)
    data_range, data_min = if plot_tvalues && !plot_difference && !plot_erp
        t_min, t_max = _nonnan_extrema(t_values)
        t_max - t_min, t_min
    elseif plot_erp || plot_difference
        amp_min, amp_max = _amp_extrema(plot_erp, plot_difference, cond_A_avg, cond_B_avg, diff_wave_plot)
        amp_max - amp_min, amp_min
    else
        1.0, 0.0
    end

    bar_height = data_range * 0.05
    bar_height ≈ 0.0 && (bar_height = 0.05)

    bar_y = if position isa Real
        Float64(position)
    elseif position == :zero
        -bar_height / 2
    elseif position == :bottom
        data_min - data_range * 0.05
    elseif plot_erp || plot_difference
        amp_min, amp_max = _amp_extrema(plot_erp, plot_difference, cond_A_avg, cond_B_avg, diff_wave_plot)
        amp_min <= 0.0 <= amp_max ? (-bar_height / 2) : (amp_min - data_range * 0.05)
    else
        data_min - data_range * 0.05
    end
    return bar_y, bar_height
end

function _max_abs_nonnan(A::AbstractArray)
    m = 0.0
    @inbounds for x in A
        v = abs(Float64(x))
        if !isnan(v) && v > m
            m = v
        end
    end
    return m ≈ 0.0 ? 1.0 : m
end

function _transpose_f32(t_values::AbstractMatrix{<:Real})
    n_chans, n_times = size(t_values)
    out = Matrix{Float32}(undef, n_times, n_chans)
    @inbounds for c = 1:n_chans, t = 1:n_times
        out[t, c] = Float32(t_values[c, t])
    end
    return out
end

function _transpose_masked_f32(t_values::AbstractMatrix{<:Real}, mask::AbstractMatrix{Bool})
    n_chans, n_times = size(t_values)
    out = Matrix{Float32}(undef, n_times, n_chans)
    @inbounds for c = 1:n_chans, t = 1:n_times
        out[t, c] = mask[c, t] ? Float32(t_values[c, t]) : NaN32
    end
    return out
end

function _resolve_heatmap_channel_order(electrodes::AbstractVector{Symbol}, layout::Union{Layout,Nothing}, sort_channels)::Vector{Int}
    n = length(electrodes)
    sort_channels === :none && return collect(1:n)
    if sort_channels === :posterior_anterior || sort_channels === :anterior_posterior
        if isnothing(layout) ||
           !(has_valid_coordinates(layout) || (has_2d_coords(layout) && (_any_nonzero(layout.data.x2) || _any_nonzero(layout.data.y2))))
            @minimal_error("sort_channels = :$sort_channels requires a Layout with valid spatial coordinates.")
        end
        lay = _with_2d_coords(layout)
        lbls = lay.data.label
        x2 = lay.data.x2
        y2 = lay.data.y2
        coord_map = Dict{Symbol,Tuple{Float64,Float64}}(Symbol(lbls[i]) => (Float64(x2[i]), Float64(y2[i])) for i in eachindex(lbls))
        missing_chs = Symbol[ch for ch in electrodes if !haskey(coord_map, ch)]
        !isempty(missing_chs) && @minimal_warning("Channels missing from layout coordinates placed at end: $(missing_chs)")
        sign_y = sort_channels === :posterior_anterior ? 1.0 : -1.0
        return sort(collect(1:n); by = i -> begin
            ch = electrodes[i]
            if haskey(coord_map, ch)
                x, y = coord_map[ch]
                (0, round(sign_y * y; digits = 5), x)
            else
                (1, Inf, Float64(i))
            end
        end)
    elseif sort_channels isa AbstractVector{<:Union{Symbol,AbstractString}}
        req = unique(Symbol.(sort_channels))
        elec_idx = Dict{Symbol,Int}(ch => i for (i, ch) in enumerate(electrodes))
        missing_chs = Symbol[ch for ch in req if !haskey(elec_idx, ch)]
        !isempty(missing_chs) && @minimal_warning("Channels in sort_channels not found in result: $(missing_chs)")
        perm = Int[elec_idx[ch] for ch in req if haskey(elec_idx, ch)]
        isempty(perm) && @minimal_error("No channels in sort_channels matched result electrodes: $(electrodes)")
        return perm
    else
        @minimal_error(
            "sort_channels must be :none, :posterior_anterior, :anterior_posterior, or a Vector{Symbol}, got: $(repr(sort_channels))",
        )
    end
end

function _plot_stat_heatmap_core!(
    fig::Union{Figure,Nothing},
    ax::Axis,
    time_points::AbstractVector{<:Real},
    electrodes::AbstractVector,
    t_values::AbstractMatrix{<:Real},
    mask::AbstractMatrix{Bool};
    layout::Union{Layout,Nothing} = nothing,
    sort_channels = :none,
    kwargs...,
)
    plot_kwargs = _merge_plot_kwargs(PLOT_ERP_KWARGS, kwargs; validate = false)

    elec_syms = electrodes isa Vector{Symbol} ? electrodes : Symbol.(electrodes)
    perm = _resolve_heatmap_channel_order(elec_syms, layout, sort_channels)
    if perm != 1:length(elec_syms)
        elec_syms = elec_syms[perm]
        t_values = t_values[perm, :]
        mask = mask[perm, :]
    end

    time_unit = get(kwargs, :time_unit, :s)
    t_scale = time_unit == :ms ? 1000.0 : 1.0
    x_times = time_points .* t_scale

    n_chans = length(elec_syms)
    pop!(plot_kwargs, :time_unit, nothing)

    if !haskey(kwargs, :yticks) && ax.yticks[] === Makie.automatic
        if n_chans > 40
            step = max(1, div(n_chans, 14))
            y_indices = [1; step:step:n_chans]
            ax.yticks = (y_indices, ["$(i): $(elec_syms[i])" for i in y_indices])
            ax.yminorticks = IntervalsBetween(step)
            ax.yminorticksvisible = true
        else
            ax.yticks = (1:n_chans, String.(elec_syms))
        end
    end

    baseline_window = get(kwargs, :baseline_window, nothing)
    if !isnothing(baseline_window)
        vspan!(ax, baseline_window[1] * t_scale, baseline_window[2] * t_scale, color = (:gray85, 0.25))
        vlines!(ax, [0.0], color = (:black, 0.75), linestyle = :solid, linewidth = 1.2)
    end

    max_t = _max_abs_nonnan(t_values)
    cmap = _resolve_theme_colormap(ax, get(kwargs, :colormap, :coolwarm))
    clims = something(get(kwargs, :colorrange, nothing), (-max_t, max_t))
    alpha_subdued = get(kwargs, :alpha_subdued, 0.20)
    mask_style = get(kwargs, :mask_style, :alpha)

    hm = if mask_style == :alpha
        heatmap!(ax, x_times, 1:n_chans, _transpose_f32(t_values), colormap = cmap, colorrange = clims, alpha = alpha_subdued)
        heatmap!(
            ax,
            x_times,
            1:n_chans,
            _transpose_masked_f32(t_values, mask),
            colormap = cmap,
            colorrange = clims,
            nan_color = :transparent,
        )
    elseif mask_style == :hide
        heatmap!(ax, x_times, 1:n_chans, _transpose_masked_f32(t_values, mask), colormap = cmap, colorrange = clims, nan_color = :transparent)
    elseif mask_style == :contour
        h = heatmap!(ax, x_times, 1:n_chans, _transpose_f32(t_values), colormap = cmap, colorrange = clims)
        any(mask) && contour!(ax, x_times, 1:n_chans, _transpose_f32(mask), levels = [0.5], color = :black, linewidth = 1.8)
        h
    else
        heatmap!(ax, x_times, 1:n_chans, _transpose_f32(t_values), colormap = cmap, colorrange = clims)
    end

    cur_lims = ax.limits[]
    has_user_xlim =
        (cur_lims isa Tuple{Any,Any} && !isnothing(cur_lims[1])) ||
        (cur_lims isa NTuple{4,Any} && (!isnothing(cur_lims[1]) || !isnothing(cur_lims[2])))
    has_user_ylim =
        (cur_lims isa Tuple{Any,Any} && !isnothing(cur_lims[2])) ||
        (cur_lims isa NTuple{4,Any} && (!isnothing(cur_lims[3]) || !isnothing(cur_lims[4])))
    !haskey(kwargs, :xlim) && !has_user_xlim && xlims!(ax, extrema(x_times))
    !haskey(kwargs, :ylim) && !has_user_ylim && ylims!(ax, 0.5, n_chans + 0.5)

    if get(kwargs, :colorbar_plot, true) && !isnothing(fig)
        Colorbar(fig[1, 2], hm, label = get(kwargs, :colorbar_label, "t-value"))
    end

    _apply_explicit_axis_properties!(ax, kwargs, plot_kwargs; apply_time_unit_formatter = false)
    return (hm = hm, ax = ax)
end

function _lmm_to_analytic_result(result::LmmStatsResult, coef_idx::Int, alpha_f::Float64)::AnalyticResult
    n_electrodes = length(result.channels)
    n_time_points = length(result.time_points)
    coef_str = result.coefficients[coef_idx]
    inf = result.inference

    z_mat = Matrix{Float64}(result.z_values[:, :, coef_idx])
    p_mat = Matrix{Float64}(result.p_parametric[:, :, coef_idx])
    se_mat = Matrix{Float64}(result.se[:, :, coef_idx])
    bad = result.fit_status .> 0x01
    mask_pos = BitMatrix(.!bad .& .!isnan.(p_mat) .& (p_mat .<= alpha_f) .& (z_mat .> 0.0))
    mask_neg = BitMatrix(.!bad .& .!isnan.(p_mat) .& (p_mat .<= alpha_f) .& (z_mat .< 0.0))

    df_coef = (haskey(inf, :df_parametric) && coef_idx <= length(inf.df_parametric)) ? Float64(inf.df_parametric[coef_idx]) : Inf
    crit_t =
        (isfinite(df_coef) && df_coef > 0.0) ? _critical_t_scalar(df_coef, alpha_f, :both) :
        Distributions.quantile(Distributions.Normal(), 1.0 - alpha_f / 2.0)

    df_beta = DataFrame(:time => copy(result.time_points))
    df_zero = DataFrame(:time => copy(result.time_points))
    for (ch_i, ch) in enumerate(result.channels)
        df_beta[!, ch] = Float64[result.beta[ch_i, t_i, coef_idx] for t_i = 1:n_time_points]
        df_zero[!, ch] = zeros(Float64, n_time_points)
    end

    fname = result.file
    sr = result.sample_rate
    lay =
        !isnothing(result.layout) ? copy(result.layout) :
        Layout(DataFrame(label = copy(result.channels), inc = zeros(n_electrodes), azi = zeros(n_electrodes)), nothing, nothing, nothing)
    ainfo = !isnothing(result.analysis_info) ? copy(result.analysis_info) : AnalysisInfo(sample_rate = sr)
    n_ep = get(inf, :n_obs, 0)

    erp_beta = ErpData(fname, coef_idx, coef_str, df_beta, lay, sr, ainfo, n_ep)
    erp_zero = ErpData(fname, 0, "0", df_zero, copy(lay), sr, copy(ainfo), n_ep)
    test_info = TestInfo(:LMM, df_coef, alpha_f, :both, :none, nothing)
    return AnalyticResult(
        test_info,
        [erp_beta, erp_zero],
        StatMatrix(z_mat, p_mat),
        Masks(mask_pos, mask_neg),
        copy(result.channels),
        copy(result.time_points),
        crit_t,
        se_mat,
        copy(se_mat),
        zeros(n_electrodes, n_time_points),
        copy(se_mat),
    )
end
