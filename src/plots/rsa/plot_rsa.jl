# Plotting functions for Representational Similarity Analysis (RSA) results.

######################################
######### Types & Constants ##########
######################################

const PLOT_RSA_KWARGS = Dict{Symbol,Tuple{Any,String}}(
    # Display parameters
    :display_plot => (true, "Display the plot (true/false)"),
    :figure_title => ("", "Title drawn at the top of the entire figure canvas"),
    :figure_title_fontsize => (24, "Font size for figure title"),
    :figure_padding => ((10, 30, 10, 10), "Padding around entire figure as (left, right, bottom, top) tuple (in pixels)"),
    :interactive => (true, "Enable interactive features (true/false)"),

    # Axis limits and labels
    :xlim => (nothing, "X-axis limits as (min, max) tuple. If nothing, automatically determined"),
    :ylim => (nothing, "Y-axis limits as (min, max) tuple. If nothing, automatically determined"),
    :xlabel => ("Time (s)", "Label for x-axis"),
    :ylabel => (nothing, "Label for y-axis (if nothing, chosen automatically from plot type)"),

    # Title
    :plot_title => (nothing, "Plot title"),
    :show_title => (true, "Show plot title (true/false)"),
    :plot_title_fontsize => (16, "Font size for plot titles"),
    :plot_title_position => (
        nothing,
        "Relative (x, y) coordinates for the plot title (e.g., (0.5, 0.95)). If provided, the title is drawn inside the axis.",
    ),
    :plot_title_align => ((:center, :top), "Alignment of the inner plot title"),

    # Line styling
    :linewidth => (2, "Line width"),
    :color => (nothing, "Single line color override"),
    :colors => (nothing, "Custom colors for condition pairs or models"),
    :linestyle => (nothing, "Line style"),
    :legend => (true, "Show legend (true/false)"),
    :error_alpha => (0.25, "Transparency for mean ± SE ribbon in :mean timecourse mode"),

    # Reference lines & grid
    :add_xy_origin => (true, "Add origin lines at x = 0 and y = 0 (true/false)"),
    :xgrid => (true, "Show x-axis grid on timecourse plots (true/false)"),
    :ygrid => (true, "Show y-axis grid on timecourse plots (true/false)"),

    # Significance bars (model correlations)
    :show_significance => (true, "Show horizontal significance bars when p-values are present (true/false)"),
    :alpha => (0.05, "Significance threshold for model correlation p-values"),
    :significance_position => (:bottom, "Vertical position of significance bars (:bottom, :top, or numeric y value)"),
    :sig_alpha => (0.75, "Transparency for significance bars"),

    # RDM heatmap
    :colormap => (nothing, "Colormap for RDM heatmap (defaults to sequential :Blues)"),
    :colorrange => (nothing, "Color scale limits as (min, max) tuple for RDM heatmap"),
    :colorbar_plot => (true, "Show colorbar for RDM heatmap (true/false)"),
    :annotate => (nothing, "Annotate RDM cells with numeric values (nothing = auto for <= 10 conditions)"),
    :plot_type => (nothing, "Plot type for plot_rsa (:rdm, :timecourse, or :correlations)"),
)

######################################
########### User Functions ###########
######################################

"""
    plot_rdm_heatmap(rsa_data::RsaData; time_point = nothing, kwargs...)

Plot Representational Dissimilarity Matrix (RDM) as a heatmap with the zero diagonal
running top-left to bottom-right (`yreversed = true`) and a sequential default colormap (`:Blues`).

# Arguments
- `rsa_data::RsaData`: RSA results
- `time_point`: Time point(s) to plot:
  - `nothing`: Average RDM across all time points
  - `Real` (e.g., `0.3`): Single time point in seconds (closest sample)
  - `Int` (e.g., `50`): Single time point index
  - `AbstractVector` (e.g., `[0.1, 0.25, 0.4, 0.55]`): Multi-panel RDM grid with shared color scale

$(_generate_kwargs_doc(PLOT_RSA_KWARGS))

# Examples
```julia
plot_rdm_heatmap(rsa_result)
plot_rdm_heatmap(rsa_result; time_point = 0.3)
plot_rdm_heatmap(rsa_result; time_point = [0.1, 0.25, 0.4, 0.55])
```
"""
function plot_rdm_heatmap(rsa_data::RsaData; time_point::Union{Real,AbstractVector{<:Real},Nothing} = nothing, kwargs...)
    plot_kwargs = _merge_plot_kwargs(PLOT_RSA_KWARGS, kwargs)
    n_conditions = length(rsa_data.condition_names)
    n_times = length(rsa_data.times)

    slices, labels = _resolve_rdm_slices(rsa_data, time_point, n_times)
    n_panels = length(slices)
    cmap_val = isnothing(plot_kwargs[:colormap]) ? :Blues : plot_kwargs[:colormap]
    cr_val = isnothing(plot_kwargs[:colorrange]) ? _rdm_auto_colorrange(slices) : Float64.(plot_kwargs[:colorrange])
    show_ann = isnothing(plot_kwargs[:annotate]) ? (n_conditions <= 10) : Bool(plot_kwargs[:annotate])
    rotate_x = n_conditions > 6 || any(s -> length(s) > 8, rsa_data.condition_names)
    cb_label = _rsa_dissimilarity_label(rsa_data.dissimilarity_measure)

    rows, cols = n_panels == 1 ? (1, 1) : _best_rect(n_panels)
    fig_size = n_panels == 1 ? (650, 600) : (max(750, cols * 310 + 90), max(380, rows * 310 + 50))
    fig = _eegfun_figure(size = fig_size, figure_padding = plot_kwargs[:figure_padding])

    axes = Axis[]
    last_hm = nothing
    for (idx, (rdm_mat, t_label)) in enumerate(zip(slices, labels))
        row = fld(idx - 1, cols) + 1
        col = mod(idx - 1, cols) + 1

        default_t = n_panels == 1 ? "RDM at $t_label" : t_label
        title_str = n_panels == 1 ? _rsa_title(plot_kwargs, default_t) : (plot_kwargs[:show_title] ? default_t : "")

        is_bottom = row == rows || (idx + cols > n_panels)
        ax = Axis(
            fig[row, col],
            title = title_str,
            titlesize = plot_kwargs[:plot_title_fontsize],
            xlabel = is_bottom ? "Condition" : "",
            ylabel = col == 1 ? "Condition" : "",
            xgridvisible = false,
            ygridvisible = false,
            yreversed = true,
            aspect = DataAspect(),
            xticklabelrotation = rotate_x ? pi / 4 : 0.0,
        )
        ax.xticks = (1:n_conditions, rsa_data.condition_names)
        ax.yticks = (1:n_conditions, rsa_data.condition_names)
        !is_bottom && (ax.xticklabelsvisible = false)
        col != 1 && (ax.yticklabelsvisible = false)

        last_hm = heatmap!(ax, 1:n_conditions, 1:n_conditions, permutedims(rdm_mat), colormap = cmap_val, colorrange = cr_val)

        if show_ann
            _annotate_rdm_cells!(ax, rdm_mat, cmap_val, cr_val, n_panels > 1 ? 10 : 12)
        end

        _draw_inner_title_if_requested!(ax; plot_kwargs...)
        push!(axes, ax)
    end

    if plot_kwargs[:colorbar_plot] && !isnothing(last_hm)
        Colorbar(fig[1:rows, cols+1], last_hm; label = cb_label)
    end

    if n_panels > 1 && isempty(plot_kwargs[:figure_title]) && !isnothing(plot_kwargs[:plot_title]) && plot_kwargs[:show_title]
        plot_kwargs[:figure_title] = plot_kwargs[:plot_title]
    end

    _finalize_rsa_figure!(fig, plot_kwargs, "RSA — RDM Heatmap")
    return (fig = fig, axes = axes)
end

"""
    plot_rdm_timecourse(rsa_data::RsaData; condition_pairs = :all, kwargs...)

Plot pairwise dissimilarity over time, or the mean dissimilarity ± SE across all condition pairs.

# Arguments
- `rsa_data::RsaData`: RSA results
- `condition_pairs`: Which condition pairs to display:
  - `:all` / `:upper` (default): All unique upper-triangle pairs
  - `:mean`: Mean off-diagonal dissimilarity with ± SE shaded ribbon across pairs
  - `Vector{Tuple{Int,Int}}`: Specific condition index pairs, e.g., `[(1, 2), (1, 3)]`

$(_generate_kwargs_doc(PLOT_RSA_KWARGS))

# Examples
```julia
plot_rdm_timecourse(rsa_result)
plot_rdm_timecourse(rsa_result; condition_pairs = :mean)
plot_rdm_timecourse(rsa_result; condition_pairs = [(1, 2), (1, 3)])
```
"""
function plot_rdm_timecourse(rsa_data::RsaData; condition_pairs::Union{Vector{Tuple{Int,Int}},Symbol,Nothing} = :all, kwargs...)
    plot_kwargs = _merge_plot_kwargs(PLOT_RSA_KWARGS, kwargs)
    n_conditions = length(rsa_data.condition_names)
    times = rsa_data.times
    all_pairs = [(i, j) for i = 1:n_conditions for j = (i+1):n_conditions]

    is_mean_mode = condition_pairs === :mean
    pairs = if is_mean_mode || isnothing(condition_pairs) || condition_pairs === :all || condition_pairs === :upper
        all_pairs
    else
        for (i, j) in condition_pairs
            (i < 1 || i > n_conditions || j < 1 || j > n_conditions) &&
                @minimal_error("Invalid condition pair ($i, $j). Conditions range from 1 to $n_conditions")
        end
        condition_pairs
    end

    ylabel_str = isnothing(plot_kwargs[:ylabel]) ? _rsa_dissimilarity_label(rsa_data.dissimilarity_measure) : plot_kwargs[:ylabel]
    fig = _eegfun_figure(size = (800, 550), figure_padding = plot_kwargs[:figure_padding])
    ax = Axis(
        fig[1, 1],
        title = _rsa_title(plot_kwargs, is_mean_mode ? "Mean RDM Dissimilarity" : "RDM Timecourse"),
        titlesize = plot_kwargs[:plot_title_fontsize],
        xlabel = plot_kwargs[:xlabel],
        ylabel = ylabel_str,
        xgridvisible = plot_kwargs[:xgrid],
        ygridvisible = plot_kwargs[:ygrid],
    )

    xlim_val = plot_kwargs[:xlim]
    x_bounds = isnothing(xlim_val) ? (times[1], times[end]) : Float64.(xlim_val)
    xlims!(ax, x_bounds)
    !isnothing(plot_kwargs[:ylim]) && ylims!(ax, plot_kwargs[:ylim])

    plot_kwargs[:add_xy_origin] && _add_rsa_origin_lines!(ax, x_bounds)

    colors = !isnothing(plot_kwargs[:colors]) ? plot_kwargs[:colors] : plot_kwargs[:color]
    line_style = isnothing(plot_kwargs[:linestyle]) ? :solid : plot_kwargs[:linestyle]
    lw = plot_kwargs[:linewidth]

    if is_mean_mode && !isempty(pairs)
        n_t = length(times)
        n_p = length(pairs)
        pair_mat = Matrix{Float64}(undef, n_t, n_p)
        @inbounds for (k, (i, j)) in enumerate(pairs)
            pair_mat[:, k] .= @view rsa_data.rdm[:, i, j]
        end
        mean_d = vec(mean(pair_mat, dims = 2))
        se_d = n_p > 1 ? vec(std(pair_mat, dims = 2)) ./ sqrt(n_p) : zeros(Float64, n_t)
        c = _rsa_series_color(colors, 1)
        n_p > 1 && band!(ax, times, mean_d .- se_d, mean_d .+ se_d, color = (c, plot_kwargs[:error_alpha]))
        lines!(ax, times, mean_d, color = c, linewidth = lw, linestyle = line_style, label = "Mean (n = $n_p pairs)")
        plot_kwargs[:legend] && axislegend(ax, position = :rt)
    else
        for (pair_idx, (i, j)) in enumerate(pairs)
            lines!(
                ax,
                times,
                @view(rsa_data.rdm[:, i, j]),
                color = _rsa_series_color(colors, pair_idx),
                linewidth = lw,
                linestyle = line_style,
                label = "$(rsa_data.condition_names[i]) vs $(rsa_data.condition_names[j])",
            )
        end
        if plot_kwargs[:legend] && !isempty(pairs) && (length(pairs) <= 10 || haskey(kwargs, :legend))
            axislegend(ax, position = :rt)
        end
    end

    _draw_inner_title_if_requested!(ax; plot_kwargs...)
    _finalize_rsa_figure!(fig, plot_kwargs, "RSA — Dissimilarity Timecourse")
    return (fig = fig, axes = [ax])
end

"""
    plot_model_correlations(rsa_data::RsaData; kwargs...)

Plot model RDM correlations over time with optional noise ceiling band and
contiguous horizontal significance bars (matching `plot_decoding`).

# Arguments
- `rsa_data::RsaData`: RSA results containing `model_correlations` from `compare_models`

$(_generate_kwargs_doc(PLOT_RSA_KWARGS))

# Examples
```julia
plot_model_correlations(rsa_result)
plot_model_correlations(rsa_result; colors = [:steelblue, :firebrick], plot_title = "Model Comparison")
```
"""
function plot_model_correlations(rsa_data::RsaData; kwargs...)
    (isnothing(rsa_data.model_correlations) || isnothing(rsa_data.model_names)) &&
        @minimal_error("RSA data does not contain model correlations. Run compare_models() first.")

    plot_kwargs = _merge_plot_kwargs(PLOT_RSA_KWARGS, kwargs)
    times = rsa_data.times
    correlations = rsa_data.model_correlations
    model_names = rsa_data.model_names
    n_models = length(model_names)
    p_values = rsa_data.p_values
    alpha_thresh = Float64(plot_kwargs[:alpha])
    show_sig = Bool(plot_kwargs[:show_significance]) && !isnothing(p_values)

    sig_masks = if show_sig
        [BitVector((!isnan(v) && v < alpha_thresh) for v in @view(p_values[:, m])) for m = 1:n_models]
    else
        BitVector[]
    end
    n_sig_models = count(any, sig_masks)

    ylabel_str = isnothing(plot_kwargs[:ylabel]) ? "Correlation" : plot_kwargs[:ylabel]
    fig = _eegfun_figure(size = (800, 550), figure_padding = plot_kwargs[:figure_padding])
    ax = Axis(
        fig[1, 1],
        title = _rsa_title(plot_kwargs, "Model Correlations"),
        titlesize = plot_kwargs[:plot_title_fontsize],
        xlabel = plot_kwargs[:xlabel],
        ylabel = ylabel_str,
        xgridvisible = plot_kwargs[:xgrid],
        ygridvisible = plot_kwargs[:ygrid],
    )

    xlim_val = plot_kwargs[:xlim]
    x_bounds = isnothing(xlim_val) ? (times[1], times[end]) : Float64.(xlim_val)
    xlims!(ax, x_bounds)

    nc = rsa_data.noise_ceiling
    y_min, y_max = _rsa_model_ylim(correlations, nc, plot_kwargs[:ylim], n_sig_models, plot_kwargs[:significance_position])
    ylims!(ax, (y_min, y_max))

    plot_kwargs[:add_xy_origin] && _add_rsa_origin_lines!(ax, x_bounds)

    if !isnothing(nc) && length(nc.lower_bound) == length(times) && length(nc.upper_bound) == length(times)
        band!(ax, times, nc.lower_bound, nc.upper_bound, color = (:gray, 0.22), label = "Noise Ceiling")
        lines!(ax, times, nc.lower_bound, color = (:gray45, 0.55), linewidth = 1, linestyle = :dot)
        lines!(ax, times, nc.upper_bound, color = (:gray45, 0.55), linewidth = 1, linestyle = :dot)
    end

    colors = !isnothing(plot_kwargs[:colors]) ? plot_kwargs[:colors] : plot_kwargs[:color]
    line_style = isnothing(plot_kwargs[:linestyle]) ? :solid : plot_kwargs[:linestyle]
    lw = plot_kwargs[:linewidth]
    sig_alpha = Float64(plot_kwargs[:sig_alpha])
    sig_pos = plot_kwargs[:significance_position]

    y_range = max(y_max - y_min, 0.1)
    bar_h = 0.018 * y_range
    bar_step = 0.026 * y_range
    sig_slot = 0

    for (model_idx, model_name) in enumerate(model_names)
        model_color = _rsa_series_color(colors, model_idx)
        corr_col = @view correlations[:, model_idx]
        lines!(ax, times, corr_col, color = model_color, linewidth = lw, linestyle = line_style, label = model_name)

        if show_sig && any(sig_masks[model_idx])
            bar_y = if sig_pos === :top
                y_max - 0.03 * y_range - sig_slot * bar_step - bar_h
            elseif sig_pos isa Number
                Float64(sig_pos) + sig_slot * bar_step
            else
                y_min + 0.02 * y_range + sig_slot * bar_step
            end
            for (t_start, t_end) in _find_continuous_regions(sig_masks[model_idx], times)
                poly!(ax, Rect(t_start, bar_y, t_end - t_start, bar_h), color = (model_color, sig_alpha), strokewidth = 0)
            end
            sig_slot += 1
        end
    end

    (plot_kwargs[:legend] && n_models > 0) && axislegend(ax, position = :rt)
    _draw_inner_title_if_requested!(ax; plot_kwargs...)
    _finalize_rsa_figure!(fig, plot_kwargs, "RSA — Model Correlations")
    return (fig = fig, axes = [ax])
end

"""
    plot_rsa(rsa_data::RsaData; kwargs...)
    plot_rsa(filepath::String; input_dir = pwd(), participant_selection = participants(), kwargs...)

Main plotting function for RSA results (in-memory `RsaData` or `.jld2` filepath/pattern).
Plots model correlations when available, or an RDM heatmap at average time otherwise
(`plot_type = :rdm`, `:timecourse`, or `:correlations`).

# Examples
```julia
plot_rsa(rsa_result)
plot_rsa(rsa_result; plot_type = :rdm, time_point = 0.3)
plot_rsa(rsa_result; plot_type = :timecourse, condition_pairs = :mean)
plot_rsa("rsa_results.jld2")
```
"""
function plot_rsa(rsa_data::RsaData; kwargs...)
    plot_type = get(kwargs, :plot_type, nothing)
    if isnothing(plot_type)
        return !isnothing(rsa_data.model_correlations) ? plot_model_correlations(rsa_data; kwargs...) :
               plot_rdm_heatmap(rsa_data; kwargs...)
    elseif plot_type === :rdm
        return plot_rdm_heatmap(rsa_data; kwargs...)
    elseif plot_type === :timecourse
        return plot_rdm_timecourse(rsa_data; kwargs...)
    elseif plot_type === :correlations
        return plot_model_correlations(rsa_data; kwargs...)
    else
        @minimal_error("Unknown plot_type: $plot_type. Use :rdm, :timecourse, or :correlations")
    end
end

function plot_rsa(filepath::String; input_dir::String = pwd(), participant_selection = participants(), kwargs...)
    return _dispatch_plot_filepath(
        data -> plot_rsa(data; kwargs...),
        filepath;
        input_dir = input_dir,
        participant_selection = participant_selection,
    )
end

######################################
######### Internal Functions #########
######################################

function _rsa_title(plot_kwargs::Dict, default_title::String)
    plot_kwargs[:show_title] || return ""
    title_text = plot_kwargs[:plot_title]
    return isnothing(title_text) ? default_title : title_text
end

@inline function _rsa_series_color(colors, idx::Int)
    if isnothing(colors)
        palette = Makie.wong_colors()
        return palette[mod1(idx, length(palette))]
    end
    colors isa Union{Symbol,String,Makie.Colorant} && return colors
    return colors[mod1(idx, length(colors))]
end

function _rsa_dissimilarity_label(measure::Symbol)
    return measure === :unknown ? "Dissimilarity" : "Dissimilarity ($(measure))"
end

function _add_rsa_origin_lines!(ax::Axis, x_bounds::Tuple{Float64,Float64})
    if x_bounds[1] <= 0.0 <= x_bounds[2]
        vlines!(ax, 0.0, color = :black, linewidth = 1, linestyle = :solid)
    end
    hlines!(ax, 0.0, color = :gray, linewidth = 1, linestyle = :dash)
    return nothing
end

function _resolve_rdm_slices(rsa_data::RsaData, time_point, n_times::Int)
    if isnothing(time_point)
        mat = dropdims(mean(rsa_data.rdm, dims = 1), dims = 1)
        return [mat], ["Average"]
    elseif time_point isa Integer
        (time_point < 1 || time_point > n_times) && @minimal_error("Time point index $time_point out of range [1, $n_times]")
        mat = Matrix{Float64}(@view rsa_data.rdm[time_point, :, :])
        return [mat], ["$(round(rsa_data.times[time_point], digits = 3)) s"]
    elseif time_point isa Real
        time_idx = _find_closest_time_index(rsa_data.times, Float64(time_point))
        mat = Matrix{Float64}(@view rsa_data.rdm[time_idx, :, :])
        return [mat], ["$(round(rsa_data.times[time_idx], digits = 3)) s"]
    else
        isempty(time_point) && @minimal_error("time_point vector cannot be empty")
        slices = Matrix{Float64}[]
        labels = String[]
        for tp in time_point
            idx = if tp isa Integer
                (tp < 1 || tp > n_times) && @minimal_error("Time point index $tp out of range [1, $n_times]")
                Int(tp)
            else
                _find_closest_time_index(rsa_data.times, Float64(tp))
            end
            push!(slices, Matrix{Float64}(@view rsa_data.rdm[idx, :, :]))
            push!(labels, "$(round(Int, rsa_data.times[idx] * 1000)) ms")
        end
        return slices, labels
    end
end

function _rdm_auto_colorrange(slices::Vector{Matrix{Float64}})
    lo = Inf
    hi = -Inf
    for mat in slices
        @inbounds for v in mat
            if isfinite(v)
                lo = min(lo, v)
                hi = max(hi, v)
            end
        end
    end
    isinf(lo) && return (0.0, 1.0)
    lo = min(0.0, lo)
    hi <= lo && return (lo, lo + 1.0)
    return (lo, hi)
end

function _annotate_rdm_cells!(ax::Axis, rdm_mat::AbstractMatrix{<:Real}, cmap, cr_val::Tuple{Float64,Float64}, fontsize::Int)
    n = size(rdm_mat, 1)
    colors = Makie.to_colormap(cmap)
    n_col = length(colors)
    span = cr_val[2] - cr_val[1]
    for i = 1:n, j = 1:n
        val = rdm_mat[i, j]
        isfinite(val) || continue
        t = span > 0 ? clamp((val - cr_val[1]) / span, 0.0, 1.0) : 0.5
        c = colors[clamp(round(Int, 1 + t * (n_col - 1)), 1, n_col)]
        lum = 0.299 * Float64(Makie.Colors.red(c)) + 0.587 * Float64(Makie.Colors.green(c)) + 0.114 * Float64(Makie.Colors.blue(c))
        txt_col = lum > 0.55 ? :black : :white
        text!(ax, j, i, text = string(round(val, digits = 2)), color = txt_col, align = (:center, :center), fontsize = fontsize)
    end
    return nothing
end

function _rsa_model_ylim(correlations::AbstractMatrix{<:Real}, nc, ylim_val, n_sig_models::Int, sig_pos)
    !isnothing(ylim_val) && return (Float64(ylim_val[1]), Float64(ylim_val[2]))

    y_min, y_max = Inf, -Inf
    @inbounds for v in correlations
        if isfinite(v)
            y_min = min(y_min, v)
            y_max = max(y_max, v)
        end
    end
    if !isnothing(nc)
        for v in nc.lower_bound
            isfinite(v) && (y_min = min(y_min, v); y_max = max(y_max, v))
        end
        for v in nc.upper_bound
            isfinite(v) && (y_min = min(y_min, v); y_max = max(y_max, v))
        end
    end
    isinf(y_min) && return (-1.0, 1.0)

    y_range = y_max - y_min
    pad = y_range == 0 ? 0.1 : 0.1 * y_range
    lo = y_min - pad
    hi = y_max + pad

    if n_sig_models > 0
        extra = (0.03 + 0.035 * n_sig_models) * max(hi - lo, 0.1)
        if sig_pos === :top
            hi += extra
        elseif sig_pos === :bottom
            lo -= extra
        end
    end
    return (lo, hi)
end

function _finalize_rsa_figure!(fig::Figure, plot_kwargs::Dict, window_title::String)
    figure_title = plot_kwargs[:figure_title]
    if !isempty(figure_title)
        Label(fig[0, :], figure_title, fontsize = plot_kwargs[:figure_title_fontsize], font = :bold, tellwidth = false)
    end
    _set_window_title(window_title)
    plot_kwargs[:display_plot] && _display_figure(fig)
    _set_window_title("Makie")
    return nothing
end
