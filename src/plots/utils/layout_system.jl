# Single, grid, topographic, and custom multi-axis `PlotLayout` placement engine.

######################################
######### Types & Constants ##########
######################################

const LAYOUT_KWARGS = Dict{Symbol,Tuple{Any,String}}(
    :topo_plot_width => (0.10, "Width of individual plots in topo layout (as fraction of figure width)"),
    :topo_plot_height => (0.10, "Height of individual plots in topo layout (as fraction of figure height)"),
    :topo_scale_pos => ((1.0, 0.0), "Position for scale plot as (halign, valign) in [0, 1] (also accepts [-1, 1] topo coordinates)"),
    :grid_dims => (nothing, "Grid dimensions as (rows, cols) tuple. If nothing, automatically calculated"),
    :grid_rowgap => (10, "Gap between rows in grid layout (in pixels)"),
    :grid_colgap => (10, "Gap between columns in grid layout (in pixels)"),
    :grid_skip_positions => (nothing, "Positions to skip in grid layout as vector of (row, col) tuples, e.g., [(2,1), (2,3)]"),
)

"""
    PlotLayout

Defines how multi-channel axes are arranged inside a Makie `Figure` (`:single`, `:grid`, `:topo`, or `:custom`).

# Fields
- `type::Symbol`: Layout mode (`:single`, `:grid`, `:topo`, or `:custom`)
- `dims::AbstractVector{Int}`: `[rows, cols]` grid dimensions
- `positions::Vector{Tuple{Float64,Float64}}`: Normalized `(x, y)` axis coordinates for `:topo`/`:custom` layouts
- `channels::Vector{Symbol}`: Ordered channel symbols assigned to layout slots
- `metadata::Dict{Symbol,Any}`: Layout sizing, spacing, and scale-bar placement options
"""
struct PlotLayout
    type::Symbol
    dims::Vector{Int}
    positions::Vector{Tuple{Float64,Float64}}
    channels::Vector{Symbol}
    metadata::Dict{Symbol,Any}
end

######################################
########### User Functions ###########
######################################

"""
    create_layout(layout_spec, channels, eeg_layout; kwargs...)

Create a `PlotLayout` object based on `layout_spec` (`:single`, `:grid`, `:topo`, or an existing `PlotLayout`).
"""
function create_layout(layout_spec::Union{Symbol,PlotLayout}, channels::Vector{Symbol}, eeg_layout::Union{Layout,Nothing}; kwargs...)
    layout_spec === :single && return _create_single_layout(channels; kwargs...)
    layout_spec === :grid && return _create_grid_layout(channels; kwargs...)
    layout_spec === :topo && return _create_topo_layout(eeg_layout, channels; kwargs...)
    layout_spec isa PlotLayout && return layout_spec
    @minimal_error "Invalid layout specification: $layout_spec. Must be :single, :grid, :topo, or a PlotLayout object."
end

"""
    create_custom_layout(positions::AbstractVector{<:Tuple{Integer,Integer}}, channels::Vector{Symbol}; kwargs...)
    create_custom_layout(positions::AbstractVector{<:Tuple{Real,Real}}, channels::Vector{Symbol}; kwargs...)

Create a custom `PlotLayout` placing each channel at either:
- explicit positive `(row, col)` integer grid cells (e.g. `[(1, 2), (2, 1), (2, 3)]`), or
- continuous `(x, y)` canvas coordinates (in `[0, 1]` or arbitrary coordinates normalized across channels).
"""
function create_custom_layout(positions::AbstractVector{<:Tuple{Integer,Integer}}, channels::Vector{Symbol}; kwargs...)
    isempty(channels) && @minimal_error("Cannot create custom layout with empty channel list")
    length(positions) == length(channels) ||
        @minimal_error("n positions ($(length(positions))) must match n channels ($(length(channels)))")
    all(p -> p[1] >= 1 && p[2] >= 1, positions) ||
        @minimal_error("Grid positions must be positive (row, col) integer indices, got: $positions")

    rows = maximum(Int(p[1]) for p in positions)
    cols = maximum(Int(p[2]) for p in positions)
    metadata = _merge_plot_kwargs(LAYOUT_KWARGS, kwargs; validate = false)
    metadata[:custom_mode] = :grid
    fpos = Tuple{Float64,Float64}[(Float64(p[1]), Float64(p[2])) for p in positions]
    return PlotLayout(:custom, [rows, cols], fpos, copy(channels), metadata)
end

function create_custom_layout(positions::AbstractVector{<:Tuple{Real,Real}}, channels::Vector{Symbol}; kwargs...)
    isempty(channels) && @minimal_error("Cannot create custom layout with empty channel list")
    length(positions) == length(channels) ||
        @minimal_error("n positions ($(length(positions))) must match n channels ($(length(channels)))")
    all(p -> isfinite(p[1]) && isfinite(p[2]), positions) || @minimal_error("Canvas positions must be finite (x, y) coordinates")

    metadata = _merge_plot_kwargs(LAYOUT_KWARGS, kwargs; validate = false)
    metadata[:custom_mode] = :canvas
    fpos = Tuple{Float64,Float64}[(Float64(p[1]), Float64(p[2])) for p in positions]
    return PlotLayout(:custom, [1, 1], fpos, copy(channels), metadata)
end

######################################
######### Internal Functions #########
######################################

function _create_axis(fig, position; kwargs...)
    return Axis(
        position;
        xgridvisible = kwargs[:xgrid],
        ygridvisible = kwargs[:ygrid],
        xminorgridvisible = kwargs[:xminorgrid],
        yminorgridvisible = kwargs[:yminorgrid],
    )
end

function _create_topo_axis(fig, plot_width, plot_height, halign, valign; kwargs...)
    return Axis(
        fig[1, 1],
        width = Relative(plot_width),
        height = Relative(plot_height),
        halign = halign,
        valign = valign,
        xgridvisible = kwargs[:xgrid],
        ygridvisible = kwargs[:ygrid],
        xminorgridvisible = kwargs[:xminorgrid],
        yminorgridvisible = kwargs[:yminorgrid],
    )
end

function _apply_grid_spacing!(fig::Figure, plot_layout::PlotLayout)
    rowgap_val = plot_layout.metadata[:grid_rowgap]
    colgap_val = plot_layout.metadata[:grid_colgap]
    rows, cols = plot_layout.dims
    if !isnothing(rowgap_val) && rows > 1
        for row = 1:(rows-1)
            rowgap!(fig.layout, row, rowgap_val)
        end
    end
    if !isnothing(colgap_val) && cols > 1
        for col = 1:(cols-1)
            colgap!(fig.layout, col, colgap_val)
        end
    end
end

function _add_axis_and_channel!(axes::Vector{Axis}, channels::Vector{Symbol}, ax::Axis, channel::Symbol)
    push!(axes, ax)
    push!(channels, channel)
end

function _create_single_layout(channels::Vector{Symbol}; kwargs...)
    metadata = _merge_plot_kwargs(LAYOUT_KWARGS, kwargs; validate = false)
    return PlotLayout(:single, [1, 1], [(0.0, 0.0)], channels, metadata)
end

function _validate_skip_positions!(metadata::Dict{Symbol,Any})
    skip_positions = metadata[:grid_skip_positions]
    isnothing(skip_positions) && return nothing, 0
    for pos in skip_positions
        (pos isa Tuple && length(pos) == 2) || @minimal_error("grid_skip_positions must be a vector of (row, col) tuples, got: $pos")
    end
    skip_set = Set(skip_positions)
    metadata[:grid_skip_positions] = skip_set
    return skip_set, length(skip_set)
end

function _create_grid_layout(channels::Vector{Symbol}; kwargs...)
    isempty(channels) && @minimal_error("Cannot create grid layout with empty channel list")
    metadata = _merge_plot_kwargs(LAYOUT_KWARGS, kwargs; validate = false)
    skip_set, skip_count = _validate_skip_positions!(metadata)
    n_channels = length(channels)

    if !isnothing(metadata[:grid_dims])
        rows, cols = _validate_dims(metadata[:grid_dims], n_channels + skip_count)
        if !isnothing(skip_set)
            for (row, col) in skip_set
                (1 <= row <= rows && 1 <= col <= cols) || @minimal_error("Skip position ($row, $col) is outside grid bounds ($rows×$cols)")
            end
        end
        available = rows * cols - skip_count
        available < n_channels && @minimal_error(
            "Grid size ($rows×$cols) with $skip_count skipped positions has only $available available positions, but need $n_channels"
        )
    else
        rows, cols = _best_rect(n_channels + skip_count)
        if !isnothing(skip_set)
            for (row, col) in skip_set
                (1 <= row <= rows && 1 <= col <= cols) ||
                    @minimal_error("Skip position ($row, $col) is outside auto-calculated grid bounds ($rows×$cols)")
            end
        end
    end

    return PlotLayout(:grid, [rows, cols], Tuple{Float64,Float64}[], channels, metadata)
end

function _compute_topo_positions(
    labels::AbstractVector,
    xs::AbstractVector,
    ys::AbstractVector,
    channels::Vector{Symbol},
)::Vector{Tuple{Float64,Float64}}
    minx, maxx = isempty(xs) ? (0.0, 0.0) : Float64.(extrema(xs))
    miny, maxy = isempty(ys) ? (0.0, 0.0) : Float64.(extrema(ys))
    spacing = max(maxx - minx, maxy - miny) * 0.15

    positions = Vector{Tuple{Float64,Float64}}(undef, length(channels))
    new_plot_count = 0
    last_new_pos = (0.0, 0.0)

    for (ci, channel) in enumerate(channels)
        idx = findfirst(==(channel), labels)
        if !isnothing(idx)
            @inbounds positions[ci] = (Float64(xs[idx]), Float64(ys[idx]))
        else
            @minimal_warning "Channel $channel not found in layout, finding non-overlapping position"
            new_plot_count += 1
            new_pos = new_plot_count == 1 ? (maxx + spacing, maxy - spacing * 0.5) : (last_new_pos[1], last_new_pos[2] - spacing)
            positions[ci] = new_pos
            last_new_pos = new_pos
        end
    end
    return positions
end

function _create_topo_layout(layout::Layout, channels::Vector{Symbol}; kwargs...)
    topo_kwargs = _merge_plot_kwargs(LAYOUT_KWARGS, kwargs; validate = false)
    layout = _with_2d_coords(layout)
    positions = _compute_topo_positions(layout.data[!, :label], layout.data[!, :x2], layout.data[!, :y2], channels)
    return PlotLayout(:topo, [0, 0], positions, channels, topo_kwargs)
end

function _validate_dims(dims, n_items::Int)
    isnothing(dims) && return _best_rect(n_items)
    length(dims) == 2 || @minimal_error("dims must be a tuple of two positive integers (rows, cols), got: $dims")
    if dims[1] * dims[2] < n_items
        @minimal_warning "Grid size ($(dims[1])×$(dims[2])) is too small for $n_items items. Using optimal grid dimensions instead."
        return _best_rect(n_items)
    end
    return dims
end

function _best_rect(n::Int)
    n <= 0 && @minimal_error("n must be positive")
    n == 1 && return (1, 1)
    for r = isqrt(n):-1:2
        if n % r == 0
            c = n ÷ r
            c <= 3 * r && return (r, c)
            break
        end
    end
    rows = ceil(Int, sqrt(n))
    return (rows, ceil(Int, n / rows))
end

function _apply_layout!(fig::Figure, plot_layout::PlotLayout; kwargs...)
    axes = Axis[]
    channels = Symbol[]

    if plot_layout.type == :single
        ax = _create_axis(fig, fig[1, 1]; kwargs...)
        _add_axis_and_channel!(axes, channels, ax, plot_layout.channels[1])
    elseif plot_layout.type == :grid
        rows, cols = plot_layout.dims
        skip_positions = get(plot_layout.metadata, :grid_skip_positions, nothing)
        grid_positions = Tuple{Int,Int}[]
        channel_idx = 1
        for row = 1:rows, col = 1:cols
            is_skipped = !isnothing(skip_positions) && (row, col) in skip_positions
            ax = _create_axis(fig, fig[row, col]; kwargs...)
            if channel_idx <= length(plot_layout.channels) && !is_skipped
                _add_axis_and_channel!(axes, channels, ax, plot_layout.channels[channel_idx])
                push!(grid_positions, (row, col))
                channel_idx += 1
            else
                hidespines!(ax)
                hidedecorations!(ax)
            end
        end
        plot_layout.metadata[:grid_positions] = grid_positions
        _apply_grid_spacing!(fig, plot_layout)
    elseif plot_layout.type == :topo
        plot_width = plot_layout.metadata[:topo_plot_width]
        plot_height = plot_layout.metadata[:topo_plot_height]
        positions = plot_layout.positions
        isempty(positions) && @minimal_error("Cannot create topo layout with empty positions. Problem with layout creation!")

        minx, maxx = extrema(pos[1] for pos in positions)
        miny, maxy = extrema(pos[2] for pos in positions)
        xrange = maxx == minx ? 1.0 : maxx - minx
        yrange = maxy == miny ? 1.0 : maxy - miny

        for (channel, pos) in zip(plot_layout.channels, positions)
            ax = _create_topo_axis(fig, plot_width, plot_height, (pos[1] - minx) / xrange, (pos[2] - miny) / yrange; kwargs...)
            _add_axis_and_channel!(axes, channels, ax, channel)
        end
    elseif plot_layout.type == :custom
        positions = plot_layout.positions
        isempty(positions) && @minimal_error("Cannot create custom layout with empty positions")
        if get(plot_layout.metadata, :custom_mode, :canvas) === :grid
            for (channel, pos) in zip(plot_layout.channels, positions)
                ax = _create_axis(fig, fig[Int(pos[1]), Int(pos[2])]; kwargs...)
                _add_axis_and_channel!(axes, channels, ax, channel)
            end
            _apply_grid_spacing!(fig, plot_layout)
        else
            plot_width = get(plot_layout.metadata, :topo_plot_width, 0.10)
            plot_height = get(plot_layout.metadata, :topo_plot_height, 0.10)
            minx, maxx = extrema(pos[1] for pos in positions)
            miny, maxy = extrema(pos[2] for pos in positions)
            use_raw_unit = minx >= 0.0 && maxx <= 1.0 && miny >= 0.0 && maxy <= 1.0 && (maxx > minx || maxy > miny)
            xrange = maxx == minx ? 1.0 : maxx - minx
            yrange = maxy == miny ? 1.0 : maxy - miny
            for (channel, pos) in zip(plot_layout.channels, positions)
                hx = use_raw_unit ? pos[1] : (maxx == minx ? 0.5 : (pos[1] - minx) / xrange)
                vy = use_raw_unit ? pos[2] : (maxy == miny ? 0.5 : (pos[2] - miny) / yrange)
                ax = _create_topo_axis(fig, plot_width, plot_height, hx, vy; kwargs...)
                _add_axis_and_channel!(axes, channels, ax, channel)
            end
        end
    end

    return axes, channels
end

function _resolve_layout_title(kwargs, fallback::String)
    get(kwargs, :show_title, true) == false && return ""
    pt = get(kwargs, :plot_title, nothing)
    return isnothing(pt) ? fallback : pt
end

function _set_grid_axis_properties!(ax::Axis, channel::Symbol, row::Int, col::Int, total_rows::Int, total_cols::Int; kwargs...)
    ax.title = _resolve_layout_title(kwargs, string(channel))
    if col != 1
        ax.ylabel = ""
        ax.yticklabelsvisible = false
    end
    if row != total_rows
        ax.xlabel = ""
        ax.xticklabelsvisible = false
    end
end

function _apply_layout_axis_properties!(axes::Vector{Axis}, plot_layout::PlotLayout; kwargs...)
    if plot_layout.type == :grid
        rows, cols = plot_layout.dims
        grid_positions = get(plot_layout.metadata, :grid_positions, nothing)
        for (idx, ax) in enumerate(axes)
            row, col =
                (!isnothing(grid_positions) && idx <= length(grid_positions)) ? grid_positions[idx] :
                (fld(idx - 1, cols) + 1, mod(idx - 1, cols) + 1)
            _set_grid_axis_properties!(ax, plot_layout.channels[idx], row, col, rows, cols; kwargs...)
        end
    elseif plot_layout.type == :topo
        for (idx, ax) in enumerate(axes)
            ax.title = _resolve_layout_title(kwargs, string(plot_layout.channels[idx]))
            hidedecorations!(ax, grid = false, ticks = true, ticklabels = true)
            hidespines!(ax)
        end
    elseif plot_layout.type == :custom
        if get(plot_layout.metadata, :custom_mode, :canvas) === :grid
            rows, cols = plot_layout.dims
            for (idx, ax) in enumerate(axes)
                pos = plot_layout.positions[idx]
                _set_grid_axis_properties!(ax, plot_layout.channels[idx], Int(pos[1]), Int(pos[2]), rows, cols; kwargs...)
            end
        else
            for (idx, ax) in enumerate(axes)
                ax.title = _resolve_layout_title(kwargs, string(plot_layout.channels[idx]))
                hidedecorations!(ax, grid = false, ticks = true, ticklabels = true)
                hidespines!(ax)
            end
        end
    end
    for ax in axes
        _draw_inner_title_if_requested!(ax; kwargs...)
    end
end

function _apply_axis_properties!(ax::Axis; kwargs...)
    ax.title = _resolve_layout_title(kwargs, "")
    if haskey(kwargs, :plot_title_fontsize) && !isnothing(kwargs[:plot_title_fontsize])
        ax.titlesize = kwargs[:plot_title_fontsize]
    end
    ax.xlabel = kwargs[:xlabel]
    ax.ylabel = kwargs[:ylabel]

    if haskey(kwargs, :time_unit) && kwargs[:time_unit] == :ms
        ax.xtickformat = values -> [string(round(Int, v * 1000)) for v in values]
        kwargs[:xlabel] == "Time (s)" && (ax.xlabel = "Time (ms)")
    end

    !isnothing(kwargs[:xlim]) && xlims!(ax, kwargs[:xlim])
    !isnothing(kwargs[:ylim]) && ylims!(ax, kwargs[:ylim])
    ax.yreversed = kwargs[:yreversed]

    haskey(kwargs, :xticks) && !isnothing(kwargs[:xticks]) && (ax.xticks = kwargs[:xticks])
    haskey(kwargs, :yticks) && !isnothing(kwargs[:yticks]) && (ax.yticks = kwargs[:yticks])

    ax.xgridvisible = kwargs[:xgrid]
    ax.ygridvisible = kwargs[:ygrid]
    ax.xminorgridvisible = kwargs[:xminorgrid]
    ax.yminorgridvisible = kwargs[:yminorgrid]

    _draw_inner_title_if_requested!(ax; kwargs...)
end

function _apply_explicit_axis_properties!(ax::Axis, raw_kwargs, plot_kwargs; apply_time_unit_formatter::Bool = true)
    if haskey(raw_kwargs, :show_title) && !plot_kwargs[:show_title]
        ax.title = ""
    elseif haskey(raw_kwargs, :plot_title) && !isnothing(plot_kwargs[:plot_title])
        ax.title = plot_kwargs[:plot_title]
    end
    if haskey(raw_kwargs, :plot_title_fontsize) && !isnothing(plot_kwargs[:plot_title_fontsize])
        ax.titlesize = plot_kwargs[:plot_title_fontsize]
    end
    haskey(raw_kwargs, :xlabel) && (ax.xlabel = plot_kwargs[:xlabel])
    haskey(raw_kwargs, :ylabel) && (ax.ylabel = plot_kwargs[:ylabel])

    if apply_time_unit_formatter && haskey(raw_kwargs, :time_unit) && plot_kwargs[:time_unit] == :ms
        ax.xtickformat = values -> [string(round(Int, v * 1000)) for v in values]
        if !haskey(raw_kwargs, :xlabel) && ax.xlabel[] == "Time (s)"
            ax.xlabel = "Time (ms)"
        end
    end

    haskey(raw_kwargs, :xlim) && !isnothing(plot_kwargs[:xlim]) && xlims!(ax, plot_kwargs[:xlim])
    haskey(raw_kwargs, :ylim) && !isnothing(plot_kwargs[:ylim]) && ylims!(ax, plot_kwargs[:ylim])
    haskey(raw_kwargs, :yreversed) && (ax.yreversed = plot_kwargs[:yreversed])

    if haskey(raw_kwargs, :xticks) && !isnothing(plot_kwargs[:xticks])
        ax.xticks = plot_kwargs[:xticks]
    elseif haskey(raw_kwargs, :scale_x_value) && !isnothing(plot_kwargs[:scale_x_value])
        ax.xticks = _make_step_ticks(plot_kwargs[:scale_x_value])
    end
    if haskey(raw_kwargs, :yticks) && !isnothing(plot_kwargs[:yticks])
        ax.yticks = plot_kwargs[:yticks]
    elseif haskey(raw_kwargs, :scale_y_value) && !isnothing(plot_kwargs[:scale_y_value])
        ax.yticks = _make_step_ticks(plot_kwargs[:scale_y_value])
    end

    haskey(raw_kwargs, :xgrid) && (ax.xgridvisible = plot_kwargs[:xgrid])
    haskey(raw_kwargs, :ygrid) && (ax.ygridvisible = plot_kwargs[:ygrid])
    haskey(raw_kwargs, :xminorgrid) && (ax.xminorgridvisible = plot_kwargs[:xminorgrid])
    haskey(raw_kwargs, :yminorgrid) && (ax.yminorgridvisible = plot_kwargs[:yminorgrid])

    haskey(raw_kwargs, :plot_title_position) && _draw_inner_title_if_requested!(ax; plot_kwargs...)
    return nothing
end

function _draw_inner_title_if_requested!(ax::Axis; kwargs...)
    pos = get(kwargs, :plot_title_position, nothing)
    isnothing(pos) && return
    title_str = ax.title[]
    isempty(title_str) && return
    text!(
        ax,
        pos[1],
        pos[2],
        text = title_str,
        space = :relative,
        align = kwargs[:plot_title_align],
        fontsize = kwargs[:plot_title_fontsize],
        font = :bold,
    )
    ax.title = ""
end
