# Region-of-interest (ROI) and multi-channel averaging operations.

######################################
########### User Functions ###########
######################################

"""
    channel_average(dat, args...; kwargs...)
    channel_average(file_pattern::String, channel_selections::AbstractVector;
                    output_labels = nothing, input_dir::String = pwd(),
                    participant_selection = participants(), condition_selection = conditions(),
                    output_dir = nothing, reduce::Bool = false)

Non-mutating version of [`channel_average!`](@ref), or batch-process matching JLD2 files into `output_dir`.
"""
channel_average(dat::EegData, args...; kwargs...) = channel_average!(copy(dat), args...; kwargs...)

channel_average(dat::AbstractVector{<:EegData}; kwargs...) = [channel_average(d; kwargs...) for d in dat]

"""
    channel_average!(dat::EegData; channel_selections = [channels()], output_labels = nothing,
                     include_extra::Bool = false, reduce::Bool = false) -> EegData

Average each group of selected channels in `dat` (linearly for amplitude/power, circularly for TF phase).
Output labels default to `:avg` when all channels are selected, or underscore-joined channel names otherwise.
When `reduce = true`, keeps only metadata and the averaged channels in both data and layout.
"""
function channel_average!(
    dat::EegData;
    channel_selections = nothing,
    channel_selection = nothing,
    output_labels = nothing,
    include_extra::Bool = false,
    reduce::Bool = false,
)
    selections = if !isnothing(channel_selection)
        [channel_selection]
    elseif !isnothing(channel_selections)
        if channel_selections isa AbstractVector{Symbol} ||
           channel_selections isa AbstractVector{<:AbstractString} ||
           channel_selections isa Function
            [channel_selections]
        else
            channel_selections
        end
    else
        [channels()]
    end

    if !isnothing(output_labels)
        output_labels = output_labels isa Union{Symbol,AbstractString} ? [Symbol(output_labels)] : Symbol.(output_labels)
    end

    selected_channel_groups =
        Vector{Symbol}[get_selected_channels(dat, sel; include_meta = false, include_extra = include_extra) for sel in selections]
    if any(isempty, selected_channel_groups)
        @minimal_error "Channel selections at indices $(findall(isempty, selected_channel_groups)) produced no channels"
    end

    if isnothing(output_labels)
        original_channels = channel_labels(dat)
        labels = Vector{Symbol}(undef, length(selected_channel_groups))
        for (i, grp) in enumerate(selected_channel_groups)
            is_all = !isempty(original_channels) && length(grp) == length(original_channels) && all(in(original_channels), grp)
            labels[i] = is_all ? :avg : Symbol(join(string.(grp), "_"))
        end
    else
        length(output_labels) == length(selected_channel_groups) ||
            @minimal_error "N output_labels ($(length(output_labels))) must match N channel selections ($(length(selected_channel_groups)))"
        labels = Symbol.(output_labels)
    end

    frames = _data_frames(dat)
    is_tf = dat isa Union{TimeFreqData,TimeFreqEpochData}
    orig_extra = reduce ? Symbol[] : extra_labels(dat)
    first_extra = isempty(orig_extra) ? nothing : orig_extra[1]
    avg_layout = _layout_from_groups(dat.layout, selected_channel_groups, labels; reduce = reduce)
    layout_new_set = hasproperty(avg_layout.data, :label) ? Set{Symbol}(avg_layout.data.label) : Set{Symbol}()

    existing = Set(all_labels(dat))
    for (grp, lbl) in zip(selected_channel_groups, labels)
        lbl in existing && @minimal_warning "Overwriting existing channel '$(lbl)'"
        push!(existing, lbl)
        @info "channel_average!: $(_print_vector(grp)) → :$(lbl)"
        ins_before = (!reduce && lbl in layout_new_set) ? first_extra : nothing
        if is_tf
            _assign_group_mean!(frames[1], grp, lbl, false, ins_before)
            _assign_group_mean!(frames[2], grp, lbl, true, ins_before)
        else
            for container in frames
                _assign_group_mean!(container, grp, lbl, false, ins_before)
            end
        end
    end

    if reduce
        meta_cols = meta_labels(dat)
        _set_data_frames!(dat, map(container -> _map_df(df -> _reduced_df(df, meta_cols, labels), container), frames))
        dat.layout = avg_layout
    else
        dat.layout = _append_layouts(dat.layout, avg_layout)
    end
    return dat
end

channel_average!(dat::AbstractVector{<:EegData}; kwargs...) = (foreach(d -> channel_average!(d; kwargs...), dat); dat)

function channel_average(
    file_pattern::String,
    channel_selections::AbstractVector;
    output_labels::Union{AbstractVector{Symbol},Nothing} = nothing,
    input_dir::String = pwd(),
    participant_selection = participants(),
    condition_selection = conditions(),
    output_dir::Union{String,Nothing} = nothing,
    reduce::Bool = false,
)
    _with_batch_logging("channel averaging", "channel_average.log", input_dir, output_dir) do ctx
        _ = output_dir
        @log_call "channel_average"
        labels = something(output_labels, Symbol[Symbol("avg_$i") for i = 1:length(channel_selections)])
        length(labels) == length(channel_selections) || @minimal_error(
            "Number of output_labels ($(length(labels))) must match number of channel_selections ($(length(channel_selections)))"
        )
        default_dir = joinpath(input_dir, "averaged_channels_$(_clean_pattern(file_pattern))")
        return _batch_jld2_files(
            data -> (
                channel_average!(data; channel_selections = channel_selections, output_labels = labels, reduce = reduce),
                "Averaged $(length(channel_selections)) channel group(s)",
            ),
            AbstractVector{<:Union{ErpData,EpochData}},
            ctx,
            default_dir,
            file_pattern,
            input_dir,
            participant_selection,
            "Averaging channels";
            condition_selection = condition_selection,
            expected_label = "Vector{ErpData} or Vector{EpochData}",
        )
    end
end

######################################
######### Internal Functions #########
######################################

_linear_colmeans_idx(df::DataFrame, idxs::Vector{Int})::Vector{Float64} =
    isempty(idxs) ? Float64[] : _fill_colmeans_idx!(Vector{Float64}(undef, nrow(df)), df, idxs)

function _circular_colmeans_idx(df::DataFrame, idxs::Vector{Int})::Vector{Float64}
    n = nrow(df)
    sin_sum = zeros(Float64, n)
    cos_sum = zeros(Float64, n)
    for idx in idxs
        vals = df[!, idx]
        @inbounds @simd for i = 1:n
            s, c = sincos(Float64(vals[i]))
            sin_sum[i] += s
            cos_sum[i] += c
        end
    end
    @inbounds @simd for i = 1:n
        sin_sum[i] = atan(sin_sum[i], cos_sum[i])
    end
    return sin_sum
end

function _set_or_insert_col!(df::DataFrame, lbl::Symbol, col::Vector{Float64}, insert_before::Union{Symbol,Nothing})
    if hasproperty(df, lbl) || isnothing(insert_before)
        df[!, lbl] = col
    else
        pos = columnindex(df, insert_before)
        pos > 0 ? insertcols!(df, pos, lbl => col; copycols = false) : (df[!, lbl] = col)
    end
    return nothing
end

function _assign_group_mean!(
    df::DataFrame,
    grp::Vector{Symbol},
    lbl::Symbol,
    circular::Bool,
    insert_before::Union{Symbol,Nothing} = nothing,
)
    idxs = Int[columnindex(df, c) for c in grp]
    vals = circular ? _circular_colmeans_idx(df, idxs) : _linear_colmeans_idx(df, idxs)
    _set_or_insert_col!(df, lbl, vals, insert_before)
    return nothing
end

function _assign_group_mean!(
    dfs::AbstractVector{<:DataFrame},
    grp::Vector{Symbol},
    lbl::Symbol,
    circular::Bool,
    insert_before::Union{Symbol,Nothing} = nothing,
)
    isempty(dfs) && return nothing
    idxs = Int[columnindex(dfs[1], c) for c in grp]
    work = length(dfs) * nrow(dfs[1]) * max(1, length(idxs))
    min_work = circular ? 65_536 : 1_000_000
    if length(dfs) >= 8 && Threads.nthreads() > 1 && work >= min_work
        new_cols = Vector{Vector{Float64}}(undef, length(dfs))
        Threads.@threads :static for e in eachindex(dfs)
            new_cols[e] = circular ? _circular_colmeans_idx(dfs[e], idxs) : _linear_colmeans_idx(dfs[e], idxs)
        end
        for e in eachindex(dfs)
            _set_or_insert_col!(dfs[e], lbl, new_cols[e], insert_before)
        end
    else
        for df in dfs
            vals = circular ? _circular_colmeans_idx(df, idxs) : _linear_colmeans_idx(df, idxs)
            _set_or_insert_col!(df, lbl, vals, insert_before)
        end
    end
    return nothing
end

function _reduced_df(df::DataFrame, meta_cols::AbstractVector{Symbol}, labels::AbstractVector{Symbol})
    n_meta = length(meta_cols)
    n_lbl = length(labels)
    col_names = Vector{Symbol}(undef, n_meta + n_lbl)
    out_cols = Vector{Any}(undef, n_meta + n_lbl)
    for (i, c) in enumerate(meta_cols)
        col_names[i] = c
        out_cols[i] = copy(df[!, c])
    end
    for (j, lbl) in enumerate(labels)
        col_names[n_meta+j] = lbl
        out_cols[n_meta+j] = df[!, lbl]
    end
    return DataFrame(out_cols, col_names; copycols = false)
end

function _layout_from_groups(layout::Layout, channel_groups::Vector{Vector{Symbol}}, labels::Vector{Symbol}; reduce::Bool = false)::Layout
    df = layout.data
    isempty(df) && return Layout(DataFrame(), nothing, nothing, nothing)

    labels_in_layout = df[!, :label]
    has_polar = hasproperty(df, :inc) && hasproperty(df, :azi)
    local x3, y3, z3
    if has_polar
        incs = df[!, :inc]
        azis = df[!, :azi]
        n_el = length(labels_in_layout)
        x3 = Vector{Float64}(undef, n_el)
        y3 = Vector{Float64}(undef, n_el)
        z3 = Vector{Float64}(undef, n_el)
        @inbounds for i = 1:n_el
            si, ci = sincos(deg2rad(Float64(incs[i])))
            sa, ca = sincos(deg2rad(Float64(azis[i])))
            x3[i] = si * ca
            y3[i] = si * sa
            z3[i] = ci
        end
    else
        work_layout = copy(layout)
        _ensure_all_coordinates!(work_layout)
        wdf = work_layout.data
        x3 = wdf[!, :x3]
        y3 = wdf[!, :y3]
        z3 = wdf[!, :z3]
    end

    out_labels = Symbol[]
    out_incs = Float64[]
    out_azis = Float64[]
    for (grp, lbl) in zip(channel_groups, labels)
        mx = 0.0
        my = 0.0
        mz = 0.0
        cnt = 0
        for i in eachindex(labels_in_layout)
            if labels_in_layout[i] in grp
                mx += Float64(x3[i])
                my += Float64(y3[i])
                mz += Float64(z3[i])
                cnt += 1
            end
        end
        if cnt == 0
            if reduce
                push!(out_labels, lbl)
                push!(out_incs, 0.0)
                push!(out_azis, 0.0)
            end
            continue
        end
        inv_cnt = 1.0 / cnt
        mx *= inv_cnt
        my *= inv_cnt
        mz *= inv_cnt
        norm_m = sqrt(mx^2 + my^2 + mz^2)

        push!(out_labels, lbl)
        if norm_m == 0.0
            push!(out_incs, 0.0)
            push!(out_azis, 0.0)
        else
            push!(out_incs, acos(clamp(mz / norm_m, -1.0, 1.0)) * (180 / pi))
            push!(out_azis, atan(my, mx) * (180 / pi))
        end
    end

    if isempty(out_labels)
        new_df = df[1:0, :]
    else
        new_df = DataFrame()
        :label in propertynames(df) && (new_df[!, :label] = out_labels)
        :inc in propertynames(df) && (new_df[!, :inc] = out_incs)
        :azi in propertynames(df) && (new_df[!, :azi] = out_azis)
    end
    new_layout = Layout(new_df, nothing, nothing, nothing)
    _ensure_all_coordinates!(new_layout)
    return new_layout
end

function _ensure_all_coordinates!(layout::Layout)
    _ensure_coordinates_3d!(layout)
    _ensure_coordinates_2d!(layout)
    return layout
end

function _append_layouts(base_layout::Layout, avg_layout::Layout)::Layout
    base_copy = copy(base_layout)
    if isempty(avg_layout.data)
        _ensure_all_coordinates!(base_copy)
        return Layout(base_copy.data, nothing, nothing, nothing)
    end
    if hasproperty(base_copy.data, :inc) &&
       hasproperty(base_copy.data, :azi) &&
       hasproperty(avg_layout.data, :inc) &&
       hasproperty(avg_layout.data, :azi)
        polar_df = DataFrame(
            label = vcat(base_copy.data[!, :label], avg_layout.data[!, :label]),
            inc = vcat(Float64.(base_copy.data[!, :inc]), Float64.(avg_layout.data[!, :inc])),
            azi = vcat(Float64.(base_copy.data[!, :azi]), Float64.(avg_layout.data[!, :azi])),
        )
        comb_layout = Layout(polar_df, nothing, nothing, nothing)
        polar_to_cartesian_xy!(comb_layout)
        polar_to_cartesian_xyz!(comb_layout)
        return comb_layout
    end
    _ensure_all_coordinates!(base_copy)
    avg_copy = copy(avg_layout)
    _ensure_all_coordinates!(avg_copy)
    return Layout(vcat(base_copy.data, avg_copy.data), nothing, nothing, nothing)
end
