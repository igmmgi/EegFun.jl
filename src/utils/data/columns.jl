# Internal column classification helpers distinguishing EEG, extra, and metadata columns.

######################################
######### Types & Constants ##########
######################################

const _KNOWN_META_COLS = Set{Symbol}((
    :time,
    :sample,
    :trigger,
    :trigger_info,
    :epoch,
    :condition,
    :condition_name,
    :file,
    :participant,
    :freq,
    :trial,
    :trial_id,
))

######################################
######### Internal Functions #########
######################################

_first_df(dat::SingleDataFrameEeg) = dat.data

_first_df(dat::MultiDataFrameEeg) = isempty(dat.data) ? nothing : dat.data[1]

_as_symbol_vec(v::AbstractVector{Symbol}) = v

_as_symbol_vec(v::AbstractVector) = Symbol[Symbol(x) for x in v]

function _channel_cols(layout_channels::AbstractVector{Symbol}, df::DataFrame)::Vector{Symbol}
    out = Vector{Symbol}(undef, length(layout_channels))
    k = 0
    @inbounds for ch in layout_channels
        if DataFrames.columnindex(df, ch) > 0
            dup = false
            for j = 1:k
                if out[j] === ch
                    dup = true
                    break
                end
            end
            if !dup
                k += 1
                out[k] = ch
            end
        end
    end
    resize!(out, k)
    return out
end

@inline function _first_layout_col_pos(layout_channels::AbstractVector{Symbol}, df::DataFrame)::Int
    first_idx = typemax(Int)
    @inbounds for ch in layout_channels
        pos = DataFrames.columnindex(df, ch)
        (pos > 0 && pos < first_idx) && (first_idx = pos)
    end
    return first_idx
end

@inline _is_meta_col(col::Symbol, pos::Int, first_idx::Int, df::DataFrame)::Bool =
    (col in _KNOWN_META_COLS) || (pos < first_idx && !(eltype(df[!, pos]) <: AbstractFloat))

function _meta_cols(layout_channels::AbstractVector{Symbol}, df::DataFrame)::Vector{Symbol}
    names_vec = propertynames(df)
    isempty(layout_channels) && return names_vec
    first_idx = _first_layout_col_pos(layout_channels, df)
    first_idx == typemax(Int) && return names_vec
    ch_set = Set{Symbol}(layout_channels)
    return Symbol[col for (pos, col) in enumerate(names_vec) if (col ∉ ch_set) && _is_meta_col(col, pos, first_idx, df)]
end

function _extra_cols(layout_channels::AbstractVector{Symbol}, df::DataFrame)::Vector{Symbol}
    isempty(layout_channels) && return Symbol[]
    first_idx = _first_layout_col_pos(layout_channels, df)
    first_idx == typemax(Int) && return Symbol[]
    names_vec = propertynames(df)
    ch_set = Set{Symbol}(layout_channels)
    return Symbol[col for (pos, col) in enumerate(names_vec) if (col ∉ ch_set) && !_is_meta_col(col, pos, first_idx, df)]
end

function _count_channels(layout_channels::AbstractVector{Symbol}, df::DataFrame)::Int
    cnt = 0
    @inbounds for i in eachindex(layout_channels)
        ch = layout_channels[i]
        if DataFrames.columnindex(df, ch) > 0
            dup = false
            for j = 1:(i-1)
                if layout_channels[j] === ch
                    dup = true
                    break
                end
            end
            !dup && (cnt += 1)
        end
    end
    return cnt
end

_channel_cols(layout_channels::AbstractVector, df::DataFrame)::Vector{Symbol} = _channel_cols(_as_symbol_vec(layout_channels), df)

_meta_cols(layout_channels::AbstractVector, df::DataFrame)::Vector{Symbol} = _meta_cols(_as_symbol_vec(layout_channels), df)

_extra_cols(layout_channels::AbstractVector, df::DataFrame)::Vector{Symbol} = _extra_cols(_as_symbol_vec(layout_channels), df)

_count_channels(layout_channels::AbstractVector, df::DataFrame)::Int = _count_channels(_as_symbol_vec(layout_channels), df)

function _get_cols_by_group(dat::EegData, group::Symbol)::Vector{Symbol}
    layout_channels = dat.layout.data[!, :label]
    df = _first_df(dat)
    if group === :channels
        return isnothing(df) ? copy(_as_symbol_vec(layout_channels)) : _channel_cols(layout_channels, df)
    elseif group === :metadata
        return isnothing(df) ? Symbol[] : _meta_cols(layout_channels, df)
    elseif group === :extra
        return isnothing(df) ? Symbol[] : _extra_cols(layout_channels, df)
    end
    @minimal_error "Unknown group type: $group"
end

function _get_cols_by_group(dat::Vector{<:EegData}, group::Symbol)::Vector{Symbol}
    isempty(dat) && return Symbol[]
    return _get_cols_by_group(first(dat), group)
end
