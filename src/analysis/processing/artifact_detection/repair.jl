# Per-epoch bad-channel interpolation via neighbor weighting or spherical splines.

######################################
########### User Functions ###########
######################################

"""
    repair_artifacts(dat::EpochData, artifacts::EpochRejectionInfo;
                     method::Symbol = :neighbor_interpolation, max_repair_perc::Real = 0.1,
                     max_channels::Union{Int,Nothing} = nothing, kwargs...)

Repair detected epoch artifacts on a copy of `dat` using `:neighbor_interpolation` (weighted neighbor interpolation from `dat.layout.neighbors`)
or `:spherical_spline` (accepts `m::Int = 4`, `lambda::Real = 1e-5`), leaving both `dat` and `artifacts` unmodified.
Epochs whose bad-channel count exceeds `max_repair_perc` of channels (or `max_channels` when specified) are skipped entirely.
"""
function repair_artifacts(
    dat::EpochData,
    artifacts::EpochRejectionInfo;
    method::Symbol = :neighbor_interpolation,
    max_repair_perc::Real = 0.1,
    max_channels::Union{Int,Nothing} = nothing,
    kwargs...,
)
    return repair_artifacts!(
        copy(dat),
        copy(artifacts);
        method = method,
        max_repair_perc = max_repair_perc,
        max_channels = max_channels,
        kwargs...,
    )
end

repair_artifacts(dat::AbstractVector{<:EpochData}, artifacts::AbstractVector{<:EpochRejectionInfo}; kwargs...) =
    repair_artifacts.(dat, artifacts; kwargs...)

"""
    repair_artifacts!(dat::EpochData, artifacts::EpochRejectionInfo;
                      method::Symbol = :neighbor_interpolation, max_repair_perc::Real = 0.1,
                      max_channels::Union{Int,Nothing} = nothing, kwargs...)

In-place mutating version of [`repair_artifacts`](@ref); updates `dat`, `artifacts.repaired`, and `artifacts.skipped`.
"""
function repair_artifacts!(
    dat::EpochData,
    artifacts::EpochRejectionInfo;
    method::Symbol = :neighbor_interpolation,
    max_repair_perc::Real = 0.1,
    max_channels::Union{Int,Nothing} = nothing,
    kwargs...,
)
    if method ∉ (:neighbor_interpolation, :spherical_spline)
        @minimal_error "Unknown repair method: $method. Available: :neighbor_interpolation, :spherical_spline"
    end
    max_allowed = _max_repair_channels(length(channel_labels(dat)), max_repair_perc, max_channels)

    @info "--------------------------------"
    @info "Condition: $(dat.condition) ($(dat.condition_name)) - Repairing artifacts using method: $method (max $max_allowed channel(s)/epoch)"
    if method == :neighbor_interpolation
        isnothing(artifacts.repaired) && channel_repairable!(artifacts, dat.layout)
        _enforce_epoch_repair_cap!(artifacts, max_allowed)
        _repair_artifacts_neighbor!(dat, artifacts; kwargs...)
    else
        _repair_artifacts_spherical_spline!(dat, artifacts; max_allowed = max_allowed, kwargs...)
    end
    return dat
end

function repair_artifacts!(dat::AbstractVector{<:EpochData}, artifacts::AbstractVector{<:EpochRejectionInfo}; kwargs...)
    for (d, a) in zip(dat, artifacts)
        repair_artifacts!(d, a; kwargs...)
    end
    return dat
end

"""
    channel_repairable!(artifacts::EpochRejectionInfo, layout::Layout)

Determine which rejected channels per epoch can be repaired from `layout` neighbor information,
populating `artifacts.repaired` and `artifacts.skipped` in-place.
"""
function channel_repairable!(artifacts::EpochRejectionInfo, layout::Layout)
    isnothing(layout.neighbors) && get_neighbors_xyz!(layout, 0.5)
    artifacts.repaired = OrderedDict{Int,Vector{Symbol}}()
    artifacts.skipped = OrderedDict{Int,Vector{Symbol}}()

    for epoch_idx in sort(unique(r.epoch for r in artifacts.rejected))
        bad_channels = [r.channel for r in artifacts.rejected if r.epoch == epoch_idx]
        isempty(bad_channels) && continue

        repairable_channels = check_channel_neighbors(bad_channels, layout)
        if isempty(repairable_channels)
            if length(bad_channels) == 1
                @info "Epoch $epoch_idx: Cannot repair channel $(bad_channels[1]) (fewer than 2 neighbors)"
            else
                @info "Epoch $epoch_idx: Cannot repair channels $(bad_channels) (bad neighbors and/or fewer than 2 neighbors)"
            end
            artifacts.skipped[epoch_idx] = bad_channels
        else
            skipped_channels = setdiff(bad_channels, repairable_channels)
            artifacts.repaired[epoch_idx] = repairable_channels
            if !isempty(skipped_channels)
                @info "Epoch $epoch_idx: Skipping repair of $(length(skipped_channels)) channel(s) with bad neighbors: $skipped_channels"
                artifacts.skipped[epoch_idx] = skipped_channels
            end
        end
    end
    return artifacts
end

channel_repairable!(artifacts::Vector{EpochRejectionInfo}, layout::Layout) = channel_repairable!.(artifacts, Ref(layout))

######################################
######### Internal Functions #########
######################################

@inline function _max_repair_channels(n_ch::Int, max_repair_perc::Real, max_channels::Union{Int,Nothing})::Int
    (0.0 <= max_repair_perc <= 1.0) || @minimal_error("max_repair_perc must be between 0.0 and 1.0, got $max_repair_perc")
    if !isnothing(max_channels)
        max_channels < 0 && @minimal_error("max_channels must be >= 0, got $max_channels")
        return min(max(0, n_ch - 1), max_channels)
    end
    max_repair_perc == 0.0 && return 0
    return min(max(0, n_ch - 1), max(1, round(Int, max_repair_perc * n_ch)))
end

function _enforce_epoch_repair_cap!(artifacts::EpochRejectionInfo, max_allowed::Int)
    isnothing(artifacts.repaired) && return artifacts
    isnothing(artifacts.skipped) && (artifacts.skipped = OrderedDict{Int,Vector{Symbol}}())
    for epoch_idx in sort(unique(r.epoch for r in artifacts.rejected))
        bad_channels = unique(r.channel for r in artifacts.rejected if r.epoch == epoch_idx)
        if length(bad_channels) > max_allowed && haskey(artifacts.repaired, epoch_idx)
            @minimal_warning "Epoch $epoch_idx: Cannot repair $(length(bad_channels)) bad channels $(bad_channels) (exceeds maximum repairable channels: $max_allowed)"
            delete!(artifacts.repaired, epoch_idx)
            artifacts.skipped[epoch_idx] = bad_channels
        end
    end
    return artifacts
end

function _repair_artifacts_neighbor!(dat::EpochData, artifacts::EpochRejectionInfo)
    isnothing(artifacts.repaired) && @minimal_error("repaired not populated. Call channel_repairable! first.")
    if isempty(artifacts.repaired)
        @info "No channels to repair (all bad channels were skipped)"
        return dat
    end

    for (epoch_idx, repairable_channels) in artifacts.repaired
        @info "Epoch $epoch_idx: Repairing channels $(repairable_channels) using neighbor interpolation"
        repair_channels!(
            dat,
            repairable_channels;
            method = :neighbor_interpolation,
            epoch_selection = epochs([epoch_idx]),
            neighbors_dict = dat.layout.neighbors,
            bad_channels = isnothing(artifacts.skipped) ? nothing : get(artifacts.skipped, epoch_idx, nothing),
        )
        @info ""
    end
    return dat
end

function _repair_artifacts_spherical_spline!(
    dat::EpochData,
    artifacts::EpochRejectionInfo;
    max_allowed::Int = max(0, length(channel_labels(dat)) - 1),
    m::Int = 4,
    lambda::Real = 1e-5,
)
    _ensure_coordinates_3d!(dat.layout)
    artifacts.repaired = OrderedDict{Int,Vector{Symbol}}()
    artifacts.skipped = OrderedDict{Int,Vector{Symbol}}()
    all_channels = channel_labels(dat)
    ch_set = Set{Symbol}(all_channels)
    repair_groups = OrderedDict{Vector{Symbol},Vector{Int}}()

    for epoch_idx in sort(unique(r.epoch for r in artifacts.rejected))
        bad_channels = unique(r.channel for r in artifacts.rejected if r.epoch == epoch_idx)
        isempty(bad_channels) && continue

        present_bad = [ch for ch in bad_channels if ch in ch_set]
        missing_bad = [ch for ch in bad_channels if ch ∉ ch_set]
        if length(present_bad) == length(all_channels) || length(present_bad) > max_allowed
            @minimal_warning "Epoch $epoch_idx: Cannot repair $(length(present_bad)) bad channels $(bad_channels) using spherical spline interpolation (max allowed: $max_allowed of $(length(all_channels)))"
            artifacts.skipped[epoch_idx] = bad_channels
            continue
        end

        if !isempty(present_bad)
            @info "Repairing epoch $epoch_idx channels $(present_bad) using spherical spline interpolation"
            artifacts.repaired[epoch_idx] = present_bad
            push!(get!(Vector{Int}, repair_groups, present_bad), epoch_idx)
        end
        !isempty(missing_bad) && (artifacts.skipped[epoch_idx] = missing_bad)
    end

    for (present_bad, epoch_indices) in repair_groups
        repair_channels!(dat, present_bad; method = :spherical_spline, epoch_selection = epochs(epoch_indices), m = m, lambda = lambda)
    end
    return dat
end
