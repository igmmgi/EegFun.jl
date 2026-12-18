# Accessor functions for channels, metadata, time/frequency vectors, and dimensions.

######################################
########### User Functions ###########
######################################

"""
    all_data(dat) -> DataFrame

Return the underlying tabular data as a `DataFrame`.
"""
all_data(dat::SingleDataFrameEeg)::DataFrame = dat.data
all_data(dat::MultiDataFrameEeg)::DataFrame = to_data_frame(dat)
all_data(dat::Vector{<:MultiDataFrameEeg})::DataFrame = to_data_frame(dat)
all_data(dat::DataFrame)::DataFrame = dat
all_data(dat::Vector{DataFrame})::DataFrame = isempty(dat) ? DataFrame() : reduce(vcat, dat)

function all_data(dat::Vector{<:SingleDataFrameEeg})::DataFrame
    isempty(dat) && return DataFrame()
    dfs = map(dat) do d
        df = copy(d.data)
        insertcols!(df, 1, :condition => condition_number(d), :condition_name => condition_name(d); makeunique = true)
        df
    end
    return reduce(vcat, dfs)
end

all_data(dat::Layout)::DataFrame = dat.data

all_data(
    dat::Union{
        BiosemiDataFormat.BiosemiData,
        EuropeanDataFormat.EdfData,
        BrainVisionDataFormat.BrainVisionData,
        FunctionalImageFormat.FifData,
        ExtensibleDataFormat.XdfData,
    },
)::DataFrame = _create_eegfun_dataframe(dat)

all_data(dat::Union{ErpMeasurementsResult,TriggerInfo})::DataFrame = dat.data

function all_data(ica::InfoIca)::DataFrame
    removed = Set(keys(ica.removed_activations))
    return DataFrame(
        component = ica.ica_label,
        variance_pct = round.(ica.variance .* 100; digits = 2),
        is_sub_gaussian = ica.is_sub_gaussian,
        removed = [i in removed for i in eachindex(ica.ica_label)],
    )
end

all_data(dat::Union{MultiDataFrameEeg,Vector{<:MultiDataFrameEeg}}; epoch_selection::Function = epochs()) =
    to_data_frame(subset(dat; epoch_selection = epoch_selection, include_extra = true))

"""
    meta_data(dat::EegData) -> DataFrame

Return a `DataFrame` containing only the metadata columns of `dat`.
"""
meta_data(dat::SingleDataFrameEeg) = _get_cols_data(dat, :metadata)

function meta_data(dat::Union{MultiDataFrameEeg,Vector{<:MultiDataFrameEeg}}; epoch_selection::Function = epochs())
    cols = _get_cols_by_group(dat, :metadata)
    return isempty(cols) ? DataFrame() : all_data(dat; epoch_selection = epoch_selection)[!, cols]
end

meta_data(dat::MultiDataFrameEeg, epoch::Int) = _get_cols_data(dat, :metadata, epoch)

meta_data(dat::MultiDataFrameEeg) = _get_cols_data(dat, :metadata)

"""
    channel_data(dat::EegData) -> DataFrame
    channel_data(dat::EegData, channel::Symbol) -> Vector{Float64}

Return EEG channel columns of `dat` as a `DataFrame`, or extract a single `channel` signal vector.
"""
channel_data(dat::SingleDataFrameEeg)::DataFrame = _get_cols_data(dat, :channels)

function channel_data(dat::Union{MultiDataFrameEeg,Vector{<:MultiDataFrameEeg}}; epoch_selection::Function = epochs())
    cols = _get_cols_by_group(dat, :channels)
    return isempty(cols) ? DataFrame() : all_data(dat; epoch_selection = epoch_selection)[!, cols]
end

channel_data(dat::MultiDataFrameEeg, epoch::Int)::DataFrame = _get_cols_data(dat, :channels, epoch)

channel_data(dat::MultiDataFrameEeg)::DataFrame = _get_cols_data(dat, :channels)

channel_data(dat::MultiDataFrameEeg, channel::Symbol) =
    isempty(dat.data) ? Float64[] : reduce(vcat, (trial[!, channel] for trial in dat.data))

channel_data(dat::SingleDataFrameEeg, channel::Symbol)::Vector{Float64} = dat.data[!, channel]

"""
    extra_data(dat::EegData) -> DataFrame

Return derived/extra columns (EOG, artifact flags, etc.) of `dat`.
"""
extra_data(dat::SingleDataFrameEeg)::DataFrame = _get_cols_data(dat, :extra)

function extra_data(dat::Union{MultiDataFrameEeg,Vector{<:MultiDataFrameEeg}}; epoch_selection::Function = epochs())
    cols = _get_cols_by_group(dat, :extra)
    return isempty(cols) ? DataFrame() : all_data(dat; epoch_selection = epoch_selection)[!, cols]
end

extra_data(dat::MultiDataFrameEeg, epoch::Int)::DataFrame = _get_cols_data(dat, :extra, epoch)

extra_data(dat::MultiDataFrameEeg)::DataFrame = _get_cols_data(dat, :extra)

"""
    all_labels(dat) -> Vector{Symbol}

Return all column names of `dat`.
"""
function all_labels(dat::EegData)::Vector{Symbol}
    df = _first_df(dat)
    return isnothing(df) ? Symbol[] : propertynames(df)
end

all_labels(dat::MultiDataFrameEeg, epoch::Int)::Vector{Symbol} = propertynames(dat.data[epoch])

all_labels(dat::DataFrame)::Vector{Symbol} = propertynames(dat)

"""
    time_vector(dat) -> Vector{Float64}

Return the `:time` vector in seconds from `dat` (or its first epoch for `MultiDataFrameEeg`).
"""
time_vector(dat::EegData)::Vector{Float64} = (df = _first_df(dat); isnothing(df) ? Float64[] : time_vector(df))

time_vector(dat::TimeFreqData)::Vector{Float64} = Float64.(sort(unique(dat.data_power.time)))

time_vector(dat::TimeFreqEpochData)::Vector{Float64} =
    isempty(dat.data_power) ? Float64[] : Float64.(sort(unique(first(dat.data_power).time)))

time_vector(dat::TimeFreqEpochData, epoch::Int)::Vector{Float64} = Float64.(sort(unique(dat.data_power[epoch].time)))

time_vector(dat::MultiDataFrameEeg, epoch::Int)::Vector{Float64} = time_vector(dat.data[epoch])

time_vector(dat::Vector{T}) where {T<:EegData} = isempty(dat) ? Float64[] : time_vector(dat[1])

time_vector(df::DataFrame)::Vector{Float64} = hasproperty(df, :time) ? df[!, :time] : Float64[]

time_vector(dat::Union{StatisticalData,TFStatisticalData})::Vector{Float64} = dat.analysis.time_points

time_vector(res::StatsResult)::Vector{Float64} = res.time_points

time_vector(res::LmmStatsResult)::Vector{Float64} = res.time_points

time_vector(dat::Union{DecodedData,DecodingStatisticsResult,RsaData})::Vector{Float64} = dat.times

"""
    frequency_vector(dat) -> Vector{Float64}

Return the sorted unique frequency vector in Hz from a time-frequency, spectrum, or TF statistical object.
"""
frequency_vector(dat::TimeFreqData)::Vector{Float64} = Float64.(sort(unique(dat.data_power.freq)))

frequency_vector(dat::TimeFreqEpochData)::Vector{Float64} =
    isempty(dat.data_power) ? Float64[] : Float64.(sort(unique(first(dat.data_power).freq)))

frequency_vector(dat::SpectrumData)::Vector{Float64} = Float64.(sort(unique(dat.data.freq)))

frequency_vector(dat::TFStatisticalData)::Vector{Float64} = dat.analysis.frequencies

frequency_vector(res::TFStatsResult)::Vector{Float64} = res.frequencies

frequency_vector(dat::Vector{<:TimeFreqData})::Vector{Float64} = isempty(dat) ? Float64[] : frequency_vector(first(dat))

"""
    meta_labels(dat::EegData) -> Vector{Symbol}

Return metadata column names (columns preceding the first layout channel).
"""
meta_labels(dat::EegData) = _get_cols_by_group(dat, :metadata)

"""
    channel_labels(dat) -> Vector{Symbol}

Return electrode channel column names of `dat`.
"""
channel_labels(dat::EegData)::Vector{Symbol} = _get_cols_by_group(dat, :channels)

channel_labels(dat::EegData, channel_numbers::Vector{<:UnitRange})::Vector{Symbol} = channel_labels(dat)[channel_numbers...]

channel_labels(dat::EegData, channel_numbers)::Vector{Symbol} = channel_labels(dat)[channel_numbers]

channel_labels(dat::EegData, channel_numbers::Int)::Vector{Symbol} = channel_labels(dat)[[channel_numbers]]

channel_labels(dat::Vector{<:EegData})::Vector{Symbol} = isempty(dat) ? Symbol[] : channel_labels(first(dat))

channel_labels(dat::Union{StatisticalData,TFStatisticalData})::Vector{Symbol} =
    isempty(dat.data) ? Symbol[] : channel_labels(first(dat.data))

channel_labels(res::StatsResult)::Vector{Symbol} = res.electrodes

channel_labels(res::LmmStatsResult)::Vector{Symbol} = res.channels

channel_labels(dat::Union{DecodedData,RsaData})::Vector{Symbol} = dat.channels

"""
    extra_labels(dat) -> Vector{Symbol}

Return derived/extra column names (columns following the last layout channel).
"""
extra_labels(dat::EegData) = _get_cols_by_group(dat, :extra)

extra_labels(dat::Vector{<:EegData})::Vector{Symbol} = isempty(dat) ? Symbol[] : extra_labels(first(dat))

"""
    sample_rate(dat) -> Float64

Return the sample rate in Hz.
"""
sample_rate(dat::EegData)::Float64 = dat.sample_rate

sample_rate(dat::RsaData)::Float64 = dat.sample_rate

sample_rate(dat::LmmStatsResult)::Float64 = dat.sample_rate

function sample_rate(dat::DataFrame)::Float64
    t = dat.time
    n = length(t)
    n < 2 && @minimal_error("Cannot compute sample_rate from DataFrame with fewer than 2 time samples")
    sr = (n - 1) / (Float64(last(t)) - Float64(first(t)))
    return abs(sr - round(sr)) < 1e-4 ? round(sr) : sr
end

"""
    reference(dat) -> Symbol

Return the applied reference scheme.
"""
reference(dat::EegData)::Symbol = dat.analysis_info.reference

reference(dat::AnalysisInfo)::Symbol = dat.reference

"""
    filter_info(dat::AnalysisInfo) -> Vector{Float64}

Return `[hp_filter, lp_filter]` cutoff frequencies (in Hz) recorded in `dat`.
"""
filter_info(dat::AnalysisInfo)::Vector{Float64} = [dat.hp_filter, dat.lp_filter]

"""
    n_samples(dat) -> Int

Return the number of time/frequency samples per epoch or DataFrame.
"""
function n_samples(dat::EegData)::Int
    df = _first_df(dat)
    return isnothing(df) ? 0 : nrow(df)
end

n_samples(dat::MultiDataFrameEeg, epoch::Int)::Int = nrow(dat.data[epoch])

n_samples(dat::DataFrame)::Int = nrow(dat)

n_samples(dat::Union{StatisticalData,TFStatisticalData})::Int = length(dat.analysis.time_points)

n_samples(res::StatsResult)::Int = length(res.time_points)

n_samples(res::LmmStatsResult)::Int = length(res.time_points)

n_samples(dat::Union{DecodedData,DecodingStatisticsResult,RsaData})::Int = length(dat.times)

"""
    n_channels(dat) -> Int

Return the number of EEG channels in `dat`.
"""
function n_channels(dat::EegData)::Int
    layout_channels = dat.layout.data[!, :label]
    df = _first_df(dat)
    return isnothing(df) ? length(layout_channels) : _count_channels(layout_channels, df)
end

n_channels(layout::Layout)::Int = nrow(layout.data)

n_channels(dat::Union{StatisticalData,TFStatisticalData})::Int = isempty(dat.data) ? 0 : n_channels(first(dat.data))

n_channels(res::StatsResult)::Int = length(channel_labels(res))

n_channels(res::LmmStatsResult)::Int = length(res.channels)

n_channels(dat::Union{DecodedData,RsaData})::Int = length(dat.channels)

"""
    n_layout(layout::Layout) -> Int

Return the number of electrodes in `layout`.
"""
n_layout(layout::Layout)::Int = nrow(layout.data)

"""
    n_epochs(dat::EegData) -> Int

Return the number of epochs (`1` for continuous/spectrum/TF-average, `dat.n_epochs` for `ErpData`).
"""
n_epochs(dat::SingleDataFrameEeg)::Int = 1

n_epochs(dat::MultiDataFrameEeg)::Int = length(dat.data)

n_epochs(dat::ErpData)::Int = dat.n_epochs

"""
    condition_number(dat::EegData) -> Union{Int,String}

Return the condition number (`"Raw Data"` for `ContinuousData`).
"""
condition_number(dat::EegData)::Int = dat.condition

condition_number(dat::ContinuousData)::String = "Raw Data"

"""
    condition_name(dat::EegData) -> String

Return the condition name (`"Raw Data"` for `ContinuousData`).
"""
condition_name(dat::EegData)::String = dat.condition_name

condition_name(dat::ContinuousData)::String = "Raw Data"

"""
    file_name(dat::EegFunData) -> String

Return the source filename of `dat`.
"""
function file_name(dat::EegFunData)
    hasproperty(dat, :file) && return dat.file
    hasproperty(dat, :filename) && return dat.filename
    return "Unknown"
end

"""
    duration(dat) -> Float64

Return the time span in seconds (`last(time) - first(time)`).
"""
function duration(dat::EegData)::Float64
    df = _first_df(dat)
    return isnothing(df) ? 0.0 : _df_duration(df)
end

duration(dat::MultiDataFrameEeg, epoch::Int)::Float64 = _df_duration(dat.data[epoch])

duration(dat::Vector{T}) where {T<:EegData} = isempty(dat) ? 0.0 : duration(dat[1])

"""
    has_channels(dat::EegData, chans::Vector{Symbol}) -> Bool

Return `true` if `dat` contains every channel in `chans`.
"""
has_channels(dat::EegData, chans::Vector{Symbol})::Bool = all(ch -> ch in dat, chans)

"""
    common_channels(dat1::EegData, dat2::EegData) -> Vector{Symbol}

Return channels shared by `dat1` and `dat2`.
"""
common_channels(dat1::EegData, dat2::EegData)::Vector{Symbol} = intersect(channel_labels(dat1), channel_labels(dat2))

"""
    to_data_frame(dat) -> DataFrame

Concatenate all epoch `DataFrame`s in a `MultiDataFrameEeg` (or vector of them) into a single `DataFrame`.
"""
to_data_frame(dat::MultiDataFrameEeg) = isempty(dat.data) ? DataFrame() : reduce(vcat, dat.data)

function to_data_frame(dat::Vector{<:MultiDataFrameEeg})
    isempty(dat) && return DataFrame()
    all_dfs = [df for d in dat for df in d.data]
    return isempty(all_dfs) ? DataFrame() : reduce(vcat, all_dfs)
end

"""
    to_data_frame(result::PermutationResult; significant_only::Bool = false) -> DataFrame

Convert clusters in a `PermutationResult` into a summary `DataFrame` with columns
`:polarity`, `:cluster_id`, `:t_start`, `:t_end`, `:n_electrodes`, `:cluster_stat`,
`:p_value`, `:is_significant`, and `:electrodes`.
"""
function to_data_frame(result::PermutationResult; significant_only::Bool = false)
    rows = DataFrame(
        polarity = Symbol[],
        cluster_id = Int[],
        t_start = Float64[],
        t_end = Float64[],
        n_electrodes = Int[],
        cluster_stat = Float64[],
        p_value = Float64[],
        is_significant = Bool[],
        electrodes = Vector{Symbol}[],
    )
    for (pol, clist) in ((:positive, result.clusters.positive), (:negative, result.clusters.negative))
        for cl in clist
            significant_only && !cl.is_significant && continue
            push!(
                rows,
                (
                    pol,
                    cl.id,
                    cl.time_range[1],
                    cl.time_range[2],
                    length(cl.electrodes),
                    cl.cluster_stat,
                    cl.p_value,
                    cl.is_significant,
                    copy(cl.electrodes),
                ),
            )
        end
    end
    return rows
end

######################################
######### Internal Functions #########
######################################

_df_duration(df::DataFrame)::Float64 = hasproperty(df, :time) && !isempty(df.time) ? last(df.time) - first(df.time) : 0.0

function _get_cols_data(dat::SingleDataFrameEeg, group::Symbol)
    cols = _get_cols_by_group(dat, group)
    return isempty(cols) ? DataFrame() : dat.data[!, cols]
end

function _get_cols_data(dat::MultiDataFrameEeg, group::Symbol, epoch::Int)
    cols = _get_cols_by_group(dat, group)
    return isempty(cols) ? DataFrame() : dat.data[epoch][!, cols]
end

function _get_cols_data(dat::MultiDataFrameEeg, group::Symbol)
    isempty(dat.data) && return DataFrame()
    cols = _get_cols_by_group(dat, group)
    return isempty(cols) ? DataFrame() : reduce(vcat, [df[!, cols] for df in dat.data])
end

_structure_label(dat::EegData) = hasfield(typeof(dat), :condition) ? "$(dat.file)/$(dat.condition)" : dat.file

function _have_same_structure(dat1::EegData, dat2::EegData)::Bool
    desc1 = _structure_label(dat1)
    desc2 = _structure_label(dat2)
    sample_rate(dat1) != sample_rate(dat2) && @minimal_error("Sample rates do not match: $desc1 vs. $desc2")
    n_samples(dat1) != n_samples(dat2) && @minimal_error("Number of samples do not match: $desc1 vs. $desc2")
    channel_labels(dat1) != channel_labels(dat2) && @minimal_error("Channel labels do not match: $desc1 vs. $desc2")
    time1 = time_vector(dat1)
    time2 = time_vector(dat2)
    if (isempty(time1) != isempty(time2)) || (!isempty(time1) && (length(time1) != length(time2) || !isapprox(time1, time2)))
        @minimal_error("Time vectors do not match: $desc1 vs. $desc2")
    end
    if dat1 isa Union{TimeFreqData,TimeFreqEpochData,SpectrumData} && dat2 isa Union{TimeFreqData,TimeFreqEpochData,SpectrumData}
        freq1 = frequency_vector(dat1)
        freq2 = frequency_vector(dat2)
        if (isempty(freq1) != isempty(freq2)) || (!isempty(freq1) && (length(freq1) != length(freq2) || !isapprox(freq1, freq2)))
            @minimal_error("Frequency vectors do not match: $desc1 vs. $desc2")
        end
    end
    return true
end

function _have_same_structure(dats::AbstractVector{<:EegData})::Bool
    length(dats) <= 1 && return true
    template = first(dats)
    for i = 2:length(dats)
        _have_same_structure(template, dats[i])
    end
    return true
end
