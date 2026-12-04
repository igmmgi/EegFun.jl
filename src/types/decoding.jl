# Data structures for MVPA decoding parameters, results, and group statistics.

######################################
######### Types & Constants ##########
######################################

"""
    DecodingParameters

Cross-validation and multi-class coding parameters for MVPA/decoding.

# Fields
- `chance_level::Float64`: Theoretical chance accuracy (e.g., `0.5` for binary, `1 / n_classes` for multi-class)
- `n_iterations::Int64`: Number of cross-validation iterations
- `n_folds::Int64`: Number of cross-validation folds
- `class_coding::Symbol`: Multi-class coding scheme (`:one_vs_one`, `:one_vs_all`, `:binary`)
- `n_classes::Int64`: Number of decoded classes
"""
struct DecodingParameters
    chance_level::Float64
    n_iterations::Int64
    n_folds::Int64
    class_coding::Symbol
    n_classes::Int64
end

"""
    DecodedData <: EegFunData

Time-resolved MVPA/decoding results for a single participant.

# Fields
- `file::String`: Source filename
- `condition_names::Vector{String}`: Decoded condition names
- `times::Vector{Float64}`: Decoded time points in seconds
- `average_score::Vector{Float64}`: Mean classification accuracy at each time point
- `channels::Vector{Symbol}`: Channels included as features
- `parameters::DecodingParameters`: Cross-validation parameters
- `stderror::Union{Vector{Float64},Nothing}`: Standard error of accuracy across iterations/folds
- `confusion_matrix::Union{Array{Float64,3},Nothing}`: Confusion matrices `[time × true_class × predicted_class]`
- `raw_predictions::Union{Array{Float64,4},Nothing}`: Raw predictions `[iteration × fold × time × class]`
"""
mutable struct DecodedData <: EegFunData
    file::String
    condition_names::Vector{String}
    times::Vector{Float64}
    average_score::Vector{Float64}
    channels::Vector{Symbol}
    parameters::DecodingParameters
    stderror::Union{Vector{Float64},Nothing}
    confusion_matrix::Union{Array{Float64,3},Nothing}
    raw_predictions::Union{Array{Float64,4},Nothing}

    function DecodedData(
        file::String,
        condition_names::Vector{String},
        times::Vector{Float64},
        average_score::Vector{Float64},
        channels::Vector{Symbol},
        parameters::DecodingParameters;
        stderror::Union{Vector{Float64},Nothing} = nothing,
        confusion_matrix::Union{Array{Float64,3},Nothing} = nothing,
        raw_predictions::Union{Array{Float64,4},Nothing} = nothing,
    )
        return new(file, condition_names, times, average_score, channels, parameters, stderror, confusion_matrix, raw_predictions)
    end
end

"""
    TemporalCluster

Stores information about a contiguous 1D temporal cluster in decoding results (`id`, `time_indices`,
`time_range`, `cluster_stat`, `p_value`, `is_significant`).

# Fields
- `id::Int`: 1-based cluster identifier
- `time_indices::Vector{Int}`: Contiguous sample indices belonging to the cluster
- `time_range::Tuple{Float64,Float64}`: `(start_time, end_time)` of the cluster in seconds
- `cluster_stat::Float64`: Summed t-statistic mass across `time_indices`
- `p_value::Float64`: Permutation FWER-corrected cluster p-value
- `is_significant::Bool`: `true` if `p_value < alpha`
"""
struct TemporalCluster
    id::Int
    time_indices::Vector{Int}
    time_range::Tuple{Float64,Float64}
    cluster_stat::Float64
    p_value::Float64
    is_significant::Bool
end

"""
    DecodingStatisticsResult

Stores statistical test results on multi-participant decoding accuracy (`times`, `t_statistics`,
`p_values`, `significant_mask`, `df`, `alpha`, `correction_method`, `clusters`).

# Fields
- `times::Vector{Float64}`: Time points in seconds
- `t_statistics::Vector{Float64}`: One-sample t-statistics against chance at each time point
- `p_values::Vector{Float64}`: Pointwise (or corrected) p-values at each time point
- `significant_mask::BitVector`: Boolean mask marking statistically significant time points
- `df::Float64`: Degrees of freedom (`n_participants - 1`)
- `alpha::Float64`: Significance threshold used
- `correction_method::Symbol`: Multiple-comparison method (`:none`, `:bonferroni`, or `:cluster_permutation`)
- `clusters::Union{Vector{TemporalCluster},Nothing}`: Detected temporal clusters when `correction_method == :cluster_permutation`
"""
struct DecodingStatisticsResult <: EegFunData
    times::Vector{Float64}
    t_statistics::Vector{Float64}
    p_values::Vector{Float64}
    significant_mask::BitVector
    df::Float64
    alpha::Float64
    correction_method::Symbol
    clusters::Union{Vector{TemporalCluster},Nothing}
end

######################################
########### User Functions ###########
######################################

function Base.copy(decoded::DecodedData)::DecodedData
    return DecodedData(
        decoded.file,
        copy(decoded.condition_names),
        copy(decoded.times),
        copy(decoded.average_score),
        copy(decoded.channels),
        decoded.parameters;
        stderror = isnothing(decoded.stderror) ? nothing : copy(decoded.stderror),
        confusion_matrix = isnothing(decoded.confusion_matrix) ? nothing : copy(decoded.confusion_matrix),
        raw_predictions = isnothing(decoded.raw_predictions) ? nothing : copy(decoded.raw_predictions),
    )
end

function Base.show(io::IO, decoded::DecodedData)
    time_str = isempty(decoded.times) ? "N/A" : "$(first(decoded.times)) to $(last(decoded.times)) s"
    println(io, "DecodedData:")
    println(io, "  File: $(decoded.file)")
    println(io, "  Conditions: $(join(decoded.condition_names, ", "))")
    println(io, "  Classes: $(decoded.parameters.n_classes)")
    println(io, "  Time range: $time_str")
    println(io, "  Iterations: $(decoded.parameters.n_iterations)")
    println(io, "  Cross-validation folds: $(decoded.parameters.n_folds)")
    println(io, "  Channels: $(length(decoded.channels))")
    if !isnothing(decoded.stderror) && !isempty(decoded.average_score) && !isempty(decoded.times)
        max_idx = argmax(decoded.average_score)
        max_acc = round(decoded.average_score[max_idx]; digits = 3)
        if max_idx <= length(decoded.times)
            println(io, "  Max accuracy: $max_acc at $(round(decoded.times[max_idx]; digits = 3)) s")
        else
            println(io, "  Max accuracy: $max_acc")
        end
    end
end
