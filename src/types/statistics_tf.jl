# Data structures for 4D time-frequency analytic and cluster-permutation statistics.

######################################
######### Types & Constants ##########
######################################

"""
    TFStatsResult <: StatsResult

Abstract supertype for 3D time-frequency statistical test results (`[electrodes × frequencies × time]`).
"""
abstract type TFStatsResult <: StatsResult end

struct TFAnalysisData
    design::Symbol
    data::Vector{Array{Float64,4}}  # [condition1, condition2], each [participants × electrodes × freqs × time]
    frequencies::Vector{Float64}
    time_points::Vector{Float64}
end

"""
    TFStatisticalData

Prepared time-frequency data for permutation or analytic statistical testing (`prepare_stats`).

# Fields
- `data::Vector{TimeFreqData}`: Grand-average TF data for conditions 1 and 2
- `analysis::TFAnalysisData`: Design, 4D participant arrays `[participants × electrodes × frequencies × time]`, frequencies, and time points
"""
struct TFStatisticalData <: EegFunData
    data::Vector{TimeFreqData}
    analysis::TFAnalysisData
end

"""
    TFStatMatrix

3D `[electrodes × frequencies × time]` t-statistic and optional p-value arrays for time-frequency statistical tests.

# Fields
- `t::Array{Float64,3}`: T-statistic array `[electrodes × frequencies × time]`
- `p::Union{Array{Float64,3},Nothing}`: Point-wise p-value array (`nothing` for cluster-level tests)
"""
struct TFStatMatrix
    t::Array{Float64,3}
    p::Union{Array{Float64,3},Nothing}
end

"""
    TFMasks

3D `[electrodes × frequencies × time]` boolean significance masks separated by polarity.

# Fields
- `positive::BitArray{3}`: Significant positive-polarity pixels `[electrodes × frequencies × time]`
- `negative::BitArray{3}`: Significant negative-polarity pixels `[electrodes × frequencies × time]`
"""
struct TFMasks
    positive::BitArray{3}
    negative::BitArray{3}
end

"""
    TFCluster

Detected 3D `[electrode × frequency × time]` cluster from a time-frequency permutation test.

# Fields
- `id::Int`: 1-based cluster identifier
- `electrodes::Vector{Symbol}`: Electrode labels participating in the cluster
- `freq_indices::Vector{Int}`: Frequency bin indices spanned by the cluster
- `time_indices::Vector{Int}`: Time sample indices spanned by the cluster
- `freq_range::Tuple{Float64,Float64}`: `(min_freq, max_freq)` in Hz
- `time_range::Tuple{Float64,Float64}`: `(start_time, end_time)` in seconds
- `cluster_stat::Float64`: Summed cluster t-statistic mass
- `p_value::Float64`: Permutation FWER-corrected p-value
- `is_significant::Bool`: Whether `p_value <= alpha`
- `polarity::Symbol`: Cluster sign (`:positive` or `:negative`)
- `pixels::Vector{CartesianIndex{3}}`: `CartesianIndex(electrode, freq, time)` voxel coordinates
"""
struct TFCluster
    id::Int
    electrodes::Vector{Symbol}
    freq_indices::Vector{Int}
    time_indices::Vector{Int}
    freq_range::Tuple{Float64,Float64}
    time_range::Tuple{Float64,Float64}
    cluster_stat::Float64
    p_value::Float64
    is_significant::Bool
    polarity::Symbol
    pixels::Vector{CartesianIndex{3}}
end

"""
    TFClusters

Positive and negative [`TFCluster`](@ref) lists from a time-frequency cluster-permutation test.

# Fields
- `positive::Vector{TFCluster}`: Detected positive-polarity TF clusters
- `negative::Vector{TFCluster}`: Detected negative-polarity TF clusters
"""
struct TFClusters
    positive::Vector{TFCluster}
    negative::Vector{TFCluster}
end

"""
    TFClusterPermutationResult <: TFStatsResult

Cluster-based permutation test results on 3D time-frequency data (`permutation_test`).

# Fields
- `test_info::TestInfo`: Test design, degrees of freedom, alpha, tail, and `ClusterInfo`
- `data::Vector{TimeFreqData}`: Grand-average TF data for conditions 1 and 2
- `stat_matrix::TFStatMatrix`: T-statistic matrix `[electrodes × frequencies × time]`
- `masks::TFMasks`: Significant positive and negative masks `[electrodes × frequencies × time]`
- `clusters::TFClusters`: Detected positive and negative 3D TF clusters
- `permutation_distribution::PermutationDistribution`: Null distribution of maximum cluster statistics
- `electrodes::Vector{Symbol}`: Electrode labels
- `frequencies::Vector{Float64}`: Frequency bins in Hz
- `time_points::Vector{Float64}`: Time points in seconds
"""
struct TFClusterPermutationResult <: TFStatsResult
    test_info::TestInfo
    data::Vector{TimeFreqData}
    stat_matrix::TFStatMatrix
    masks::TFMasks
    clusters::TFClusters
    permutation_distribution::PermutationDistribution
    electrodes::Vector{Symbol}
    frequencies::Vector{Float64}
    time_points::Vector{Float64}
end

"""
    TFAnalyticResult <: TFStatsResult

Parametric point-wise t-test results on 3D time-frequency data (`analytic_test`).

# Fields
- `test_info::TestInfo`: Test design, degrees of freedom, alpha, tail, and multiple-comparison correction
- `data::Vector{TimeFreqData}`: Grand-average TF data for conditions 1 and 2
- `stat_matrix::TFStatMatrix`: T-statistic and p-value matrices `[electrodes × frequencies × time]`
- `masks::TFMasks`: Significant positive and negative masks `[electrodes × frequencies × time]`
- `electrodes::Vector{Symbol}`: Electrode labels
- `frequencies::Vector{Float64}`: Frequency bins in Hz
- `time_points::Vector{Float64}`: Time points in seconds
- `critical_t::Float64`: Critical t-threshold
"""
struct TFAnalyticResult <: TFStatsResult
    test_info::TestInfo
    data::Vector{TimeFreqData}
    stat_matrix::TFStatMatrix
    masks::TFMasks
    electrodes::Vector{Symbol}
    frequencies::Vector{Float64}
    time_points::Vector{Float64}
    critical_t::Float64
end

######################################
########### User Functions ###########
######################################

function Base.show(io::IO, data::TFStatisticalData)
    n_p1, n_elec, n_freqs, n_time = size(data.analysis.data[1])
    n_p2 = size(data.analysis.data[2], 1)

    println(io, "TFStatisticalData")
    println(io, "├─ Design: $(data.analysis.design)")
    println(io, "├─ Condition 1 ($(data.data[1].condition_name)): $n_p1 participants")
    if data.analysis.design == :onesample
        println(io, "├─ Null value: $(data.data[2].condition_name)")
    else
        println(io, "├─ Condition 2 ($(data.data[2].condition_name)): $n_p2 participants")
    end
    println(io, "├─ Frequencies: $(_range_str(data.analysis.frequencies, "Hz")) ($n_freqs bins)")
    println(io, "├─ Time points: $(_range_str(data.analysis.time_points, "s"))")
    println(io, "└─ Analysis dimensions: $n_p1 × $n_elec × $n_freqs × $n_time (participants × electrodes × freqs × time)")
end

function Base.show(io::IO, result::TFClusterPermutationResult)
    n_sig_pos = count(c -> c.is_significant, result.clusters.positive)
    n_sig_neg = count(c -> c.is_significant, result.clusters.negative)
    println(io, "TFClusterPermutationResult")
    _print_perm_header(io, result.test_info)
    println(
        io,
        "├─ Data dimensions: $(length(result.electrodes)) electrodes × $(length(result.frequencies)) freqs × $(length(result.time_points)) time points",
    )
    println(io, "│  └─ $(_range_str(result.frequencies, "Hz")), $(_range_str(result.time_points, "s"))")
    println(io, "├─ Significant points: $(count(result.masks.positive)) positive, $(count(result.masks.negative)) negative")
    println(io, "├─ Clusters found: $(length(result.clusters.positive)) positive, $(length(result.clusters.negative)) negative")
    _print_sig_cluster_counts(io, n_sig_pos, n_sig_neg, "└─")
    _print_cluster_details(io, result.clusters, n_sig_pos, n_sig_neg)
end

function Base.show(io::IO, result::TFAnalyticResult)
    println(io, "TFAnalyticResult")
    _print_test_info_tree(io, result.test_info)
    println(
        io,
        "├─ Data dimensions: $(length(result.electrodes)) electrodes × $(length(result.frequencies)) freqs × $(length(result.time_points)) time points",
    )
    println(io, "│  └─ $(_range_str(result.frequencies, "Hz")), $(_range_str(result.time_points, "s"))")
    println(io, "└─ Significant points: $(count(result.masks.positive)) positive, $(count(result.masks.negative)) negative")
end

######################################
######### Internal Functions #########
######################################

function _print_cluster_line(io::IO, c::TFCluster)
    p_str = c.p_value < 0.001 ? "<0.001" : Printf.@sprintf("%.3f", c.p_value)
    stat_str = Printf.@sprintf("%.2f", c.cluster_stat)
    println(
        io,
        "     [✓] Cluster $(c.id): stat=$stat_str, p=$p_str, $(length(c.electrodes)) electrodes, $(c.freq_range[1])-$(c.freq_range[2]) Hz, $(c.time_range[1])-$(c.time_range[2]) s",
    )
end
