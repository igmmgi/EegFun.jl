# Tests for analytic, cluster-permutation, and TFCE statistical testing on time-frequency data.

using Test
using EegFun
using Random
using SparseArrays
using CairoMakie

# Helper: build a Vector{TimeFreqData} with N participants × 2 conditions
function _build_tf_test_data(;
    n_participants = 6,
    n_channels = 3,
    frequencies = [4.0, 8.0, 12.0, 16.0],
    time_points = [0.0, 0.1, 0.2, 0.3, 0.4],
    offset_cond1 = 5.0,
    offset_cond2 = 3.0,
    noise = 0.05,
    fs = 256,
)
    tfs = EegFun.TimeFreqData[]
    for p = 1:n_participants
        for (cond, offset) in [(1, offset_cond1), (2, offset_cond2)]
            tf = EegFun._create_test_tf_data(
                file = "participant$p",
                condition = cond,
                condition_name = "cond_$cond",
                n_channels = n_channels,
                frequencies = frequencies,
                time_points = time_points,
                power_offset = offset,
                noise = noise,
                fs = fs,
            )
            push!(tfs, tf)
        end
    end
    return tfs
end

function _build_tf_independent_test_data(;
    n_group1 = 3,
    n_group2 = 4,
    n_channels = 3,
    frequencies = [4.0, 8.0, 12.0, 16.0],
    time_points = [0.0, 0.1, 0.2, 0.3, 0.4],
    offset_g1 = 5.0,
    offset_g2 = 2.0,
    noise = 0.05,
    fs = 256,
)
    tfs = EegFun.TimeFreqData[]
    for p = 1:n_group1
        tf = EegFun._create_test_tf_data(
            file = "participant$p",
            condition = 1,
            condition_name = "cond_1",
            n_channels = n_channels,
            frequencies = frequencies,
            time_points = time_points,
            power_offset = offset_g1,
            noise = noise,
            fs = fs,
        )
        push!(tfs, tf)
    end
    for p = (n_group1+1):(n_group1+n_group2)
        tf = EegFun._create_test_tf_data(
            file = "participant$p",
            condition = 2,
            condition_name = "cond_2",
            n_channels = n_channels,
            frequencies = frequencies,
            time_points = time_points,
            power_offset = offset_g2,
            noise = noise,
            fs = fs,
        )
        push!(tfs, tf)
    end
    return tfs
end

@testset "TF Statistics" begin
    @testset "prepare_stats (TF)" begin
        Random.seed!(42)
        n_participants = 6
        n_channels = 3
        freqs = [4.0, 8.0, 12.0, 16.0]
        times = [0.0, 0.1, 0.2, 0.3, 0.4]

        tfs = _build_tf_test_data(n_participants = n_participants, n_channels = n_channels, frequencies = freqs, time_points = times)

        prepared = EegFun.prepare_stats(tfs; design = :paired)

        @test prepared isa EegFun.TFStatisticalData
        @test length(prepared.data) == 2
        @test prepared.data[1] isa EegFun.TimeFreqData
        @test prepared.data[2] isa EegFun.TimeFreqData

        # 4D data arrays: [participants × electrodes × frequencies × time]
        @test size(prepared.analysis.data[1]) == (n_participants, n_channels, length(freqs), length(times))
        @test size(prepared.analysis.data[2]) == size(prepared.analysis.data[1])

        @test prepared.analysis.design == :paired
        @test prepared.analysis.frequencies == freqs
        @test prepared.analysis.time_points == times

        # Condition 1 mean should be ~5.0, condition 2 ~3.0
        mean1 = sum(prepared.analysis.data[1]) / length(prepared.analysis.data[1])
        mean2 = sum(prepared.analysis.data[2]) / length(prepared.analysis.data[2])
        @test mean1 > mean2
        @test abs(mean1 - 5.0) < 0.5
        @test abs(mean2 - 3.0) < 0.5

        @test prepared.data[1].condition_name == "cond_1"
        @test prepared.data[2].condition_name == "cond_2"
    end

    @testset "prepare_stats (TF) - frequency selection" begin
        Random.seed!(43)
        tfs = _build_tf_test_data(frequencies = [2.0, 4.0, 8.0, 12.0, 20.0, 30.0])

        prepared = EegFun.prepare_stats(tfs; design = :paired, frequency_selection = (4.0, 20.0))

        @test prepared.analysis.frequencies == [4.0, 8.0, 12.0, 20.0]
        @test size(prepared.analysis.data[1], 3) == 4  # 4 frequencies selected
    end

    @testset "prepare_stats (TF) - time selection" begin
        Random.seed!(44)
        tfs = _build_tf_test_data(time_points = [-0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5])

        prepared = EegFun.prepare_stats(tfs; design = :paired, interval_selection = (0.0, 0.3))

        @test prepared.analysis.time_points == [0.0, 0.1, 0.2, 0.3]
        @test size(prepared.analysis.data[1], 4) == 4  # 4 time points
    end

    @testset "prepare_stats (TF) - channel selection and vector intervals" begin
        Random.seed!(45)
        tfs = _build_tf_test_data(
            frequencies = [2.0, 4.0, 8.0, 12.0, 20.0, 30.0],
            time_points = [-0.2, -0.1, 0.0, 0.1, 0.2, 0.3],
            n_channels = 3,
        )

        prepared = EegFun.prepare_stats(
            tfs;
            design = :paired,
            channel_selection = [:Ch1, :Ch2],
            frequency_selection = [4.0, 20.0],
            baseline_interval = [-0.2, 0.0],
        )
        @test EegFun.channel_labels(prepared.data[1]) == [:Ch1, :Ch2]
        @test size(prepared.analysis.data[1], 2) == 2  # 2 channels selected

        prepared_str = EegFun.prepare_stats(tfs; design = :paired, channel_selection = ["Ch2"])
        @test EegFun.channel_labels(prepared_str.data[1]) == [:Ch2]
        @test size(prepared_str.analysis.data[1], 2) == 1
    end

    @testset "prepare_stats (TF) - requires 2 conditions" begin
        Random.seed!(45)
        tfs_one = [EegFun._create_test_tf_data(file = "p$i", condition = 1, condition_name = "cond_1") for i = 1:4]
        @test_throws Exception EegFun.prepare_stats(tfs_one; design = :paired)
    end

    @testset "_compute_t_matrix_tf" begin
        Random.seed!(46)
        n_participants = 8
        n_electrodes = 2
        n_freqs = 3
        n_time = 4

        # Condition A: constant 5.0, Condition B: constant 3.0 → large positive t
        data1 = fill(5.0, n_participants, n_electrodes, n_freqs, n_time) .+ 0.01 .* randn(n_participants, n_electrodes, n_freqs, n_time)
        data2 = fill(3.0, n_participants, n_electrodes, n_freqs, n_time) .+ 0.01 .* randn(n_participants, n_electrodes, n_freqs, n_time)

        t_matrix, df, p_matrix = EegFun._compute_t_matrix_tf(data1, data2, :paired)

        # Dimensions: [electrodes × freqs × time]
        @test size(t_matrix) == (n_electrodes, n_freqs, n_time)
        @test size(p_matrix) == (n_electrodes, n_freqs, n_time)

        @test df == Float64(n_participants - 1)

        @test all(t_matrix .> 10.0)

        @test all(p_matrix .< 0.001)
    end

    @testset "_compute_t_matrix_tf - no difference" begin
        Random.seed!(47)
        n = 10
        data_same = fill(5.0, n, 2, 3, 4)

        t_matrix, df, p_matrix = EegFun._compute_t_matrix_tf(data_same, data_same, :paired)

        # Zero difference → NaN t-values (0/0)
        @test all(isnan, t_matrix)
    end

    @testset "_compute_t_matrix_tf - prepared dispatch" begin
        Random.seed!(48)
        tfs = _build_tf_test_data(n_participants = 5)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        t_matrix, df, p_matrix = EegFun._compute_t_matrix_tf(prepared)

        @test size(t_matrix, 1) == 3  # n_channels
        @test size(t_matrix, 2) == 4  # n_freqs
        @test size(t_matrix, 3) == 5  # n_time
        @test df == 4.0  # 5 participants - 1
    end

    @testset "parametric thresholding (TF)" begin
        t_matrix = zeros(2, 3, 4)
        t_matrix[1, 1, 1] = 3.0   # large positive
        t_matrix[2, 2, 3] = -3.0  # large negative
        t_matrix[1, 3, 4] = 1.5   # moderate positive

        critical_t = fill(2.0, 2, 3, 4)

        mask_pos, mask_neg = EegFun._threshold_t_matrix_parametric(t_matrix, critical_t, :both)

        @test mask_pos[1, 1, 1] == true   # 3.0 > 2.0
        @test mask_neg[2, 2, 3] == true   # -3.0 < -2.0
        @test mask_pos[1, 3, 4] == false  # 1.5 < 2.0
        @test count(mask_pos) == 1
        @test count(mask_neg) == 1
    end

    @testset "parametric thresholding (TF) - right tail" begin
        t_matrix = zeros(2, 2, 2)
        t_matrix[1, 1, 1] = 3.0
        t_matrix[2, 2, 2] = -3.0

        critical_t = fill(2.0, 2, 2, 2)
        mask_pos, mask_neg = EegFun._threshold_t_matrix_parametric(t_matrix, critical_t, :right)

        @test mask_pos[1, 1, 1] == true
        @test mask_neg[2, 2, 2] == false  # ignored for right tail
        @test count(mask_neg) == 0
    end

    @testset "parametric thresholding (TF) - left tail" begin
        t_matrix = zeros(2, 2, 2)
        t_matrix[1, 1, 1] = 3.0
        t_matrix[2, 2, 2] = -3.0

        critical_t = fill(-2.0, 2, 2, 2)
        mask_pos, mask_neg = EegFun._threshold_t_matrix_parametric(t_matrix, critical_t, :left)

        @test mask_pos[1, 1, 1] == false
        @test mask_neg[2, 2, 2] == true
        @test count(mask_pos) == 0
    end

    @testset "parametric thresholding (TF) - in-place" begin
        t_matrix = zeros(2, 2, 3)
        t_matrix[1, 1, 1] = 5.0
        t_matrix[2, 2, 3] = -5.0

        critical_t = fill(2.0, 2, 2, 3)
        mask_pos = falses(2, 2, 3)
        mask_neg = falses(2, 2, 3)

        EegFun._threshold_t_matrix_parametric!(mask_pos, mask_neg, t_matrix, critical_t, :both)

        @test mask_pos[1, 1, 1] == true
        @test mask_neg[2, 2, 3] == true
    end

    @testset "3D BFS clustering - temporal" begin
        mask = falses(2, 3, 5)
        mask[1, 2, 2] = true
        mask[1, 2, 3] = true
        mask[1, 2, 4] = true
        mask[2, 1, 1] = true

        electrodes = [:Ch1, :Ch2]
        frequencies = [4.0, 8.0, 12.0]
        time_points = [0.0, 0.1, 0.2, 0.3, 0.4]
        spatial_conn = sparse(Int[], Int[], Bool[], 2, 2)

        clusters = EegFun._find_clusters_connected_components_tf(mask, electrodes, frequencies, time_points, spatial_conn, :temporal)

        @test length(clusters) == 2  # two separate clusters

        big = findfirst(c -> length(c.pixels) == 3, clusters)
        @test !isnothing(big)
        @test clusters[big].freq_range == (8.0, 8.0)
        @test length(clusters[big].time_indices) == 3

        small = findfirst(c -> length(c.pixels) == 1, clusters)
        @test !isnothing(small)
    end

    @testset "3D BFS clustering - spectral" begin
        mask = falses(1, 4, 1)
        mask[1, 1, 1] = true
        mask[1, 2, 1] = true
        mask[1, 3, 1] = true
        # gap at f=4 → separate cluster
        mask[1, 4, 1] = false

        electrodes = [:Ch1]
        frequencies = [4.0, 8.0, 12.0, 16.0]
        time_points = [0.0]
        spatial_conn = sparse(Int[], Int[], Bool[], 1, 1)

        clusters = EegFun._find_clusters_connected_components_tf(mask, electrodes, frequencies, time_points, spatial_conn, :spectral)

        @test length(clusters) == 1
        @test clusters[1].freq_range == (4.0, 12.0)
    end

    @testset "3D BFS clustering - full connectivity" begin
        mask = falses(2, 2, 2)
        mask[1, 1, 1] = true
        mask[2, 1, 1] = true  # spatial neighbor
        mask[1, 2, 1] = true  # spectral neighbor
        mask[1, 1, 2] = true  # temporal neighbor

        electrodes = [:Ch1, :Ch2]
        frequencies = [4.0, 8.0]
        time_points = [0.0, 0.1]
        spatial_conn = sparse([1, 2], [2, 1], true, 2, 2)

        clusters = EegFun._find_clusters_connected_components_tf(mask, electrodes, frequencies, time_points, spatial_conn, :full)

        @test length(clusters) == 1
        @test length(clusters[1].pixels) == 4
    end

    @testset "_find_clusters_tf (positive + negative)" begin
        mask_pos = falses(2, 2, 3)
        mask_neg = falses(2, 2, 3)
        mask_pos[1, 1, 1] = true
        mask_pos[1, 1, 2] = true
        mask_neg[2, 2, 3] = true

        electrodes = [:Ch1, :Ch2]
        frequencies = [4.0, 8.0]
        time_points = [0.0, 0.1, 0.2]
        spatial_conn = sparse(Int[], Int[], Bool[], 2, 2)

        pos_clusters, neg_clusters =
            EegFun._find_clusters_tf(mask_pos, mask_neg, electrodes, frequencies, time_points, spatial_conn, :temporal)

        @test length(pos_clusters) == 1
        @test pos_clusters[1].polarity == :positive
        @test length(neg_clusters) == 1
        @test neg_clusters[1].polarity == :negative
    end

    @testset "_compute_cluster_statistics (TF)" begin
        t_matrix = ones(2, 2, 3) .* 2.0  # all t-values = 2.0

        cluster = EegFun.TFCluster(
            1,
            [:Ch1],
            [1],
            [1, 2, 3],
            (4.0, 4.0),
            (0.0, 0.2),
            0.0,
            1.0,
            false,
            :positive,
            [CartesianIndex(1, 1, 1), CartesianIndex(1, 1, 2), CartesianIndex(1, 1, 3)],
        )

        updated, stats = EegFun._compute_cluster_statistics([cluster], t_matrix; return_clusters = true)

        @test length(stats) == 1
        @test stats[1] ≈ 6.0  # 3 pixels × 2.0
        @test updated[1].cluster_stat ≈ 6.0
    end

    @testset "_prefilter_mask_by_neighbors! (TF)" begin
        mask = trues(3, 2, 2)

        # Ch1-Ch2 connected, Ch3 isolated
        spatial_conn = sparse([1, 2], [2, 1], true, 3, 3)

        EegFun._prefilter_mask_by_neighbors!(mask, spatial_conn, 1)

        # Ch3 has no spatial neighbors → removed
        @test all(mask[3, :, :] .== false)
        # Ch1 and Ch2 each have 1 neighbor → survive (>= 1)
        @test all(mask[1, :, :] .== true)
        @test all(mask[2, :, :] .== true)
    end

    @testset "empty mask produces no clusters" begin
        mask = falses(2, 3, 4)
        electrodes = [:Ch1, :Ch2]
        frequencies = [4.0, 8.0, 12.0]
        time_points = [0.0, 0.1, 0.2, 0.3]
        spatial_conn = sparse(Int[], Int[], Bool[], 2, 2)

        clusters = EegFun._find_clusters_connected_components_tf(mask, electrodes, frequencies, time_points, spatial_conn, :full)
        @test isempty(clusters)
    end

    @testset "analytic_test (TF)" begin
        Random.seed!(50)
        tfs = _build_tf_test_data(n_participants = 8, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        result = EegFun.analytic_test(prepared; alpha = 0.05)

        @test result isa EegFun.TFAnalyticResult
        @test result.test_info.type == :paired
        @test result.test_info.alpha == 0.05
        @test result.test_info.tail == :both
        @test result.test_info.correction_method == :none

        @test size(result.stat_matrix.t) == (3, 4, 5)  # n_channels × n_freqs × n_time
        @test size(result.stat_matrix.p) == (3, 4, 5)
        @test size(result.masks.positive) == (3, 4, 5)
        @test size(result.masks.negative) == (3, 4, 5)

        # Strong effect: cond1 (5.0) > cond2 (3.0) → positive significance everywhere
        @test count(result.masks.positive) > 0
        @test count(result.masks.negative) == 0  # no negative effect

        @test result.critical_t > 0

        @test length(result.electrodes) == 3
        @test result.frequencies == [4.0, 8.0, 12.0, 16.0]
        @test result.time_points == [0.0, 0.1, 0.2, 0.3, 0.4]
    end

    @testset "analytic_test (TF) - Bonferroni" begin
        Random.seed!(51)
        tfs = _build_tf_test_data(n_participants = 8, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        result_no = EegFun.analytic_test(prepared; alpha = 0.05, correction_method = :no)
        result_bf = EegFun.analytic_test(prepared; alpha = 0.05, correction_method = :bonferroni)

        # Bonferroni should have equal or fewer significant points
        @test count(result_bf.masks.positive) <= count(result_no.masks.positive)
    end

    @testset "analytic_test (TF) - right tail" begin
        Random.seed!(52)
        tfs = _build_tf_test_data(n_participants = 8, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        result = EegFun.analytic_test(prepared; tail = :right)

        # Right tail: can have positive significance but no negative
        @test count(result.masks.negative) == 0
    end

    @testset "analytic_test (TF) - left tail" begin
        Random.seed!(53)
        tfs = _build_tf_test_data(n_participants = 8, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        result = EegFun.analytic_test(prepared; tail = :left)

        # Left tail with cond1 > cond2: no significance expected
        @test count(result.masks.positive) == 0
    end

    @testset "permutation_test (TF) - basic" begin
        Random.seed!(60)
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        result = EegFun.permutation_test(prepared; n_permutations = 50, cluster_type = :temporal)

        @test result isa EegFun.TFClusterPermutationResult
        @test result.test_info.type == :paired
        @test result.test_info.cluster_info.cluster_type == :temporal
        @test result.test_info.cluster_info.n_permutations == 50

        @test size(result.stat_matrix.t) == (3, 4, 5)
        @test size(result.masks.positive) == (3, 4, 5)
        @test size(result.masks.negative) == (3, 4, 5)

        @test length(result.permutation_distribution.positive) == 50
        @test length(result.permutation_distribution.negative) == 50

        @test length(result.electrodes) == 3
        @test result.frequencies == [4.0, 8.0, 12.0, 16.0]
        @test result.time_points == [0.0, 0.1, 0.2, 0.3, 0.4]

        @test result.clusters.positive isa Vector{EegFun.TFCluster}
        @test result.clusters.negative isa Vector{EegFun.TFCluster}
    end

    @testset "permutation_test (TF) - full connectivity" begin
        Random.seed!(61)
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        result = EegFun.permutation_test(prepared; n_permutations = 30, cluster_type = :full)

        @test result isa EegFun.TFClusterPermutationResult
        @test result.test_info.cluster_info.cluster_type == :full
    end

    @testset "permutation_test (TF) - no effect" begin
        Random.seed!(62)
        # Both conditions have same offset → no real effect
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 5.0, noise = 0.5)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        result = EegFun.permutation_test(prepared; n_permutations = 30, cluster_type = :temporal)

        @test result isa EegFun.TFClusterPermutationResult
        # With no effect, significant clusters should be rare/nonexistent
        n_sig = count(c -> c.is_significant, result.clusters.positive) + count(c -> c.is_significant, result.clusters.negative)
        @test n_sig == 0
    end

    @testset "TFStatisticalData show" begin
        Random.seed!(70)
        tfs = _build_tf_test_data(n_participants = 4)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        io = IOBuffer()
        show(io, prepared)
        output = String(take!(io))

        @test contains(output, "TFStatisticalData")
        @test contains(output, "paired")
    end

    @testset "TFClusterPermutationResult show" begin
        Random.seed!(71)
        tfs = _build_tf_test_data(n_participants = 4, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.permutation_test(prepared; n_permutations = 20, cluster_type = :temporal)

        io = IOBuffer()
        show(io, result)
        output = String(take!(io))

        @test contains(output, "TFClusterPermutationResult")
        @test contains(output, "paired")
    end

    @testset "TFAnalyticResult show" begin
        Random.seed!(72)
        tfs = _build_tf_test_data(n_participants = 4, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.analytic_test(prepared)

        io = IOBuffer()
        show(io, result)
        output = String(take!(io))

        @test contains(output, "TFAnalyticResult")
    end

    @testset "nonparametric threshold common (TF)" begin
        Random.seed!(80)
        perm_t = randn(2, 3, 4, 100)

        thresh_pos, thresh_neg = EegFun._compute_nonparametric_threshold_common(perm_t, 0.05, :both)

        @test thresh_pos > 0
        @test thresh_neg > 0
        @test thresh_pos == thresh_neg  # symmetric for :both

        tp_r, tn_r = EegFun._compute_nonparametric_threshold_common(perm_t, 0.05, :right)
        @test isfinite(tp_r) && tp_r > 0
        @test isnan(tn_r)

        tp_l, tn_l = EegFun._compute_nonparametric_threshold_common(perm_t, 0.05, :left)
        @test isnan(tp_l)
        @test isfinite(tn_l) && tn_l > 0

        @test_throws EegFun.EegFunError EegFun._compute_nonparametric_threshold_common(perm_t, 0.05, :invalid)
    end

    @testset "nonparametric thresholding in-place (TF)" begin
        t_matrix = zeros(2, 2, 2)
        t_matrix[1, 1, 1] = 5.0
        t_matrix[2, 2, 2] = -5.0

        mask_pos = falses(2, 2, 2)
        mask_neg = falses(2, 2, 2)

        EegFun._threshold_t_matrix_nonparametric!(mask_pos, mask_neg, t_matrix, 2.0, 2.0, :both)

        @test mask_pos[1, 1, 1] == true   # 5.0 > 2.0
        @test mask_neg[2, 2, 2] == true   # -5.0 < -2.0
        @test count(mask_pos) == 1
        @test count(mask_neg) == 1

        fill!(mask_pos, false)
        fill!(mask_neg, false)
        EegFun._threshold_t_matrix_nonparametric!(mask_pos, mask_neg, t_matrix, 2.0, 2.0, :right)
        @test mask_pos[1, 1, 1] == true
        @test count(mask_neg) == 0

        fill!(mask_pos, false)
        fill!(mask_neg, false)
        EegFun._threshold_t_matrix_nonparametric!(mask_pos, mask_neg, t_matrix, 2.0, 2.0, :left)
        @test count(mask_pos) == 0
        @test mask_neg[2, 2, 2] == true

        t_thresh = fill(2.0, 2, 2, 2)
        fill!(mask_pos, false)
        fill!(mask_neg, false)
        EegFun._threshold_t_matrix_nonparametric!(mask_pos, mask_neg, t_matrix, t_thresh, t_thresh, :both)
        @test mask_pos[1, 1, 1] == true
        @test mask_neg[2, 2, 2] == true
    end

    @testset "critical t-values (TF)" begin
        # With df=9, alpha=0.05, two-tailed: critical t ≈ 2.262
        crit = EegFun._compute_critical_t_values(9.0, (2, 3, 4), 0.05, :both)

        @test size(crit) == (2, 3, 4)
        @test all(crit .≈ crit[1, 1, 1])  # uniform
        @test 2.2 < crit[1, 1, 1] < 2.4   # ~2.262

        crit_nan = EegFun._compute_critical_t_values(NaN, (2, 3, 4))
        @test all(isnan, crit_nan)
    end

    @testset "plot_tf_stats - analytic result" begin
        Random.seed!(90)
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.analytic_test(prepared)

        out = EegFun.plot_tf_stats(result; display_plot = false)
        @test out.fig isa Figure
        @test length(out.axes) == 3  # 3 channels

        out2 = EegFun.plot_tf_stats(result; channel_selection = EegFun.channels(:Ch1), display_plot = false)
        @test length(out2.axes) == 1
    end

    @testset "plot_tf_stats - permutation result" begin
        Random.seed!(91)
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.permutation_test(prepared; n_permutations = 20, cluster_type = :temporal)

        out = EegFun.plot_tf_stats(result; display_plot = false)
        @test out.fig isa Figure
        @test length(out.axes) == 3
    end

    @testset "plot_tf_stats - content modes" begin
        Random.seed!(92)
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.analytic_test(prepared)

        for mode in [:tvalues, :difference, :power_a, :power_b]
            out = EegFun.plot_tf_stats(result; content = mode, display_plot = false)
            @test out.fig isa Figure
        end
    end

    @testset "plot_tf_stats - mask_style modes" begin
        Random.seed!(93)
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.analytic_test(prepared)

        for mode in [:contour, :alpha, :hide, :none]
            out = EegFun.plot_tf_stats(result; mask_style = mode, display_plot = false)
            @test out.fig isa Figure
        end
    end

    @testset "plot_tf_stats - invalid arguments" begin
        Random.seed!(94)
        tfs = _build_tf_test_data(n_participants = 6)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.analytic_test(prepared)

        @test_throws Exception EegFun.plot_tf_stats(result; content = :invalid, display_plot = false)
        @test_throws Exception EegFun.plot_tf_stats(result; mask_style = :invalid, display_plot = false)
    end

    @testset "plot_tf_stats - internal helpers" begin
        Random.seed!(95)
        tfs = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)
        result = EegFun.analytic_test(prepared)

        mat = EegFun._extract_tf_stats_matrix(result, 1, :tvalues)
        @test size(mat) == (4, 5)  # n_freqs × n_time

        mat_diff = EegFun._extract_tf_stats_matrix(result, 1, :difference)
        @test size(mat_diff) == (4, 5)
        @test sum(mat_diff) > 0

        sig = EegFun._extract_tf_significance_mask(result, 1)
        @test sig isa BitMatrix
        @test size(sig) == (4, 5)
    end

    @testset "prepare_stats - auto-detect file-based" begin
        TF_TEST_DIR = EegFun.example_path("data/julia/tf")
        prepared = EegFun.prepare_stats("tf_data", :paired; input_dir = TF_TEST_DIR)
        @test prepared isa EegFun.TFStatisticalData
        @test length(prepared.data) == 2  # 2 conditions
        @test size(prepared.analysis.data[1], 1) == 2  # 2 participants
    end

    @testset "Independent Design - TF Statistics" begin
        Random.seed!(90)
        n_group1 = 3
        n_group2 = 4
        tfs = _build_tf_independent_test_data(n_group1 = n_group1, n_group2 = n_group2, n_channels = 3)

        prepared = EegFun.prepare_stats(tfs; design = :independent)
        @test prepared isa EegFun.TFStatisticalData
        @test prepared.analysis.design == :independent
        @test length(prepared.data) == 2
        @test size(prepared.analysis.data[1], 1) == n_group1
        @test size(prepared.analysis.data[2], 1) == n_group2

        @test_throws EegFun.EegFunError EegFun.prepare_stats(tfs; design = :invalid)

        tfs_too_few = filter(tf -> tf.file in ["participant1", "participant4", "participant5"], tfs)
        @test_throws EegFun.EegFunError EegFun.prepare_stats(tfs_too_few; design = :independent)

        t_mat, df, p_mat =
            EegFun._compute_t_matrix_tf(prepared.analysis.data[1], prepared.analysis.data[2], :independent; compute_p_values = true)
        expected_df = Float64(n_group1 + n_group2 - 2)
        @test df == expected_df
        @test size(t_mat) == (3, 4, 5)  # n_channels × n_freqs × n_times
        @test size(p_mat) == size(t_mat)
        @test all(0.0 .<= p_mat .<= 1.0)

        res_an = EegFun.analytic_test(prepared)
        @test res_an isa EegFun.TFAnalyticResult
        @test res_an.test_info.df == expected_df
        @test size(res_an.masks.positive) == (3, 4, 5)

        res_perm = EegFun.permutation_test(prepared; n_permutations = 20, cluster_type = :temporal)
        @test res_perm isa EegFun.TFClusterPermutationResult
        @test res_perm.test_info.df == expected_df
    end

    @testset "TF Permutation test with nonparametric thresholding and tails" begin
        Random.seed!(91)
        tfs = _build_tf_test_data(n_participants = 4, offset_cond1 = 5.0, offset_cond2 = 2.0, noise = 0.05)
        prepared = EegFun.prepare_stats(tfs; design = :paired)

        res_both = EegFun.permutation_test(
            prepared;
            threshold_method = :nonparametric_common,
            tail = :both,
            n_permutations = 15,
            cluster_type = :temporal,
        )
        @test res_both isa EegFun.TFClusterPermutationResult
        @test res_both.test_info.tail == :both

        res_right = EegFun.permutation_test(
            prepared;
            threshold_method = :nonparametric_common,
            tail = :right,
            n_permutations = 15,
            cluster_type = :temporal,
        )
        @test res_right isa EegFun.TFClusterPermutationResult
        @test res_right.test_info.tail == :right

        res_left = EegFun.permutation_test(
            prepared;
            threshold_method = :nonparametric_common,
            tail = :left,
            n_permutations = 15,
            cluster_type = :temporal,
        )
        @test res_left isa EegFun.TFClusterPermutationResult
        @test res_left.test_info.tail == :left

        # Non-parametric individual thresholding (streaming/reused) + analysis_interval + NaN phase
        prep_iv = EegFun.prepare_stats(tfs; design = :paired, analysis_interval = (0.1, 0.3))
        @test prep_iv.analysis.time_points == [0.1, 0.2, 0.3]
        @test all(isnan, prep_iv.data[1].data_phase.Ch1)

        res_ind = EegFun.permutation_test(
            prep_iv;
            alpha = 0.02,
            cluster_alpha = 0.05,
            threshold_method = :nonparametric_individual,
            n_permutations = 15,
            cluster_type = :temporal,
            rng = Random.Xoshiro(123),
        )
        @test res_ind isa EegFun.TFClusterPermutationResult
        @test res_ind.test_info.alpha == 0.02
        @test res_ind.test_info.cluster_info.cluster_alpha == 0.05

        # ITC baseline_method auto-defaults to :absolute (preserving zeros without NaN)
        itc_tfs = _build_tf_test_data(
            n_participants = 4,
            n_channels = 2,
            frequencies = [4.0, 8.0],
            time_points = [-0.2, -0.1, 0.1, 0.2],
            offset_cond1 = 0.4,
            offset_cond2 = 0.1,
            noise = 0.01,
        )
        for tf in itc_tfs
            tf.method = :wavelet_itc
            tf.data_power.Ch1[end] = 0.0
        end
        prep_itc = EegFun.prepare_stats(itc_tfs; design = :paired, baseline_interval = (-0.2, -0.1))
        @test prep_itc.data[1].baseline.method == :absolute
        @test all(isfinite, prep_itc.analysis.data[1])

        # Frequency vector mismatch across TF objects is caught by _have_same_structure
        tfs_bad_freq = _build_tf_test_data(n_participants = 3, frequencies = [4.0, 8.0])
        tfs_bad_freq[end] =
            EegFun._create_test_tf_data(file = "participant3", condition = 2, condition_name = "cond_2", frequencies = [10.0, 20.0])
        @test_throws EegFun.EegFunError EegFun.prepare_stats(tfs_bad_freq; design = :paired)

        # Channel subsetting in TF prepare_stats subsets grand-average layout to match power/phase columns
        tfs_4ch = _build_tf_test_data(n_participants = 3, n_channels = 4, frequencies = [4.0, 8.0])
        prep_ch_sub = EegFun.prepare_stats(tfs_4ch; design = :paired, channel_selection = EegFun.channels([:Ch1, :Ch3]))
        @test EegFun.channel_labels(prep_ch_sub.data[1]) == [:Ch1, :Ch3]
        @test prep_ch_sub.data[1].layout.data.label == [:Ch1, :Ch3]
        @test prep_ch_sub.data[2].layout.data.label == [:Ch1, :Ch3]
    end

    @testset "One-sample TF tests (:onesample and mu)" begin
        tfs_one = [
            EegFun._create_test_tf_data(
                participant = p,
                file = "p$p",
                condition = 1,
                condition_name = "cond_1",
                power_offset = 4.0,
                noise = 0.2,
            ) for p = 1:6
        ]

        prep_tf_auto = EegFun.prepare_stats(tfs_one)
        @test prep_tf_auto.analysis.design == :onesample
        @test occursin("Design: onesample", sprint(show, prep_tf_auto))
        @test occursin("Null value: 0", sprint(show, prep_tf_auto))

        an_tf_one = EegFun.analytic_test(prep_tf_auto)
        @test an_tf_one.test_info.type == :onesample
        @test an_tf_one.test_info.df == 5.0
        @test all(>(0), an_tf_one.stat_matrix.t)

        perm_tf_one = EegFun.permutation_test(
            prep_tf_auto;
            n_permutations = 30,
            cluster_type = :temporal,
            show_progress = false,
            rng = Random.Xoshiro(11),
        )
        @test perm_tf_one.test_info.type == :onesample
        @test EegFun.plot_tf_stats(an_tf_one; content = :difference, display_plot = false).fig isa Makie.Figure
        @test EegFun.plot_tf_stats(perm_tf_one; content = :tvalues, display_plot = false).fig isa Makie.Figure

        # Baseline + onesample tests baselined TF against mu = 0 (not NaN from baselining zeros)
        tfs_raw = [
            EegFun._create_test_tf_data(
                participant = p,
                file = "p$p",
                condition = 1,
                time_points = [-0.2, -0.1, 0.0, 0.1, 0.2],
                power_offset = 10.0,
                noise = 0.1,
            ) for p = 1:5
        ]
        prep_tf_bl = EegFun.prepare_stats(tfs_raw; baseline_interval = (-0.2, 0.0), baseline_method = :db, mu = 0.0)
        @test all(isfinite, EegFun.analytic_test(prep_tf_bl).stat_matrix.t)
    end

    @testset "permutation_test (TF) - neighbor_criterion override" begin
        Random.seed!(62)
        tfs_nb = _build_tf_test_data(n_participants = 6, offset_cond1 = 5.0, offset_cond2 = 3.0, noise = 0.05)
        for tf in tfs_nb
            tf.layout.data.inc = [20.0, 20.0, 70.0]
            tf.layout.data.azi = [0.0, 90.0, 0.0]
            EegFun.polar_to_cartesian_xy!(tf.layout)
            EegFun.get_neighbors_xy!(tf.layout, 0.35)
        end
        prep_nb = EegFun.prepare_stats(tfs_nb; design = :paired)
        orig_crit = prep_nb.data[1].layout.criterion

        res_tf_nb = EegFun.permutation_test(
            prep_nb;
            n_permutations = 20,
            cluster_type = :full,
            neighbor_criterion = 1.5,
            min_num_neighbors = 1,
            show_progress = false,
            rng = Random.Xoshiro(13),
        )
        @test res_tf_nb isa EegFun.TFClusterPermutationResult
        @test prep_nb.data[1].layout.criterion == orig_crit
        @test_throws EegFun.EegFunError EegFun.permutation_test(
            prep_nb;
            n_permutations = 10,
            neighbor_criterion = 0.0,
            show_progress = false,
        )
    end

end # @testset "TF Statistics"
