# Tests for Residue Iteration Decomposition (RIDE) latency-variable component separation.

using Test
using EegFun
using Statistics
using DataFrames
using Random

@testset "RIDE (Residue Iteration DEcomposition)" begin

    # 1. Shifting Utilities
    @testset "Signal and Matrix Shifting" begin
        v = [1.0, 2.0, 3.0, 4.0, 5.0]

        # In-place shift_signal!
        dest = zeros(5)
        EegFun.shift_signal!(dest, v, 2)
        @test dest == [0.0, 0.0, 1.0, 2.0, 3.0]

        EegFun.shift_signal!(dest, v, -2)
        @test dest == [3.0, 4.0, 5.0, 0.0, 0.0]

        EegFun.shift_signal!(dest, v, 0)
        @test dest == v

        EegFun.shift_signal!(dest, v, 5)
        @test dest == zeros(5)

        EegFun.shift_signal!(dest, v, -10)
        @test dest == zeros(5)

        # Out-of-place shift_signal
        @test EegFun.shift_signal(v, 1) == [0.0, 1.0, 2.0, 3.0, 4.0]
        @test EegFun.shift_signal(v, -1) == [2.0, 3.0, 4.0, 5.0, 0.0]

        # Matrix shifting
        M = [1.0 10.0; 2.0 20.0; 3.0 30.0; 4.0 40.0]
        M_shift = EegFun.shift_matrix(M, 1)
        @test M_shift[:, 1] == [0.0, 1.0, 2.0, 3.0]
        @test M_shift[:, 2] == [0.0, 10.0, 20.0, 30.0]

        M_shift_neg = EegFun.shift_matrix(M, -1)
        @test M_shift_neg[:, 1] == [2.0, 3.0, 4.0, 0.0]
        @test M_shift_neg[:, 2] == [20.0, 30.0, 40.0, 0.0]
    end

    # 2. Woody Filter & Peak Finding
    @testset "Woody Filter & Peak Detection" begin
        # Peak finding
        sig = [0.0, 1.0, 0.5, 2.0, 0.0]
        p_idx, found = EegFun.find_nearest_peak(sig, 2)
        @test found && p_idx == 2
        p_idx2, found2 = EegFun.find_nearest_peak(sig, 5)
        @test found2 && p_idx2 == 4

        # Flat signal has no local peaks
        flat = [1.0, 1.0, 1.0, 1.0]
        _, found_flat = EegFun.find_nearest_peak(flat, 2)
        @test !found_flat

        # positive_only rejects strictly negative local peaks
        neg_sig = [-5.0, -2.0, -4.0]
        _, found_neg_default = EegFun.find_nearest_peak(neg_sig, 2)
        @test found_neg_default
        _, found_neg_pos = EegFun.find_nearest_peak(neg_sig, 2; positive_only = true)
        @test !found_neg_pos

        # Woody filter on synthetic single-channel tensor
        n_samples = 60
        n_trials = 8
        n_channels = 1
        data = zeros(Float64, n_samples, n_channels, n_trials)
        wave = sin.(range(0, 2π, length = 20))
        for t = 1:n_trials
            # Shift wave by t-4
            s_idx = 20 + (t - 4)
            data[s_idx:(s_idx+19), 1, t] .= wave
        end

        lats = EegFun.woody_filter(data, 10)
        @test length(lats) == n_trials
        # Latencies should correlate with trial shift
        @test cor(Float64.(lats), Float64.(1:n_trials)) > 0.9

        # Initial Woody filter picks global xcov peak despite tiny ripple near lag 0
        true_shifts = [-7, -5, -2, 0, 2, 5, 7]
        data_ripple = zeros(Float64, 80, 1, length(true_shifts))
        t_grid = collect(1:80)
        tmpl_ripple = reshape(10.0 .* exp.(-0.5 .* ((t_grid .- 40) ./ 3.0) .^ 2), :, 1)
        for (ti, sh) in enumerate(true_shifts)
            # Strong Gaussian peak at 40 + sh plus tiny high-frequency ripple everywhere
            data_ripple[:, 1, ti] .= 10.0 .* exp.(-0.5 .* ((t_grid .- (40 + sh)) ./ 3.0) .^ 2) .+ 0.05 .* sin.(1.7 .* t_grid .+ ti)
        end
        lats_ripple_tmpl = EegFun.woody_filter(data_ripple, 10; template = tmpl_ripple, rng = MersenneTwister(1))
        @test lats_ripple_tmpl == true_shifts
        lats_ripple_loo = EegFun.woody_filter(data_ripple, 10; rng = MersenneTwister(1))
        @test maximum(abs, lats_ripple_loo .- true_shifts) <= 2

        # RIDE outer iterations stay bounded within ±window_radius
        comp_bounded = EegFun.RideComponent(:C, 4)
        res_bounded = EegFun.ride_decompose(data_ripple, [comp_bounded]; outer_iters = 5, inner_iters = 8, rng = MersenneTwister(2))
        @test maximum(abs, res_bounded.latencies[:, 1]) <= 4
    end

    # 3. Iteration and Decomposition
    @testset "RIDE Iteration & Decomposition" begin
        n_samples = 80
        n_channels = 2
        n_trials = 6

        data = zeros(Float64, n_samples, n_channels, n_trials)
        s_wave = sin.(range(0, 2π, length = 25))
        for t = 1:n_trials
            data[10:34, :, t] .+= s_wave
        end

        # Pre-defined S component
        comp_s = EegFun.RideComponent(:S, zeros(Int, n_trials))
        @test comp_s.name == :S
        @test comp_s.latencies == zeros(Int, n_trials)
        @test comp_s.window_radius == 0

        # Estimated C component
        comp_c = EegFun.RideComponent(:C, 10)
        @test comp_c.name == :C
        @test comp_c.latencies === nothing
        @test comp_c.window_radius == 10

        # Run decomposition
        res = EegFun.ride_decompose(data, [comp_s]; outer_iters = 2, inner_iters = 10, method = :mean)
        @test res isa EegFun.RideResult
        @test res.components == [:S]
        @test size(res.templates) == (n_samples, n_channels, 1)
        @test size(res.residue) == size(data)

        # Median method
        res_med = EegFun.ride_decompose(data, [comp_s]; outer_iters = 2, inner_iters = 10, method = :median)
        @test res_med isa EegFun.RideResult

        # Error handling
        @test_throws EegFun.EegFunError EegFun.ride_decompose(data, [EegFun.RideComponent(:S, zeros(Int, n_trials + 2))])
    end

    # 4. extract_ride (EpochData interface)
    @testset "extract_ride" begin
        n_samples = 50
        n_trials = 5
        n_channels = 3
        epochs = EegFun._create_test_epoch_data(n = n_samples, fs = 100, n_epochs = n_trials, n_channels = n_channels, seed = 1)

        comps = [EegFun.RideComponent(:S, zeros(Int, n_trials))]
        ride_res = EegFun.extract_ride(epochs, comps; outer_iters = 1, inner_iters = 5)

        @test ride_res isa EegFun.RideResult
        @test ride_res isa EegFun.EegFunData
        @test haskey(ride_res, :S)
        @test ride_res[:S] isa EegFun.ErpData
        @test ride_res.erps isa Vector{EegFun.ErpData} && length(ride_res.erps) == 1
        @test size(ride_res.latencies) == (n_trials, 1)
        @test length(EegFun.channel_labels(ride_res[:S])) == n_channels
        @test nrow(ride_res[:S].data) == n_samples
        @test occursin("RIDE_S", ride_res[:S].condition_name)

        # Empty epochs
        empty_epochs = copy(epochs)
        empty_epochs.data = DataFrame[]
        @test_throws EegFun.EegFunError EegFun.extract_ride(empty_epochs, comps)
    end

    # 5. Time window, C-component Woody init, R-component median centering, rng, single trial, and metadata copy
    @testset "RIDE options and edge cases" begin
        n_samples = 100
        n_channels = 2
        n_trials = 12
        fs = 100

        # Synthetic trials with a stimulus-locked S wave (samples 10:25),
        # a latency-jittered C wave (centered near sample 50), and a response-locked R wave (at sample 70 + rt_jitter)
        data = zeros(Float64, n_samples, n_channels, n_trials)
        s_wave = 2.0 .* sin.(range(0, π, length = 16))
        c_wave = 5.0 .* sin.(range(0, π, length = 16))
        r_wave = 3.0 .* sin.(range(0, π, length = 12))
        c_shifts = [-4, -3, -2, -1, 0, 1, 2, 3, 4, -2, 2, 0]
        rt_raw = [68 + (t % 5) for t = 1:n_trials] # non-zero-centered RT sample indices!

        for t = 1:n_trials
            data[10:25, 1, t] .+= s_wave
            c_start = 42 + c_shifts[t]
            data[c_start:(c_start+15), 1, t] .+= c_wave
            r_start = rt_raw[t]
            data[r_start:(r_start+11), 2, t] .+= r_wave
        end

        comp_s = EegFun.RideComponent(:S, zeros(Int, n_trials))
        comp_c = EegFun.RideComponent(:C, 8; time_window = (0.35, 0.65))
        comp_r = EegFun.RideComponent(:R, rt_raw)
        @test comp_c.time_window == (0.35, 0.65)

        # Deterministic reproducibility with explicit rng + C-component latency recovery + R latency centering
        ride_times = collect((0:(n_samples-1)) ./ fs)
        res1 = EegFun.ride_decompose(
            data,
            [comp_s, comp_c, comp_r];
            times = ride_times,
            sample_rate = Float64(fs),
            outer_iters = 3,
            inner_iters = 10,
            rng = MersenneTwister(42),
        )
        res2 = EegFun.ride_decompose(
            data,
            [comp_s, comp_c, comp_r];
            times = ride_times,
            sample_rate = Float64(fs),
            outer_iters = 3,
            inner_iters = 10,
            rng = MersenneTwister(42),
        )
        @test res1.templates == res2.templates
        @test res1.latencies == res2.latencies

        # R-component latencies were centered around round(Int, median(rt_raw)) and offset stored in latency_offsets
        expected_r_offset = round(Int, median(rt_raw))
        @test res1.latency_offsets[3] == expected_r_offset
        @test res1.latencies[:, 3] == rt_raw .- expected_r_offset
        # C-component latencies initialized via woody_filter track the simulated jitter
        @test any(!=(0), res1.latencies[:, 2])
        @test cor(Float64.(res1.latencies[:, 2]), Float64.(c_shifts)) > 0.7

        # Single-trial guard (n_trials == 1)
        data_1trial = data[:, :, 1:1]
        lats_1 = EegFun.woody_filter(data_1trial, 5; rng = MersenneTwister(1))
        @test lats_1 == [0]
        res_1 = EegFun.ride_decompose(
            data_1trial,
            [EegFun.RideComponent(:S, [0]), EegFun.RideComponent(:C, 5)];
            outer_iters = 1,
            inner_iters = 3,
            rng = MersenneTwister(1),
        )
        @test all(isfinite, res_1.templates)

        # extract_ride copies layout and analysis_info independently
        epochs_meta = EegFun._create_test_epoch_data(n = 40, fs = 100, n_epochs = 4, n_channels = 2, seed = 3)
        epochs_meta.analysis_info.reference = :avg
        ride_erps = EegFun.extract_ride(
            epochs_meta,
            [EegFun.RideComponent(:S, zeros(Int, 4)), EegFun.RideComponent(:C, 4; time_window = (-0.1, 0.2))];
            outer_iters = 1,
            inner_iters = 3,
            rng = MersenneTwister(7),
        )
        ride_cp = copy(ride_erps)
        ride_erps[:S].analysis_info.reference = :csd
        ride_erps[:S].layout.data.label[1] = :ModifiedLabel
        @test epochs_meta.analysis_info.reference == :avg
        @test epochs_meta.layout.data.label[1] != :ModifiedLabel

        # RideResult accessors, show, copy, constructors, and dim_order
        @test EegFun.n_samples(ride_cp) == 40
        @test EegFun.n_channels(ride_cp) == 2
        @test length(EegFun.time_vector(ride_cp)) == 40
        @test length(EegFun.channel_labels(ride_cp)) == 2
        @test keys(ride_cp) == [:S, :C]
        @test haskey(ride_cp, :S) && !haskey(ride_cp, :NonExistent)
        @test_throws KeyError ride_cp[:NonExistent]
        @test occursin("RideResult", sprint(show, ride_cp))
        @test ride_cp.templates == ride_erps.templates && ride_cp.erps !== ride_erps.erps

        raw_rr = EegFun.RideResult([:S], zeros(10, 2, 1), zeros(Int, 3, 1), zeros(10, 2, 3), true, 1)
        @test isempty(EegFun.time_vector(raw_rr)) && isempty(EegFun.channel_labels(raw_rr))
        @test !haskey(raw_rr, :S)
        @test_throws EegFun.EegFunError raw_rr[:S]
        @test occursin("none", sprint(show, raw_rr))

        # dim_order permutation matches canonical (:samples, :channels, :trials)
        data_t_s_c = permutedims(data[:, :, 1:4], (3, 1, 2))
        comps_2 = [EegFun.RideComponent(:S, zeros(Int, 4)), EegFun.RideComponent(:C, 4)]
        rr_canon = EegFun.ride_decompose(data[:, :, 1:4], comps_2; outer_iters = 1, inner_iters = 3, rng = MersenneTwister(9))
        rr_perm = EegFun.ride_decompose(
            data_t_s_c,
            comps_2;
            dim_order = (:trials, :samples, :channels),
            outer_iters = 1,
            inner_iters = 3,
            rng = MersenneTwister(9),
        )
        @test rr_perm.templates ≈ rr_canon.templates
        @test_throws EegFun.EegFunError EegFun.ride_decompose(data[:, :, 1:4], comps_2; dim_order = (:bad, :channels, :trials))
    end
end
