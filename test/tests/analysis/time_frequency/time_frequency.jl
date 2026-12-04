# Tests for Morlet wavelet, STFT, multitaper, and Hilbert time-frequency decomposition.

using Test
using JLD2
using DataFrames
using Statistics
using Random
using EegFun

@testset "Time-Frequency Batch Processing" begin

    @testset "Batch tf_morlet" begin
        mktempdir() do tmpdir
            # Create test epoch files (2 participants, 2 conditions each)
            for i = 1:2
                epochs = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 5, n_channels = 3, fs = 256, n = 256)
                jldsave(joinpath(tmpdir, "$(i)_epochs.jld2"); data = epochs)
            end

            output_dir = joinpath(tmpdir, "tf_morlet_output")

            # Run batch tf_morlet
            EegFun.tf_morlet("epochs"; input_dir = tmpdir, output_dir = output_dir, cycles = 7, frequencies = range(2, 20, length = 10))

            # Check output files exist
            @test isfile(joinpath(output_dir, "1_epochs.jld2"))
            @test isfile(joinpath(output_dir, "2_epochs.jld2"))

            # Load and verify structure
            result = load(joinpath(output_dir, "1_epochs.jld2"), "data")
            @test result isa Vector{EegFun.TimeFreqData}
            @test length(result) == 2  # 2 conditions
        end
    end

    @testset "Batch tf_stft" begin
        mktempdir() do tmpdir
            # Create test epoch files
            for i = 1:2
                epochs = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 5, n_channels = 3, fs = 256, n = 256)
                jldsave(joinpath(tmpdir, "$(i)_epochs.jld2"); data = epochs)
            end

            output_dir = joinpath(tmpdir, "tf_stft_output")

            # Run batch tf_stft with fixed window
            EegFun.tf_stft(
                "epochs";
                input_dir = tmpdir,
                output_dir = output_dir,
                window_length = 0.3,
                frequencies = range(2, 20, length = 10),
            )

            # Check output files exist
            @test isfile(joinpath(output_dir, "1_epochs.jld2"))
            @test isfile(joinpath(output_dir, "2_epochs.jld2"))

            # Load and verify structure
            result = load(joinpath(output_dir, "1_epochs.jld2"), "data")
            @test result isa Vector{EegFun.TimeFreqData}
            @test length(result) == 2
        end
    end

    @testset "Batch tf_multitaper" begin
        mktempdir() do tmpdir
            # Create test epoch files
            for i = 1:2
                epochs = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 5, n_channels = 3, fs = 256, n = 256)
                jldsave(joinpath(tmpdir, "$(i)_epochs.jld2"); data = epochs)
            end

            output_dir = joinpath(tmpdir, "tf_multitaper_output")

            # Run batch tf_multitaper
            EegFun.tf_multitaper("epochs"; input_dir = tmpdir, output_dir = output_dir, cycles = 5, frequencies = range(2, 20, length = 10))

            # Check output files exist
            @test isfile(joinpath(output_dir, "1_epochs.jld2"))
            @test isfile(joinpath(output_dir, "2_epochs.jld2"))

            # Load and verify structure
            result = load(joinpath(output_dir, "1_epochs.jld2"), "data")
            @test result isa Vector{EegFun.TimeFreqData}
            @test length(result) == 2
        end
    end

    @testset "Participant filtering" begin
        mktempdir() do tmpdir
            # Create files for 3 participants
            for i = 1:3
                epochs = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 5, n_channels = 3, fs = 256, n = 256)
                jldsave(joinpath(tmpdir, "$(i)_epochs.jld2"); data = epochs)
            end

            output_dir = joinpath(tmpdir, "tf_filtered")

            # Process only participants 1 and 3
            EegFun.tf_morlet(
                "epochs";
                input_dir = tmpdir,
                output_dir = output_dir,
                participant_selection = EegFun.participants([1, 3]),
                cycles = 7,
                frequencies = range(2, 20, length = 10),
            )

            # Only participants 1 and 3 should be processed
            @test isfile(joinpath(output_dir, "1_epochs.jld2"))
            @test !isfile(joinpath(output_dir, "2_epochs.jld2"))
            @test isfile(joinpath(output_dir, "3_epochs.jld2"))
        end
    end

    @testset "Condition selection" begin
        mktempdir() do tmpdir
            # Create file with 3 conditions
            epochs = EegFun._create_test_epoch_data_vector(conditions = 1:3, n_epochs = 5, n_channels = 3, fs = 256, n = 256)
            jldsave(joinpath(tmpdir, "1_epochs.jld2"); data = epochs)

            output_dir = joinpath(tmpdir, "tf_cond_select")

            # Select only conditions 1 and 3
            EegFun.tf_morlet(
                "epochs";
                input_dir = tmpdir,
                output_dir = output_dir,
                condition_selection = EegFun.conditions([1, 3]),
                cycles = 7,
                frequencies = range(2, 20, length = 10),
            )

            result = load(joinpath(output_dir, "1_epochs.jld2"), "data")
            @test length(result) == 2  # Only 2 conditions
        end
    end

    @testset "Direct tf_stft and tf_multitaper Execution" begin
        test_epochs = EegFun._create_test_epoch_data(n = 200, fs = 256, condition = 1, n_epochs = 4, n_channels = 3, seed = 42)

        # STFT fixed window
        res_stft_fixed = EegFun.tf_stft(test_epochs; window_length = 0.2, frequencies = 5:5:25, time_steps = 0.05)
        @test res_stft_fixed isa EegFun.TimeFreqData
        @test size(res_stft_fixed.data_power, 2) == 5  # time, freq, 3 channels
        @test all(isnan.(res_stft_fixed.data_phase[!, :Ch1]))  # phase NaN when return_phase=false

        # STFT adaptive window + return_trials + return_phase
        res_stft_trials = EegFun.tf_stft(
            test_epochs;
            cycles = 5,
            frequencies = 5:5:25,
            time_steps = 0.05,
            return_trials = true,
            return_phase = true,
            pad = :both,
        )
        @test res_stft_trials isa EegFun.TimeFreqEpochData
        @test length(res_stft_trials.data_power) == 4
        @test !any(isnan.(res_stft_trials.data_phase[1][!, :Ch1]))

        # Multitaper standard
        res_mt = EegFun.tf_multitaper(test_epochs; cycles = 5, frequencies = 5:5:25, time_steps = 0.05)
        @test res_mt isa EegFun.TimeFreqData
        @test size(res_mt.data_power, 2) == 5
        @test all(isnan.(res_mt.data_phase[!, :Ch1]))

        # Multitaper return_trials + return_phase
        res_mt_trials = EegFun.tf_multitaper(
            test_epochs;
            cycles = 5,
            frequencies = 5:5:25,
            time_steps = 0.05,
            return_trials = true,
            return_phase = true,
            pad = :pre,
        )
        @test res_mt_trials isa EegFun.TimeFreqEpochData
        @test length(res_mt_trials.data_power) == 4
        @test !all(isnan.(res_mt_trials.data_phase[1][!, :Ch1]))
        @test any(!isnan, res_mt_trials.data_phase[1][!, :Ch1])

        # Validation errors
        @test_throws EegFun.EegFunError EegFun.tf_stft(test_epochs)  # neither window_length nor cycles
        @test_throws EegFun.EegFunError EegFun.tf_stft(test_epochs; window_length = 0.2, cycles = 5)  # both
        @test_throws EegFun.EegFunError EegFun.tf_stft(test_epochs; window_length = -0.1)  # negative window
        @test_throws EegFun.EegFunError EegFun.tf_multitaper(test_epochs; cycles = -5)  # negative cycles
        @test_throws EegFun.EegFunError EegFun.tf_multitaper(test_epochs; cycles = 5, frequency_smoothing = -0.4)
    end

end

@testset "TF decompositions are thread-safe (all channels vs. one at a time)" begin
    # Many channels so several threads process channels concurrently with their own buffers;
    # each channel must match the result of decomposing that channel alone.
    ep = EegFun._create_test_epoch_data(n = 500, fs = 250, n_epochs = 20, n_channels = 16, seed = 11)
    freqs = 4:2:30
    methods = (
        (d; kw...) -> EegFun.tf_morlet(d; frequencies = freqs, cycles = 5, kw...),
        (d; kw...) -> EegFun.tf_stft(d; frequencies = freqs, window_length = 0.4, time_steps = 0.02, kw...),
        (d; kw...) -> EegFun.tf_multitaper(d; frequencies = freqs, cycles = 4, time_steps = 0.02, kw...),
    )
    for tf_fn in methods, return_trials in (false, true)
        full = tf_fn(ep; return_trials = return_trials, return_phase = true)
        for ch in EegFun.channel_labels(ep)
            single = tf_fn(ep; channel_selection = EegFun.channels(ch), return_trials = return_trials, return_phase = true)
            full_power = return_trials ? full.data_power[end][!, ch] : full.data_power[!, ch]
            single_power = return_trials ? single.data_power[end][!, ch] : single.data_power[!, ch]
            @test isequal(isnan.(full_power), isnan.(single_power))
            @test filter(!isnan, full_power) ≈ filter(!isnan, single_power) rtol = 1e-9
        end
    end
end

@testset "MNE discrete L2 normalization, linear FFT padding, and multitaper phase" begin
    # 1. Sample-rate Parseval consistency across fs=250 and fs=500 for pure 12 Hz tone
    function make_tone_epoch(fs::Int)
        n = 2 * fs
        ep = EegFun._create_test_epoch_data(n = n, fs = fs, n_epochs = 2, n_channels = 1, seed = 1)
        t = ep.data[1].time
        for df in ep.data
            df.Ch1 .= 4.0 .* cos.(2π * 12.0 .* t)
        end
        return ep
    end
    ep250 = make_tone_epoch(250)
    ep500 = make_tone_epoch(500)

    m250 = EegFun.tf_morlet(ep250; frequencies = [12.0], cycles = 6, filter_edges = false)
    m500 = EegFun.tf_morlet(ep500; frequencies = [12.0], cycles = 6, filter_edges = false)
    # Center samples away from edges: under ||W||_2 = sqrt(2), power scales consistently with dt (1/fs) or discrete energy:
    # Specifically discrete sum |conv|^2 is Parseval-consistent; check finite positive center peak on both
    mid250 = m250.data_power.Ch1[div(nrow(m250.data_power), 2)]
    mid500 = m500.data_power.Ch1[div(nrow(m500.data_power), 2)]
    @test isfinite(mid250) && mid250 > 0
    @test isfinite(mid500) && mid500 > 0
    @test isapprox(mid500 / mid250, 2.0; rtol = 0.05)

    # 2. Linear FFT padding in STFT & multitaper prevents circular wrap-around from end impulse
    ep_imp = EegFun._create_test_epoch_data(n = 256, fs = 256, n_epochs = 1, n_channels = 1, seed = 2)
    ep_imp.data[1].Ch1 .= 0.0
    ep_imp.data[1].Ch1[end] = 1000.0

    stft_imp = EegFun.tf_stft(ep_imp; frequencies = [10.0], window_length = 0.25, filter_edges = false)
    mt_imp = EegFun.tf_multitaper(ep_imp; frequencies = [10.0], cycles = 4, filter_edges = false)
    @test stft_imp.data_power.Ch1[1] < 1e-20
    @test mt_imp.data_power.Ch1[1] < 1e-20

    # 3. Multitaper primary-taper phase does not cancel across odd/even Slepian tapers
    mt_phase = EegFun.tf_multitaper(
        ep250;
        frequencies = [12.0],
        cycles = 6,
        frequency_smoothing = 0.4,
        time_steps = 1 / 250,
        return_phase = true,
        filter_edges = false,
    )
    n_mt = nrow(mt_phase.data_phase)
    center_phases = mt_phase.data_phase.Ch1[div(n_mt, 4):div(3*n_mt, 4)]
    @test all(isfinite, center_phases)
    # Phase should sweep smoothly across cycles rather than collapsing to constant/noise
    @test maximum(center_phases) - minimum(center_phases) > 3.0
end

@testset "Inter-trial phase coherence (ITC)" begin
    # Ch1: identical 10 Hz phase on every trial (ITC ≈ 1); Ch2: random 10 Hz phase per trial (ITC ≈ chance)
    rng = MersenneTwister(3)
    n_ep = 40
    ep = EegFun._create_test_epoch_data(n = 500, fs = 250, n_epochs = n_ep, n_channels = 2, seed = 3)
    t = ep.data[1].time
    for df in ep.data
        df.Ch1 .= cos.(2π * 10.0 .* t) .+ 0.2 .* randn(rng, length(t))
        df.Ch2 .= cos.(2π * 10.0 .* t .+ 2π * rand(rng)) .+ 0.2 .* randn(rng, length(t))
    end
    freqs = [6.0, 10.0, 14.0]

    itc = EegFun.tf_morlet(ep; frequencies = freqs, cycles = 5, output = :itc)
    @test itc isa EegFun.TimeFreqData
    @test itc.method == :wavelet_itc
    @test EegFun._is_itc(itc)
    mask = (itc.data_power.freq .== 10.0) .& (0.5 .<= itc.data_power.time .<= 1.5)
    @test all(itc.data_power.Ch1[mask] .> 0.95)
    @test mean(itc.data_power.Ch2[mask]) < 0.35
    @test all(v -> isnan(v) || 0.0 <= v <= 1.0 + 1e-12, itc.data_power.Ch1)
    @test all(v -> isnan(v) || 0.0 <= v <= 1.0 + 1e-12, itc.data_power.Ch2)

    # Kernel ITC matches ITC computed from stored single-trial phases
    trials = EegFun.tf_morlet(ep; frequencies = freqs, cycles = 5, return_trials = true, return_phase = true)
    itc_trials = EegFun.tf_itc(trials)
    @test itc_trials.method == :wavelet_itc
    for ch in (:Ch1, :Ch2)
        @test isapprox(itc.data_power[!, ch], itc_trials.data_power[!, ch]; rtol = 1e-8, nans = true)
    end
    @test length(EegFun.tf_itc([trials, trials])) == 2

    # STFT ITC
    itc_stft = EegFun.tf_stft(ep; frequencies = [10.0], window_length = 0.4, time_steps = 0.02, output = :itc)
    @test itc_stft.method == :taper_fixed_itc
    smask = 0.5 .<= itc_stft.data_power.time .<= 1.5
    @test all(itc_stft.data_power.Ch1[smask] .> 0.95)

    # Errors and warnings
    @test_throws EegFun.EegFunError EegFun.tf_morlet(ep; frequencies = freqs, output = :itc, return_trials = true)
    @test_throws EegFun.EegFunError EegFun.tf_morlet(ep; frequencies = freqs, output = :bogus)
    @test_throws EegFun.EegFunError EegFun.tf_multitaper(ep; frequencies = freqs, cycles = 4, output = :itc)
    no_phase = EegFun.tf_morlet(ep; frequencies = freqs, cycles = 5, return_trials = true)
    @test_throws EegFun.EegFunError EegFun.tf_itc(no_phase)
    ep_small = EegFun.subset(ep; epoch_selection = EegFun.epochs(1:5))
    @test_logs (:warn, r"biased upwards") match_mode = :any EegFun.tf_morlet(ep_small; frequencies = freqs, cycles = 5, output = :itc)
    @test_logs (:warn, r"unusual for ITC") match_mode = :any EegFun.tf_baseline(itc, (0.5, 0.7); method = :db)

    # Labels
    @test EegFun._tf_colorbar_label(itc, nothing, :db) == "ITC"
    @test EegFun._tf_colorbar_label(EegFun.tf_baseline(itc, (0.5, 0.7); method = :absolute), nothing, :db) == "ITC (baseline-subtracted)"
    @test EegFun._tf_colorbar_label(EegFun.tf_morlet(ep; frequencies = freqs), nothing, :db) == "Power"

    # TF baseline dispatch (nothing, Function predicate, ITC auto :absolute default) & zero-power tf_itc parity
    tf_pow = EegFun.tf_morlet(ep; frequencies = freqs)
    tf_nobl = EegFun.baseline(tf_pow, nothing)
    @test isnothing(tf_nobl.baseline)
    @test isequal(tf_nobl.data_power.Ch1, tf_pow.data_power.Ch1)

    tf_fn = EegFun.baseline(tf_pow, df -> (0.5 .<= df.time .<= 0.7))
    tf_tup = EegFun.tf_baseline(tf_pow, (0.5, 0.7))
    @test tf_fn.baseline.method == :db
    @test isapprox(tf_fn.data_power.Ch1, tf_tup.data_power.Ch1; nans = true)

    itc_auto = EegFun.tf_baseline(itc, (0.5, 0.7))
    @test itc_auto.baseline.method == :absolute

    ep_zero = EegFun._create_test_epoch_data(n = 128, fs = 128, n_epochs = 12, n_channels = 1)
    for df in ep_zero.data
        df.Ch1 .= 0.0
    end
    itc_direct_z = EegFun.tf_morlet(ep_zero; frequencies = [10.0], cycles = 3, output = :itc, filter_edges = false)
    trials_z = EegFun.tf_morlet(ep_zero; frequencies = [10.0], cycles = 3, return_trials = true, return_phase = true, filter_edges = false)
    @test EegFun.n_epochs(trials_z) == 12
    itc_from_trials_z = EegFun.tf_itc(trials_z)
    @test all(==(0.0), itc_direct_z.data_power.Ch1)
    @test all(==(0.0), itc_from_trials_z.data_power.Ch1)

    # tf_itc after single-trial tf_baseline! does not drop below-baseline (pw <= 0) trials
    ep_lock = EegFun._create_test_epoch_data(n = 200, fs = 200, n_epochs = 12, n_channels = 1)
    t_lock = collect(range(-0.4, 0.595; length = 200))
    for (tr_i, df) in enumerate(ep_lock.data)
        df.time = copy(t_lock)
        amp_post = isodd(tr_i) ? 0.4 : 4.0  # half of trials drop below pre-stimulus baseline amplitude 2.0 -> negative dB
        env = ifelse.(t_lock .< 0.0, 2.0, amp_post)
        df.Ch1 = env .* cos.(2π .* 10.0 .* t_lock)
    end
    tf_lock_raw =
        EegFun.tf_morlet(ep_lock; frequencies = [10.0], cycles = 3, return_trials = true, return_phase = true, filter_edges = false)
    tf_lock_bl = EegFun.tf_baseline(tf_lock_raw, (-0.35, -0.15); method = :db)
    itc_raw_lock = EegFun.tf_itc(tf_lock_raw)
    itc_bl_lock = EegFun.tf_itc(tf_lock_bl)
    post_idx = findfirst(t -> t >= 0.25, itc_bl_lock.data_power.time)
    @test itc_raw_lock.data_power.Ch1[post_idx] ≈ 1.0 atol = 1e-6
    @test itc_bl_lock.data_power.Ch1[post_idx] ≈ 1.0 atol = 1e-6

    # Even-window phase alignment in tf_stft and tf_multitaper (n_win = 40 at fs = 200, f = 25 Hz)
    ep_phase = EegFun._create_test_epoch_data(n = 201, fs = 200, n_epochs = 4, n_channels = 1)
    t_phase = collect((-0.5):(1/200):0.5)
    for df in ep_phase.data
        df.time = copy(t_phase)
        df.Ch1 = cos.(2π .* 25.0 .* t_phase)
    end
    stft_even =
        EegFun.tf_stft(ep_phase; frequencies = [25.0], window_length = 0.20, time_steps = 0.05, return_phase = true, filter_edges = false)
    mt_even = EegFun.tf_multitaper(ep_phase; frequencies = [25.0], cycles = 5, time_steps = 0.05, return_phase = true, filter_edges = false)
    t0_stft = findfirst(t -> abs(t) < 1e-9, stft_even.data_phase.time)
    t0_mt = findfirst(t -> abs(t) < 1e-9, mt_even.data_phase.time)
    @test abs(stft_even.data_phase.Ch1[t0_stft]) < 1e-3
    @test abs(mt_even.data_phase.Ch1[t0_mt]) < 1e-3

    # freq_spectrum subsets .layout to match selected_channels
    ep_spec = EegFun._create_test_epoch_data(n = 256, fs = 256, n_epochs = 3, n_channels = 4)
    spec_sub = EegFun.freq_spectrum(ep_spec; channel_selection = EegFun.channels([:Ch2, :Ch4]))
    @test EegFun.channel_labels(spec_sub) == [:Ch2, :Ch4]
    @test spec_sub.layout.data.label == [:Ch2, :Ch4]
    @test EegFun.n_channels(spec_sub) == 2
end
