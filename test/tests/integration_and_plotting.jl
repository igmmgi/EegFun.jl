# Tests for end-to-end preprocessing pipelines and headless Makie plotting.

using Test
using EegFun
using CairoMakie
using DataFrames
using JLD2
using Random
using CSV
using LinearAlgebra

@testset "Core utilities and headless plotting" begin
    # 1. Pipeline raw data inspection (src/pipelines/utils/utils.jl: check_raw_data)
    @testset "check_raw_data" begin
        bdf_file = EegFun.example_path("data/bdf/example1.bdf")
        hdr = EegFun.read_raw_data(bdf_file; header_only = true)
        n_chan = length(hdr.channel_labels)
        sr = Int(hdr.sample_rate[1])
        n_rec = 40
        short_buf = open(io -> read(io, 256 * (n_chan + 1) + n_rec * n_chan * sr * 3), bdf_file, "r")
        short_buf[237:244] .= codeunits(rpad(string(n_rec), 8))

        redirect_stdio(stdout = devnull, stderr = devnull) do
            mktempdir() do raw_dir
                short_path = joinpath(raw_dir, "short1.bdf")
                write(short_path, short_buf)
                res = EegFun.check_raw_data(raw_dir)
                @test res isa DataFrame
                @test nrow(res) == 1
                @test isfile(joinpath(raw_dir, "check_raw_data.log"))

                raw_bdf = EegFun.read_raw_data(short_path)
                bdf_cnt = EegFun.trigger_count(raw_bdf)
                @test occursin("Raw vs Cleaned", sprint(show, bdf_cnt))
                @test nrow(EegFun.all_data(bdf_cnt)) >= 1

                # Truncated BDF file (header declares 40 records, file has 15.5 records)
                trunc_path = joinpath(raw_dir, "short2_trunc.bdf")
                rec_bytes = n_chan * sr * 3
                hdr_bytes = 256 * (n_chan + 1)
                write(trunc_path, short_buf[1:(hdr_bytes+15*rec_bytes+div(rec_bytes, 2))])
                res_trunc = EegFun.check_raw_data(raw_dir)
                @test nrow(res_trunc) == 2
                row_ok = res_trunc[res_trunc.file .== "short1.bdf", :]
                row_tr = res_trunc[res_trunc.file .== "short2_trunc.bdf", :]
                @test row_ok.issue[1] == ""
                @test row_tr.issue[1] == "*"
                @test row_tr.duration_min[1] == round(15 / 60.0; digits = 2)

                # Unfinalized BDF file (header num_data_records = -1, 12 complete records on disk)
                unclosed_buf = copy(short_buf[1:(hdr_bytes+12*rec_bytes)])
                unclosed_buf[237:244] .= codeunits(rpad("-1", 8))
                unclosed_path = joinpath(raw_dir, "short3_unclosed.bdf")
                write(unclosed_path, unclosed_buf)
                res_unclosed = EegFun.check_raw_data(raw_dir)
                row_unc = res_unclosed[res_unclosed.file .== "short3_unclosed.bdf", :]
                @test row_unc.issue[1] == "*"
                @test row_unc.duration_min[1] == round(12 / 60.0; digits = 2)
            end

            mktempdir() do empty_dir
                @test_throws Exception EegFun.check_raw_data(empty_dir)
            end
        end
    end

    # 2. TriggerInfo show, trigger_count, batch trigger_info, subset & allcomb/epoch helpers
    @testset "TriggerInfo, subset_files, allcomb & epoch helpers" begin
        c_dat = EegFun._create_test_continuous_data(n = 200, fs = 200, n_channels = 2, seed = 10)
        c_dat.data.trigger .= 0
        empty_shown = sprint(show, EegFun.trigger_count(c_dat))
        @test occursin("No non-zero triggers", empty_shown)

        c_dat.data.trigger[20] = 1
        c_dat.data.trigger[60] = 2
        c_dat.data.trigger[120] = 1
        t_cnt = EegFun.trigger_count(c_dat)
        shown = sprint(show, t_cnt)
        @test occursin("1", shown)
        @test occursin("2", shown)

        # mark_epoch_intervals! on Symbol and Vector{Symbol} Bool columns
        c_dat.data.ev_a = falses(nrow(c_dat.data))
        c_dat.data.ev_b = falses(nrow(c_dat.data))
        c_dat.data.ev_a[40] = true
        c_dat.data.ev_b[120] = true
        EegFun.mark_epoch_intervals!(c_dat, :ev_a, (-0.05, 0.05))
        @test any(c_dat.data.ev_a_window)
        EegFun.mark_epoch_intervals!(c_dat, [:ev_a, :ev_b], (-0.05, 0.05); channel_out = :combined_win)
        @test any(c_dat.data.combined_win)

        # condition_parse_epoch with allcomb(...) string expressions + epochs_count
        cfg_dict = Dict(
            "epochs" => Dict(
                "conditions" => [
                    Dict("name" => "CombCond", "trigger_sequences" => "allcomb([1, 2], 10:11, :any, [[3, 4]], 99)"),
                    Dict("name" => "SimpleTrigger", "trigger_sequences" => [[1]]),
                ],
            ),
        )
        conds = EegFun.condition_parse_epoch(cfg_dict)
        @test length(conds) == 2
        @test length(conds[1].trigger_sequences) == 4
        @test_throws Exception EegFun.condition_parse_epoch(
            Dict("epochs" => Dict("conditions" => [Dict("name" => "Bad", "trigger_sequences" => "not_allcomb")])),
        )
        @test_throws Exception EegFun.condition_parse_epoch(
            Dict("epochs" => Dict("conditions" => [Dict("name" => "Bad2", "trigger_sequences" => "allcomb()")])),
        )

        cnt_df = EegFun.epochs_count(c_dat, conds; print_table = false)
        @test cnt_df isa DataFrame
        @test cnt_df.n_epochs[2] == 2

        ep_vec = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 4, n_channels = 2, fs = 100, n = 40, seed = 15)
        for (ci, ed) in enumerate(ep_vec), (ei, df) in enumerate(ed.data)
            df[!, :trigger] = zeros(Int, nrow(df))
            df.trigger[argmin(abs.(df.time))] = ci
            df[!, :bad_a] = fill(ei == 1, nrow(df))
            df[!, :bad_b] = fill(ei == 2, nrow(df))
        end
        ti_vec = EegFun.trigger_info(ep_vec)
        @test length(ti_vec) == 2

        # epochs_table & reject_epochs / reject_epochs! with Vector{Symbol}
        et_df = EegFun.epochs_table(ep_vec; print_table = false)
        @test et_df.n_epochs == [4, 4]
        ep_clean = EegFun.reject_epochs(ep_vec, [:bad_a, :bad_b])
        @test EegFun.n_epochs(ep_clean[1]) == 2
        ep_mut = deepcopy(ep_vec)
        EegFun.reject_epochs!(ep_mut, [:bad_a, :bad_b])
        @test EegFun.n_epochs(ep_mut[1]) == 2

        mktempdir() do tmp
            toml_path = joinpath(tmp, "conds.toml")
            write(toml_path, "[epochs]\n[[epochs.conditions]]\nname = \"C1\"\ntrigger_sequences = [[1]]\n")
            @test EegFun.epochs_count(c_dat, toml_path; print_table = false).n_epochs == [2]

            p1_path = joinpath(tmp, "1_epochs.jld2")
            jldsave(p1_path; data = ep_vec)
            redirect_stdio(stdout = devnull, stderr = devnull) do
                ti_direct = EegFun.trigger_info(p1_path)
                @test length(ti_direct) == 2
                ti_batch = EegFun.trigger_info("epochs"; input_dir = tmp)
                @test length(ti_batch) == 2

                # Batch file subsetting (src/utils/data/subset_files.jl)
                EegFun.subset("epochs"; input_dir = tmp, channel_selection = EegFun.channels([:Ch1]))
                sub_file = joinpath(tmp, "subset_epochs", "1_epochs.jld2")
                @test isfile(sub_file)
                sub_loaded = EegFun.read_data(sub_file)
                @test EegFun.channel_labels(sub_loaded[1]) == [:Ch1]
            end
        end
    end

    # 3. Config parameter documentation & data access helpers (config.jl, access.jl)
    @testset "show_parameter_info & data access helpers" begin
        redirect_stdio(stdout = devnull, stderr = devnull) do
            EegFun.show_parameter_info()
            EegFun.show_parameter_info(parameter_name = "preprocess")
            EegFun.show_parameter_info(parameter_name = "preprocess.ica.percentage_of_data")
            EegFun.show_parameter_info(parameter_name = "nonexistent.parameter")
        end

        ep_vec = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 3, n_channels = 2, fs = 100, n = 20, seed = 8)
        erps_v = EegFun.average_epochs(ep_vec)
        @test nrow(EegFun.all_data(DataFrame[])) == 0
        @test nrow(EegFun.all_data([DataFrame(a = [1, 2]), DataFrame(a = [3])])) == 3
        @test nrow(EegFun.all_data(erps_v)) == 40
        @test nrow(EegFun.all_data(ep_vec[1]; epoch_selection = EegFun.epochs(1:2))) == 40
        @test ncol(EegFun.meta_data(ep_vec[1])) >= 1
        @test ncol(EegFun.channel_data(ep_vec[1])) == 2
        for df in ep_vec[1].data
            df[!, :extra_col] = ones(20)
        end
        @test ncol(EegFun.extra_data(ep_vec[1]; epoch_selection = EegFun.epochs(1:1))) >= 1
        @test :Ch1 in EegFun.all_labels(ep_vec[1], 1)
        @test :Ch1 in EegFun.all_labels(ep_vec[1].data[1])
        @test length(EegFun.time_vector(ep_vec[1], 2)) == 20
        @test length(EegFun.time_vector(erps_v)) == 20
        @test EegFun.channel_labels(erps_v[1], [1:2]) == [:Ch1, :Ch2]
    end

    # 4. Design-aware block permutation matrix generator & TF nonparametric permutations (permutations.jl, clustering.jl)
    @testset "generate_permutation_matrix & TF nonparametric permutations" begin
        rng = MersenneTwister(123)
        df_bal = DataFrame(Subject = repeat(1:3, inner = 4), Item = repeat(1:4, outer = 3), Cond = repeat([1, 2], 6))

        pm_within = EegFun.generate_permutation_matrix(df_bal, :Subject; n_perms = 10, type = :within, rng = rng)
        @test size(pm_within) == (12, 10)
        @test sort(pm_within[:, 1]) == collect(1:12)
        @test sort(pm_within[1:4, 1]) == [1, 2, 3, 4]

        pm_sync = EegFun.generate_permutation_matrix(df_bal, :Item; sync_col = :Subject, n_perms = 10, type = :synchronized, rng = rng)
        @test size(pm_sync) == (12, 10)
        @test sort(pm_sync[:, 1]) == collect(1:12)

        pm_glob = EegFun.generate_permutation_matrix(df_bal, :Subject; n_perms = 10, type = :global, rng = rng)
        @test size(pm_glob) == (12, 10)
        @test sort(pm_glob[:, 1]) == collect(1:12)

        @test size(EegFun.generate_permutation_matrix(df_bal, :Subject; n_perms = 0), 2) == 0
        @test_throws Exception EegFun.generate_permutation_matrix(df_bal, :MissingCol; n_perms = 5)
        @test_throws Exception EegFun.generate_permutation_matrix(df_bal, :Item; n_perms = 5, type = :synchronized)
        @test_throws Exception EegFun.generate_permutation_matrix(
            df_bal[1:11, :],
            :Item;
            sync_col = :Subject,
            n_perms = 5,
            type = :synchronized,
        )
        @test_throws Exception EegFun.generate_permutation_matrix(df_bal, :Subject; n_perms = 5, type = :invalid_type)

        # TF nonparametric_common & nonparametric_individual streaming permutation tests
        tfs = EegFun.TimeFreqData[]
        for p = 1:5, (cond, off) in ((1, 5.0), (2, 1.0))
            push!(
                tfs,
                EegFun._create_test_tf_data(
                    file = "p$p",
                    condition = cond,
                    condition_name = "c$cond",
                    n_channels = 2,
                    frequencies = [8.0, 12.0],
                    time_points = [0.0, 0.1, 0.2],
                    power_offset = off,
                    noise = 0.2,
                ),
            )
        end
        EegFun.get_neighbors_xy!(tfs[1].layout, 1.5)
        for tf in tfs
            tf.layout = copy(tfs[1].layout)
        end
        tf_prep = EegFun.prepare_stats(tfs; design = :paired)
        for tm in (:nonparametric_common, :nonparametric_individual)
            tf_perm = EegFun.permutation_test(
                tf_prep;
                n_permutations = 10,
                threshold_method = tm,
                cluster_type = :spatiotemporal,
                min_num_neighbors = 1,
                show_progress = false,
                rng = MersenneTwister(33),
            )
            @test tf_perm isa EegFun.TFStatsResult
            @test EegFun.frequency_vector(tf_perm) == [8.0, 12.0]
        end
    end

    # 5. Direct LIBSVM / LIBLINEAR binary & multiclass classifier + erp_measurements Tables.jl interface
    @testset "libsvm_classifier & erp_measurements Tables interface" begin
        rng = MersenneTwister(99)
        X_bin = vcat(randn(rng, 20, 4) .- 2.0, randn(rng, 20, 4) .+ 2.0)
        y_bin = vcat(fill(1, 20), fill(2, 20))
        preds_bin = EegFun.libsvm_classifier(X_bin, y_bin, X_bin; cost = 1.0)
        @test sum(preds_bin .== y_bin) / length(y_bin) > 0.9

        X_mc = vcat(randn(rng, 15, 3) .- 3.0, randn(rng, 15, 3), randn(rng, 15, 3) .+ 3.0)
        y_mc = vcat(fill(1, 15), fill(2, 15), fill(3, 15))
        preds_mc = EegFun.libsvm_classifier(X_mc, y_mc, X_mc; cost = 1.0)
        @test sum(preds_mc .== y_mc) / length(y_mc) > 0.85

        @test isempty(EegFun.libsvm_classifier(zeros(0, 3), Int[], zeros(2, 3)))
        @test_throws Exception EegFun.libsvm_classifier(X_bin, y_bin, X_bin; cost = -1.0)
        X_bad = copy(X_bin)
        X_bad[1, 1] = NaN
        @test_throws Exception EegFun.libsvm_classifier(X_bad, y_bin, X_bin)

        erp1 = EegFun._create_test_erp_data(participant = 1, condition = 1)
        erp2 = EegFun._create_test_erp_data(participant = 1, condition = 2)
        meas_vec = EegFun.erp_measurements([erp1, erp2], "mean_amplitude"; analysis_interval = (0.05, 0.2), average_channels = true)
        @test isequal(DataFrame(meas_vec), meas_vec.data)
        @test nrow(DataFrame(meas_vec)) == 2
    end

    # 6. Epoched ICA, subsampling & headless ICA artifact / topography plots (ica/api.jl, plot_ica_artifacts.jl, plot_ica.jl)
    @testset "Epoched ICA & headless ICA artifact component plots" begin
        ep_vec = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 4, n_channels = 3, fs = 100, n = 50, seed = 21)
        lay32 = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi32.csv"))
        EegFun.polar_to_cartesian_xy!(lay32)
        EegFun.polar_to_cartesian_xyz!(lay32)
        lay3 = EegFun.subset_layout(lay32; channel_selection = EegFun.channels(lay32.data.label[1:3]))
        for ed in ep_vec
            for (ci, old_ch) in enumerate([:Ch1, :Ch2, :Ch3])
                new_ch = lay3.data.label[ci]
                for df in ed.data
                    rename!(df, old_ch => new_ch)
                end
            end
            ed.layout = copy(lay3)
        end

        prms = EegFun.IcaPrms(max_iter = 10)
        ica_ep = EegFun.run_ica(ep_vec[1]; percentage_of_data = 60.0, params = prms, rng = MersenneTwister(3))
        @test ica_ep isa EegFun.InfoIca
        @test size(ica_ep.unmixing, 1) == 3
        @test nrow(EegFun.all_data(ica_ep)) == 3

        ica_vec = EegFun.run_ica(ep_vec; remove_duplicates = true, percentage_of_data = 80.0, params = prms, rng = MersenneTwister(4))
        @test ica_vec isa EegFun.InfoIca

        metrics_df = DataFrame(
            Component = [1, 2, 3],
            vEOG_zscore = [3.5, 0.2, -0.4],
            hEOG_zscore = [0.1, -3.2, 0.3],
            z_spatial_kurtosis = [0.5, 0.2, 4.1],
            power_ratio_zscore = [0.2, 3.8, -0.1],
            harmonic_ratio = [1.0, 6.0, 1.2],
            mean_ibi_s = [0.85, NaN, 0.90],
            std_ibi_s = [0.04, NaN, 0.25],
            peak_ratio = [0.92, 0.1, 0.4],
        )
        @test EegFun.plot_eog_component_features(Dict(:vEOG => [1], :hEOG => [2]), metrics_df; display_plot = false).fig isa Makie.Figure
        @test EegFun.plot_eog_component_features(Dict(:vEOG => Int[], :hEOG => Int[]), DataFrame(); display_plot = false).fig isa
              Makie.Figure
        @test EegFun.plot_spatial_kurtosis_components([3], metrics_df; display_plot = false).fig isa Makie.Figure
        @test EegFun.plot_line_noise_components([2], metrics_df; legend = true, display_plot = false).fig isa Makie.Figure
        @test EegFun.plot_ecg_component_features([1], metrics_df; legend = true, display_plot = false).fig isa Makie.Figure

        art_comps = EegFun.ArtifactComponents(Dict(:vEOG => [1], :hEOG => [2]), [1], [2], [3], Int[])
        @test EegFun.plot_artifact_components(ica_ep, art_comps; gridscale = 12, display_plot = false).fig isa Makie.Figure
        empty_art = EegFun.ArtifactComponents(Dict(:vEOG => Int[], :hEOG => Int[]), Int[], Int[], Int[], Int[])
        @test EegFun.plot_artifact_components(ica_ep, empty_art; display_plot = false).fig isa Makie.Figure

        @test EegFun.plot_topography(
            ica_ep;
            component_selection = EegFun.components(1:2),
            use_global_scale = true,
            gridscale = 12,
            display_plot = false,
        ).fig isa Makie.Figure
    end

    # 7. Time-Frequency baseline methods, batch TF baseline & non-mutating dispatches (time_frequency/baseline.jl)
    @testset "TF baseline methods & dispatches" begin
        ep = EegFun._create_test_epoch_data(n = 64, fs = 128, n_epochs = 3, n_channels = 2, seed = 5)
        tf = EegFun.tf_morlet(ep; frequencies = [10.0, 20.0], cycles = 3)
        t_min, t_max = extrema(tf.data_power.time)
        b_win = (t_min, 0.5 * (t_min + t_max))

        for m in (:db, :percent, :relchange, :zscore, :absolute)
            tf_b = EegFun.tf_baseline(tf, b_win; method = m)
            @test tf_b isa EegFun.TimeFreqData
            @test !isnothing(tf_b.baseline)
        end

        # Non-standard / shuffled TF row order fallback in baseline
        tf_shuf = copy(tf)
        tf_shuf.data_power = tf_shuf.data_power[reverse(1:nrow(tf_shuf.data_power)), :]
        for m in (:db, :zscore)
            @test !isnothing(EegFun.tf_baseline(tf_shuf, b_win; method = m).baseline)
        end

        tf_copy = copy(tf)
        EegFun.baseline!(tf_copy; method = :db)
        @test !isnothing(tf_copy.baseline)
        @test_throws Exception EegFun.tf_baseline!(tf_copy, b_win; method = :db)
        @test_throws Exception EegFun.tf_baseline(tf, b_win; method = :not_a_method)

        tf_vec_copy = [copy(tf)]
        EegFun.baseline!(tf_vec_copy; method = :percent)
        @test !isnothing(tf_vec_copy[1].baseline)

        tf_trials = EegFun.tf_morlet(ep; frequencies = [10.0, 20.0], cycles = 3, return_trials = true)
        tf_trials_b = EegFun.tf_baseline(tf_trials; method = :percent)
        @test tf_trials_b isa EegFun.TimeFreqEpochData

        mktempdir() do tmp
            jldsave(joinpath(tmp, "1_tf.jld2"); data = [copy(tf)])
            redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.tf_baseline("tf", b_win; input_dir = tmp, method = :db)
                @test isfile(joinpath(tmp, "tf_baseline_tf", "1_tf.jld2"))
            end
        end
    end

    # 8. Headless ERP errorbar, stat waveforms/heatmap, spherical-spline topography & ERP measurement plots
    @testset "Headless ERP errorbar, stat waveforms/heatmap, topo & measurement plots" begin
        lay = EegFun.read_layout(EegFun.example_path("layouts/biosemi/biosemi32.csv"))
        EegFun.polar_to_cartesian_xy!(lay)
        EegFun.polar_to_cartesian_xyz!(lay)
        chs = lay.data.label[1:6]
        lay6 = EegFun.subset_layout(lay; channel_selection = EegFun.channels(chs))

        t_vec = collect(-0.1:0.02:0.3)
        n_t = length(t_vec)
        erps = EegFun.ErpData[]
        for p = 1:4, (cond, amp) in ((1, 5.0), (2, 0.5))
            df = DataFrame(
                time = t_vec,
                sample = 1:n_t,
                condition = fill(cond, n_t),
                condition_name = fill("Cond$cond", n_t),
                participant = fill(p, n_t),
            )
            rng_p = MersenneTwister(50 * p + cond)
            for (ci, ch) in enumerate(chs)
                df[!, ch] = (amp + 0.3 * ci) .* exp.(-((t_vec .- 0.12) ./ 0.05) .^ 2) .+ 0.15 .* randn(rng_p, n_t)
            end
            push!(erps, EegFun.ErpData("p$p", cond, "Cond$cond", df, copy(lay6), 50, EegFun.AnalysisInfo(), 20))
        end

        r_eb = EegFun.plot_erp_errorbar(erps; layout = :single, channel_selection = EegFun.channels(chs[1]), display_plot = false)
        @test r_eb.fig isa Makie.Figure
        r_eb_grid = EegFun.plot_erp_errorbar(
            erps;
            layout = :grid,
            error_bars = :within_sem,
            average_channels = true,
            channel_selection = EegFun.channels(chs[1:2]),
            display_plot = false,
        )
        @test r_eb_grid.fig isa Makie.Figure
        r_eb_single = EegFun.plot_erp_errorbar(erps[1]; channel_selection = EegFun.channels(chs[1]), display_plot = false)
        @test r_eb_single.fig isa Makie.Figure

        fig_mut = Makie.Figure()
        ax_mut = Makie.Axis(fig_mut[1, 1])
        EegFun.plot_erp!(fig_mut, ax_mut, erps[1]; channel_selection = EegFun.channels(chs[1]))
        ax_mut2 = Makie.Axis(fig_mut[1, 2])
        EegFun.plot_erp_errorbar!(fig_mut, ax_mut2, erps; channel_selection = EegFun.channels(chs[1]))

        # plot_erp_stats (difference wave, offset, SE bands, t-values, critical-t, significance positions) & plot_stat_heatmap
        prep = EegFun.prepare_stats(erps; design = :paired)
        stat_res = EegFun.analytic_test(prep)
        @test EegFun.plot_erp_stats(
            stat_res;
            channel_selection = EegFun.channels(chs[1:2]),
            layout = :grid,
            plot_erp = true,
            plot_difference = true,
            difference_offset = -3.0,
            plot_se = true,
            plot_significance = true,
            significance_position = :bottom,
            display_plot = false,
        ).fig isa Makie.Figure
        @test EegFun.plot_erp_stats(
            stat_res;
            channel_selection = EegFun.channels(chs[1]),
            plot_erp = false,
            plot_difference = false,
            plot_tvalues = true,
            plot_critical_t = true,
            plot_significance = true,
            significance_position = :zero,
            display_plot = false,
        ).fig isa Makie.Figure

        hm_res = EegFun.plot_stat_heatmap(stat_res; figure_title = "Analytic T-Map", mask_style = :hide, display_plot = false)
        @test hm_res.fig isa Makie.Figure

        perm_res = EegFun.permutation_test(prep; n_permutations = 10, show_progress = false, rng = MersenneTwister(11))
        hm_perm = EegFun.plot_stat_heatmap(perm_res; time_unit = :ms, display_plot = false)
        @test hm_perm.fig isa Makie.Figure

        # Spherical spline & alternative interpolation methods + highlight_channels in plot_topography
        hl_group = [(channels = chs[1:2], color = :yellow, size = 10, label = true)]
        for interp in (:spherical_spline, :nearest, :shepard, :multiquadratic)
            rt = EegFun.plot_topography(
                erps[1];
                interval_selection = EegFun.times(0.08, 0.16),
                method = interp,
                gridscale = 14,
                highlight_channels = hl_group,
                display_plot = false,
            )
            @test rt.fig isa Makie.Figure
        end

        r_scrub = EegFun.plot_topography(erps[1]; scrubber = true, gridscale = 12, display_plot = false, interactive = false)
        @test r_scrub.fig isa Makie.Figure

        for mtype in ("mean_amplitude", "max_peak_latency")
            rm = EegFun.plot_erp_measurements(
                erps[1:2],
                mtype;
                analysis_interval = (0.05, 0.2),
                baseline_interval = (-0.1, 0.0),
                channel_selection = EegFun.channels(chs[1:2]),
                average_channels = (mtype == "max_peak_latency"),
                display_plot = false,
            )
            @test rm.fig isa Makie.Figure
        end

        mktempdir() do tmp
            jld_path = joinpath(tmp, "1_erps.jld2")
            jld_path2 = joinpath(tmp, "2_erps.jld2")
            jldsave(jld_path; data = erps[1:2])
            jldsave(jld_path2; data = erps[3:4])
            rm_file = EegFun.plot_erp_measurements(
                jld_path,
                "mean_amplitude";
                analysis_interval = (0.05, 0.2),
                channel_selection = EegFun.channels(chs[1]),
                display_plot = false,
            )
            @test rm_file.fig isa Makie.Figure

            reb_file = EegFun.plot_erp_errorbar("erps"; input_dir = tmp, channel_selection = EegFun.channels(chs[1]), display_plot = false)
            @test reb_file.fig isa Makie.Figure

            r_erp_file = EegFun.plot_erp(jld_path; channel_selection = EegFun.channels(chs[1]), display_plot = false)
            @test r_erp_file.fig isa Makie.Figure

            r_topo_file = EegFun.plot_topography(
                "erps";
                input_dir = tmp,
                interval_selection = EegFun.times(0.08, 0.16),
                gridscale = 12,
                display_plot = false,
            )
            @test r_topo_file[1].fig isa Makie.Figure
        end
    end

    # 9. Tables interface, repair_info, show methods, and channel_metrics edge cases
    @testset "Tables, repair_info, show methods, and channel_metrics" begin
        erp_s = EegFun._create_test_erp_data(participant = 1, condition = 1, n_channels = 12)
        EegFun.polar_to_cartesian_xyz!(erp_s.layout)
        EegFun.get_neighbors_xyz!(erp_s.layout, 1.2)
        ep_m = EegFun._create_test_epoch_data(n = 40, n_epochs = 3, n_channels = 4)
        tf_s = EegFun._create_test_tf_data(n_channels = 2)

        # Tables.jl + DataFrames trait/forwarding methods (src/utils/tables.jl)
        @test EegFun.Tables.istable(typeof(erp_s))
        @test EegFun.Tables.columnaccess(typeof(erp_s))
        @test EegFun.Tables.rowaccess(typeof(erp_s))
        @test nrow(erp_s) == nrow(erp_s.data)
        @test ncol(erp_s) == ncol(erp_s.data)
        @test names(erp_s) == names(erp_s.data)
        @test describe(erp_s) isa DataFrame
        @test nrow(ep_m) == 3 * 40
        @test ncol(ep_m) == ncol(ep_m.data[1])
        @test names(ep_m) == names(ep_m.data[1])
        @test describe(ep_m) isa DataFrame
        @test length(first(ep_m, 2)) == 2
        @test length(last(ep_m, 2)) == 2
        @test DataFrame(tf_s) isa DataFrame
        @test EegFun.Tables.istable(Vector{EegFun.ErpData})
        @test EegFun.Tables.columnaccess(Vector{EegFun.ErpData})
        @test EegFun.Tables.rowaccess(Vector{EegFun.ErpData})
        @test !isempty(collect(EegFun.Tables.rows([erp_s])))
        @test !isnothing(EegFun.Tables.schema([erp_s]))

        # Rich show methods (src/types/core.jl & src/pipelines/utils/repair_info.jl)
        meas_res = EegFun.erp_measurements(erp_s, "mean_amplitude"; analysis_interval = (0.05, 0.2), baseline_interval = (-0.1, 0.0))
        @test contains(sprint(show, meas_res), "ErpMeasurementsResult")

        cond_rich = EegFun.EpochCondition(
            name = "RichCond",
            trigger_sequences = [[1, 2], [1, 3]],
            reference_index = 2,
            timing_pairs = [(1, 2)],
            min_interval = 0.1,
            max_interval = 1.5,
            mask_before_trigger = 99,
            mask_after_trigger = 98,
        )
        @test contains(sprint(show, cond_rich), "Timing pairs")
        @test contains(sprint(show, erp_s.layout), "showing first 3 and last 3")
        nb_plain = Dict{Symbol,EegFun.Neighbors}(pairs(erp_s.layout.neighbors))
        @test contains(sprint(show, MIME("text/plain"), nb_plain), "showing first 3 and last 3")

        # EpochRepairInfo, ChannelRepairInfo, ArtifactInfo show with populated data
        EegFun.polar_to_cartesian_xyz!(ep_m.layout)
        EegFun.get_neighbors_xyz!(ep_m.layout, 1.5)
        ep_rep = EegFun.create_epoch_repair_info(ep_m, Dict(1 => [:Ch1]), Dict(2 => [:Ch2]), :neighbor_interpolation, ep_m.layout.neighbors)
        @test contains(sprint(show, ep_rep), "Neighbors used")
        cont_rep = EegFun.ContinuousRepairInfo("c_rep", :neighbor_interpolation, [:Ch1], [:Ch2])
        ch_rep_info = EegFun.ChannelRepairInfo(cont_rep, [ep_rep])
        @test contains(sprint(show, ch_rep_info), "Continuous level")
        art_comp = EegFun.ArtifactComponents(Dict(:vEOG => [1]), Int[], Int[], Int[], Int[])
        rej_item = EegFun.detect_bad_epochs_automatic(ep_m; abs_criterion = 1e6)
        art_full = EegFun.ArtifactInfo([cont_rep], [rej_item], art_comp)
        @test contains(sprint(show, art_full), "ICA components removed")

        # Non-contiguous sample selection & Float32 columns in channel_metrics
        c_f32 = EegFun._create_test_continuous_data(n = 60, fs = 100, n_channels = 3)
        c_f32.data[!, :Ch1] = Float32.(c_f32.data.Ch1)
        c_f32.data[!, :Ch3] .= 5.0 # constant channel -> ss == 0 branch
        non_contig_sel = x -> [i in (2, 5, 9, 14, 20, 27) for i = 1:nrow(x)]
        cm_nc = EegFun.correlation_matrix(c_f32; sample_selection = non_contig_sel)
        @test nrow(cm_nc) == 3
        cm_contig_f32 = EegFun.correlation_matrix(c_f32)
        @test nrow(cm_contig_f32) == 3
        X_nc = EegFun._extract_channel_sample_matrix(c_f32.data, [2, 5, 9, 14], [:Ch1, :Ch2])
        @test size(X_nc) == (4, 2)
        X_contig = EegFun._extract_channel_sample_matrix(c_f32.data, collect(1:10), [:Ch1, :Ch2])
        @test size(X_contig) == (10, 2)
    end

    @testset "Pre-1.0 Bug Fix Regressions" begin
        # 1.1 & 1.3: Spherical spline max_repair_perc all-or-nothing, adjacent noisy neighbors, and repair_artifacts! -> reject_epochs!
        lay10 = EegFun.read_layout("biosemi16.csv")
        ep16 = EegFun._create_test_epoch_data(n = 60, n_epochs = 4, n_channels = 16)
        ep16.layout = copy(lay10)
        for (i, ch) in enumerate(lay10.data.label)
            for df in ep16.data
                rename!(df, Symbol("Ch$i") => ch)
            end
        end
        chs16 = EegFun.channel_labels(ep16)
        # Epoch 1: 2 adjacent bad channels (<= max(1, round(0.15 * 16)) = 2) -> repaired even though adjacent!
        ep16.data[1][!, chs16[1]] .= 300.0
        ep16.data[1][!, chs16[2]] .= 300.0
        # Epoch 2: 6 bad channels (> max_repair_perc = 0.15) -> skipped all-or-nothing, then rejected!
        for k = 1:6
            ep16.data[2][!, chs16[k]] .= 300.0
        end
        rej16 = EegFun.detect_bad_epochs_automatic(ep16; abs_criterion = 150.0, z_criterion = 0.0)
        EegFun.repair_artifacts!(ep16, rej16; method = :spherical_spline, max_repair_perc = 0.15)
        @test sort(rej16.repaired[1]) == sort([chs16[1], chs16[2]])
        @test !haskey(rej16.repaired, 2) && length(rej16.skipped[2]) == 6
        cleaned16 = EegFun.reject_epochs(ep16, rej16)
        @test EegFun.n_epochs(cleaned16) == 3 # Epoch 1 (repaired) is KEPT; only Epoch 2 (skipped) is rejected!

        # 1.2: NaN / Inf flagged across continuous and epoch detectors
        sig_nan = [0.0, 0.0, NaN, 0.0, Inf, 0.0]
        @test EegFun._is_extreme_value(sig_nan, 100.0) == [false, false, true, false, true, false]
        @test EegFun._is_step_value(sig_nan, 100.0)[3] && EegFun._is_step_value(sig_nan, 100.0)[4]
        @test any(EegFun._is_peak_to_peak(sig_nan, 100.0, 2))
        ep_nan = EegFun._create_test_epoch_data(n = 40, n_epochs = 5, n_channels = 2)
        ep_nan.data[3][10, :Ch1] = NaN
        @test 3 in EegFun.unique_epochs(EegFun.detect_bad_epochs_automatic(ep_nan; abs_criterion = 0.0, z_criterion = 3.0))

        # 1.5: channel_average ROI polar coordinates not distorted by 3D bounding-box shift
        lay_b72 = EegFun.read_layout("biosemi72.csv")
        fz_idx = findfirst(==(:Fz), lay_b72.data.label)
        fz_inc_orig = lay_b72.data[fz_idx, :inc]
        roi_lay = EegFun._layout_from_groups(lay_b72, [[:Fz]], [:ROI_Fz]; reduce = true)
        @test isapprox(roi_lay.data[1, :inc], fz_inc_orig; atol = 1e-6)

        # 1.7: resample preserves colliding & adjacent identical onset triggers; InfoIca reusable across datasets
        c_trig = EegFun._create_test_continuous_data(n = 200, fs = 1000, n_channels = 2)
        fill!(c_trig.data.trigger, 0)
        c_trig.data.trigger[10] = 7
        c_trig.data.trigger[12] = 7 # distinct second onset 2 ms later -> collides/adjacent at 250 Hz
        c_res = EegFun.resample(c_trig, 250)
        @test length(EegFun.search_sequence(c_res.data.trigger, [[7]])) == 2

        c_ica_a = EegFun._create_test_continuous_data(n = 300, fs = 250, n_channels = 4, seed = 11)
        c_ica_b = EegFun._create_test_continuous_data(n = 300, fs = 250, n_channels = 4, seed = 22)
        ica_shared = EegFun.run_ica(c_ica_a; n_components = 3, params = EegFun.IcaPrms(max_iter = 5))
        orig_b = copy(c_ica_b.data.Ch1)
        EegFun.subtract_ica_components!(c_ica_a, ica_shared; component_selection = EegFun.components([1]))
        EegFun.subtract_ica_components!(c_ica_b, ica_shared; component_selection = EegFun.components([1]))
        @test c_ica_b.data.Ch1 != orig_b

        # Pure 50 Hz sinusoidal IC at fs = 500 Hz (2 * 50 < Nyquist, zero 100 Hz harmonic) is detected
        t500 = (0:999) ./ 500.0
        df_ln = DataFrame(
            time = collect(t500),
            sample = 1:1000,
            Ch1 = 25.0 .* sin.(2π .* 50.0 .* t500),
            Ch2 = randn(MersenneTwister(1), 1000),
            Ch3 = randn(MersenneTwister(2), 1000),
            Ch4 = randn(MersenneTwister(3), 1000),
        )
        lay4 = EegFun.Layout(DataFrame(label = [:Ch1, :Ch2, :Ch3, :Ch4], inc = zeros(4), azi = zeros(4)), nothing, nothing, nothing)
        dat_ln = EegFun.ContinuousData("ln", df_ln, lay4, 500, EegFun.AnalysisInfo(sample_rate = 500.0))
        ica_ln = EegFun.InfoIca(
            "ln",
            Matrix{Float64}(I, 4, 4),
            Matrix{Float64}(I, 4, 4),
            Matrix{Float64}(I, 4, 4),
            fill(0.25, 4),
            1.0,
            zeros(4),
            [:IC1, :IC2, :IC3, :IC4],
            Dict{Int,Matrix{Float64}}(),
            lay4,
            falses(4),
        )
        ln_found, _ = EegFun.identify_line_noise_components(dat_ln, ica_ln; line_freq = 50.0, z_threshold = 1.5)
        @test 1 in ln_found

        # 1.8: pipeline_report handles epoch_summary.jld2 fallback and ignores grand_average_erps.jld2
        mktempdir() do rep_dir
            e_sub = [EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100)]
            JLD2.jldsave(joinpath(rep_dir, "sub01_erps.jld2"); data = e_sub)
            JLD2.jldsave(joinpath(rep_dir, "grand_average_erps.jld2"); data = e_sub)
            JLD2.jldsave(
                joinpath(rep_dir, "epoch_summary.jld2");
                data = DataFrame(
                    file = ["sub01"],
                    condition = [1],
                    condition_name = ["cond_1"],
                    n_epochs_raw = [40],
                    n_epochs_corrected = [36],
                    percentage = [90.0],
                ),
            )
            html_out = EegFun.pipeline_report(rep_dir; include_plots = false)
            @test isfile(html_out)
            csv_df = DataFrame(CSV.File(joinpath(rep_dir, "pipeline_qc_summary.csv")))
            @test csv_df.participant == ["sub01"] && csv_df.epochs_original[1] == 40 && csv_df.epochs_kept[1] == 36
        end

        # 1.9: erp_measurements(average_channels = true) pools waveforms first & preserves single-trial covariates
        t_roi = collect(range(0.0, 1.0; step = 0.01))
        df_roi = DataFrame(
            time = t_roi,
            sample = 1:length(t_roi),
            Ch1 = exp.(-((t_roi .- 0.2) ./ 0.03) .^ 2) .* 10.0,
            Ch2 = -exp.(-((t_roi .- 0.2) ./ 0.03) .^ 2) .* 10.0,
        )
        lay_roi = EegFun.Layout(DataFrame(label = [:Ch1, :Ch2], inc = [0.0, 0.0], azi = [0.0, 0.0]), nothing, nothing, nothing)
        erp_cancel = EegFun.ErpData("roi", 1, "c1", df_roi, lay_roi, 100, EegFun.AnalysisInfo(), 10)
        meas_pool = EegFun.erp_measurements(erp_cancel, "max_peak_amplitude"; average_channels = true)
        @test isapprox(meas_pool.data[1, :dv_channels], 0.0; atol = 1e-10) # pooled (Ch1+Ch2)/2 === 0, whereas mean(max(Ch1), max(Ch2)) would be 5.0!

        ep_cov = EegFun._create_test_epoch_data(n = 30, n_epochs = 2, n_channels = 2)
        ep_cov.data[1][!, :rt] .= 0.42
        ep_cov.data[2][!, :rt] .= 0.58
        meas_cov = EegFun.erp_measurements(ep_cov, "mean_amplitude")
        @test :rt in propertynames(meas_cov.data) && meas_cov.data.rt ≈ [0.42, 0.58]

        # 1.10 & 1.11: jackknife Ulrich & Miller analytic_test correction, permutation_test guard, and Bonferroni critical_t
        jk_c1 = EegFun.ErpData[]
        jk_c2 = EegFun.ErpData[]
        for (p, v1, v2) in ((1, 5.0, 1.0), (2, 8.0, 2.0), (3, 11.0, 4.0), (4, 16.0, 3.0))
            e1 = EegFun._create_test_erp_data(participant = p, condition = 1, n_channels = 2, fs = 100)
            e2 = EegFun._create_test_erp_data(participant = p, condition = 2, n_channels = 2, fs = 100)
            e1.data.Ch1 .= v1
            e2.data.Ch1 .= v2
            push!(jk_c1, e1)
            push!(jk_c2, e2)
        end
        raw_prep = EegFun.prepare_stats(vcat(jk_c1, jk_c2); design = :paired)
        jk_all = EegFun.jackknife_average(vcat(jk_c1, jk_c2))
        jk_prep = EegFun.prepare_stats(jk_all; design = :paired)
        @test EegFun.analytic_test(jk_prep).stat_matrix.t ≈ EegFun.analytic_test(raw_prep).stat_matrix.t atol = 1e-10
        @test_throws EegFun.EegFunError EegFun.permutation_test(jk_prep; n_permutations = 10, show_progress = false)

        an_none = EegFun.analytic_test(raw_prep; correction_method = :none)
        an_bonf = EegFun.analytic_test(raw_prep; correction_method = :bonferroni)
        @test an_bonf.critical_t > an_none.critical_t

        # 1.14 & 1.15: Leading/interleaved extra channels never dropped or misclassified; print_config(::PipelineConfig)
        df_inter =
            DataFrame(time = [0.0, 0.1], sample = [1, 2], VEOG = [1.0, 2.0], Ch1 = [3.0, 4.0], mid_aux = [5.0, 6.0], Ch2 = [7.0, 8.0])
        c_inter = EegFun.ContinuousData("inter", df_inter, lay_roi, 10, EegFun.AnalysisInfo())
        @test EegFun.meta_labels(c_inter) == [:time, :sample]
        @test EegFun.channel_labels(c_inter) == [:Ch1, :Ch2]
        @test EegFun.extra_labels(c_inter) == [:VEOG, :mid_aux]
        io_cfg = IOBuffer()
        EegFun.print_config(EegFun.PipelineConfig(), io_cfg)
        @test occursin("[preprocess]", String(take!(io_cfg)))

        # 1.16: Plotting crashes fixed (axis_type = :origin, polar-only measurement GUI, xscale = :log10, one-sided critical_t)
        erp_polar = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100)
        erp_polar.layout = EegFun.Layout(
            DataFrame(label = EegFun.channel_labels(erp_polar), inc = [30.0, 45.0, 60.0], azi = [0.0, 90.0, -90.0]),
            nothing,
            nothing,
            nothing,
        )
        @test EegFun.plot_erp(erp_polar; axis_type = :origin, display_plot = false).fig isa Figure
        @test EegFun.plot_erp_measurement_gui(erp_polar; display_plot = false).fig isa Figure
        f_inf = EegFun.create_highpass_filter(1.0, 250.0)
        @test EegFun.plot_filter_response(f_inf; xscale = :log10, display_plot = false).fig isa Figure
        tf_log = EegFun._create_test_tf_data(fs = 100, n_channels = 2)
        @test EegFun.plot_tf(tf_log; xscale = :log10, display_plot = false).fig isa Figure
        an_left = EegFun.analytic_test(raw_prep; tail = :left)
        @test EegFun.plot_erp_stats(an_left; plot_tvalues = true, plot_critical_t = true, display_plot = false).fig isa Figure
    end

    @testset "SemVer 1.0 Section 2 API & JLD2 Regressions" begin
        # 2.2: Non-integer Float64 sample_rate across EegData and RsaData
        c_frac = EegFun._create_test_continuous_data(n = 100, fs = 600.615, n_channels = 2, seed = 1)
        @test EegFun.sample_rate(c_frac) === 600.615
        ep_frac = EegFun._create_test_epoch_data(n = 40, fs = 600.615, n_epochs = 3, n_channels = 2, seed = 1)
        @test EegFun.sample_rate(ep_frac) === 600.615
        erp_frac = EegFun.average_epochs(ep_frac)
        @test EegFun.sample_rate(erp_frac) === 600.615

        # 2.3: time_vector on TimeFreqData & TimeFreqEpochData returns unique sorted times (matching frequency_vector)
        tf_d = EegFun._create_test_tf_data(frequencies = [4.0, 8.0, 12.0], time_points = [-0.1, 0.0, 0.1, 0.2], n_channels = 2)
        @test EegFun.time_vector(tf_d) == [-0.1, 0.0, 0.1, 0.2]
        @test length(EegFun.time_vector(tf_d)) == 4 && length(EegFun.frequency_vector(tf_d)) == 3
        tf_ep = EegFun._create_test_tf_epoch_data(frequencies = [4.0, 8.0], time_points = [0.0, 0.1, 0.2], n_epochs = 2, n_channels = 2)
        @test EegFun.time_vector(tf_ep) == [0.0, 0.1, 0.2]
        @test EegFun.time_vector(tf_ep, 2) == [0.0, 0.1, 0.2]

        # 2.4: FilterInfo tuple cutoff_freq & aligned default orders (LP = 3, HP = 1)
        fi_lp_def = EegFun.create_lowpass_filter(30.0, 256.0)
        fi_hp_def = EegFun.create_highpass_filter(0.1, 256.0)
        @test fi_lp_def.order == 3 && fi_hp_def.order == 1
        fi_bp = EegFun.FilterInfo(:bp, fi_lp_def.filter_object, :iir, (1.0, 30.0), 256.0, 2, nothing, 2.0)
        @test fi_bp.cutoff_freq === (1.0, 30.0)
        @test EegFun.plot_filter_response(fi_bp; display_plot = false).fig isa Figure

        # 2.5: RideResult <: EegFunData, extract_ride, dim_order, save_data/read_data, and plot_erp
        ep_ride = EegFun._create_test_epoch_data(n = 30, fs = 100, n_epochs = 4, n_channels = 2, seed = 9)
        comps_ride = [EegFun.RideComponent(:S, zeros(Int, 4)), EegFun.RideComponent(:C, 3)]
        ride_res = EegFun.extract_ride(ep_ride, comps_ride; outer_iters = 1, inner_iters = 3, rng = MersenneTwister(1))
        @test ride_res isa EegFun.EegFunData
        @test ride_res[:S] isa EegFun.ErpData && ride_res[:C] isa EegFun.ErpData
        @test EegFun.n_channels(ride_res) == 2 && EegFun.n_samples(ride_res) == 30
        @test EegFun.plot_erp(ride_res; display_plot = false).fig isa Figure
        arr_ride = EegFun.ride_decompose(
            Array(ep_ride),
            comps_ride;
            dim_order = (:trials, :samples, :channels),
            outer_iters = 1,
            inner_iters = 3,
            rng = MersenneTwister(1),
        )
        @test arr_ride.templates ≈ ride_res.templates

        # 2.1 & 2.6: Silent JLD2 loading/upgrading, Tables.jl on ErpMeasurementsResult, and MVPA/RSA accessors
        mktempdir() do d
            ride_path = EegFun.save_data(joinpath(d, "ride_test"), ride_res)
            loaded_ride = EegFun.read_data(ride_path)
            @test loaded_ride isa EegFun.RideResult && loaded_ride[:S].data == ride_res[:S].data

            meas_res = EegFun.erp_measurements(erp_frac, "mean_amplitude")
            csv_p = CSV.write(joinpath(d, "meas.csv"), meas_res)
            @test isfile(csv_p) && nrow(CSV.read(csv_p, DataFrame)) == nrow(meas_res.data)
        end

        ep_mvpa = [
            EegFun.create_synthetic_epochs(1, 1, "c1", 6; n_timepoints = 15, sample_rate = 100, seed = 1),
            EegFun.create_synthetic_epochs(1, 2, "c2", 6; n_timepoints = 15, sample_rate = 100, seed = 2),
        ]
        dec_res = EegFun.decode_libsvm(ep_mvpa; n_iterations = 1, n_folds = 2, show_progress = false, rng = MersenneTwister(1))
        rsa_res = EegFun.rsa(ep_mvpa)
        @test EegFun.n_channels(dec_res) == 3 && EegFun.n_samples(dec_res) == 15 && length(EegFun.time_vector(dec_res)) == 15
        @test EegFun.n_channels(rsa_res) == 3 && EegFun.n_samples(rsa_res) == 15 && EegFun.sample_rate(rsa_res) == 100.0
    end
end
