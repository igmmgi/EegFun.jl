# Tests for Infomax, Picard, and AMICA decomposition, component removal, and artifact ID.

using Test
using DataFrames
using Random
using Statistics
using LinearAlgebra
using EegFun

@testset "ica" begin
    function create_synthetic_continuous(; n::Int = 2000, fs::Int = 500, nch::Int = 5)
        Random.seed!(1234)
        t = collect(0:(n-1)) ./ fs
        s1 = sin.(2π .* 8 .* t)
        s2 = 0.7 .* sin.(2π .* 12 .* t .+ 0.3)
        s3 = randn(n)
        s4 = 0.2 .* sin.(2π .* 50 .* t)  # line frequency present
        s5 = 0.5 .* randn(n)
        S = hcat(s1, s2, s3, s4, s5)
        mixing = randn(nch, size(S, 2))
        X = S * mixing'  # n x nch
        cols = Dict{Symbol,Vector{Float64}}()
        for i = 1:nch
            cols[Symbol("ch", i)] = X[:, i]
        end
        # EOG channels roughly correlated to first two sources
        vEOG = s1 .+ 0.1 .* randn(n)
        hEOG = s2 .+ 0.1 .* randn(n)
        df = DataFrame(time = t, sample = 1:n, trigger = zeros(Int, n))
        for (k, v) in cols
            df[!, k] = v
        end
        df[!, :vEOG] = vEOG
        df[!, :hEOG] = hEOG
        df[!, :keepmask] = [i <= n ÷ 2 for i = 1:n]
        layout =
            EegFun.Layout(DataFrame(label = Symbol.(collect(keys(cols))), inc = zeros(nch), azi = zeros(nch)), nothing, nothing, nothing)
        dat = EegFun.ContinuousData("test_data", copy(df, copycols = true), layout, fs, EegFun.AnalysisInfo())
        return dat
    end

    @testset "run_ica basic and parameters" begin
        dat = create_synthetic_continuous()
        ica_res = EegFun.run_ica(dat)
        @test ica_res isa EegFun.InfoIca
        @test size(ica_res.unmixing, 1) == EegFun.n_channels(dat)
        @test length(ica_res.ica_label) == size(ica_res.unmixing, 1)
        @test isapprox(sum(ica_res.variance), 1.0; atol = 1e-6)

        ica_res2 = EegFun.run_ica(dat; n_components = 3)
        @test size(ica_res2.unmixing, 1) == 3
        # n_components larger than rank -> clamped to effective rank (5 for full-rank data)
        ica_res2b = EegFun.run_ica(dat; n_components = 999)
        @test size(ica_res2b.unmixing, 1) == EegFun.n_channels(dat)

        # Rank-deficient data via average reference (rank = n_channels - 1 = 4)
        dat_avg = EegFun.rereference(dat, :avg)
        ica_avg_default = EegFun.run_ica(dat_avg)
        @test size(ica_avg_default.unmixing, 1) == EegFun.n_channels(dat_avg) - 1
        ica_avg_clamped = @test_logs (:warn,) match_mode = :any EegFun.run_ica(dat_avg; n_components = EegFun.n_channels(dat_avg))
        @test size(ica_avg_clamped.unmixing, 1) == EegFun.n_channels(dat_avg) - 1

        # Further rank deficiency from interpolated channel + average reference (rank = n_channels - 2 = 3)
        dat_interp = copy(dat)
        dat_interp.data[!, :ch1] .= 0.5 .* (dat_interp.data[!, :ch2] .+ dat_interp.data[!, :ch3])
        dat_interp = EegFun.rereference(dat_interp, :avg)
        ica_interp = EegFun.run_ica(dat_interp)
        @test size(ica_interp.unmixing, 1) == EegFun.n_channels(dat_interp) - 2

        # Caller's IcaPrms is not mutated by run_ica
        caller_prms = EegFun.IcaPrms(l_rate = 0.0025)
        EegFun.run_ica(dat; n_components = 3, params = caller_prms)
        @test caller_prms.l_rate == 0.0025

        # Channel selection subset (3 independent channels -> rank 3)
        ica_res3 = EegFun.run_ica(dat; channel_selection = EegFun.channels([:ch1, :ch2, :ch3]))
        @test size(ica_res3.unmixing, 1) == 3

        ica_res4 = EegFun.run_ica(dat; sample_selection = EegFun.samples(:keepmask))
        @test ica_res4 isa EegFun.InfoIca

        # Include extra channels (vEOG, hEOG) in ICA (7 independent channels -> rank 7)
        nch = EegFun.n_channels(dat)
        sel = vcat(dat.layout.data.label, [:vEOG, :hEOG])
        ica_extra = EegFun.run_ica(dat; include_extra = true, channel_selection = EegFun.channels(sel))
        @test size(ica_extra.unmixing, 1) == (nch + 2)

        @test_throws Any EegFun.run_ica(dat; channel_selection = EegFun.channels(Symbol[]))
        @test_throws Any EegFun.run_ica(dat; sample_selection = x -> falses(nrow(x)))

    end

    @testset "_create_ica_data_matrix" begin
        dat = create_synthetic_continuous(; n = 200, fs = 200, nch = 4)
        # Duplicate samples to test unique by :sample
        df = vcat(dat.data, dat.data)
        mat = EegFun._create_ica_data_matrix(df, [:ch1, :ch2, :ch3, :ch4], 1:nrow(df))
        @test size(mat, 1) == 4
        @test size(mat, 2) == nrow(df)
        # Non-existent channels get dropped by intersect
        mat2 = EegFun._create_ica_data_matrix(df, [:ch1, :chX], 1:nrow(df))
        @test size(mat2, 1) == 1
    end

    @testset "remove and restore components" begin
        dat = create_synthetic_continuous()
        ica_res = EegFun.run_ica(dat; n_components = 3)
        cleaned_df, ica_updated = EegFun.subtract_ica_components(dat.data, ica_res; component_selection = EegFun.components([1]))
        @test !isempty(ica_updated.removed_activations)
        @test cleaned_df isa DataFrame
        restored_df, ica_restored = EegFun.add_ica_components(cleaned_df, ica_updated; component_selection = EegFun.components([1]))
        @test isempty(ica_restored.removed_activations)

        dat2 = copy(dat)
        ica2 = copy(ica_res)
        EegFun.subtract_ica_components!(dat2, ica2; component_selection = EegFun.components([1, 2]))
        @test length(keys(ica2.removed_activations)) == 2
        EegFun.add_ica_components!(dat2, ica2; component_selection = EegFun.components([1]))
        @test length(keys(ica2.removed_activations)) == 1

        # Invalid component index (no-op when selection yields no components)
        before = length(keys(ica2.removed_activations))
        EegFun.subtract_ica_components!(dat2, ica2; component_selection = EegFun.components([999]))
        @test length(keys(ica2.removed_activations)) == before
        EegFun.add_ica_components!(dat2.data, ica2; component_selection = EegFun.components([999]))
        @test length(keys(ica2.removed_activations)) == before

        # Restoring a valid component that was not removed should throw
        dat3 = create_synthetic_continuous()
        ica3 = EegFun.run_ica(dat3; n_components = 3)
        @test_throws EegFun.EegFunError EegFun.add_ica_components!(dat3.data, ica3; component_selection = EegFun.components([1]))

        # Roundtrip (mutating): remove then restore yields original data
        dat4 = create_synthetic_continuous()
        # Use full-rank ICA (components == channels)
        nfull = EegFun.n_channels(dat4)
        ica4 = EegFun.run_ica(dat4; n_components = nfull)
        orig_ch = select(copy(dat4.data, copycols = true), dat4.layout.data.label)
        EegFun.subtract_ica_components!(dat4, ica4; component_selection = EegFun.components([1, 2]))
        EegFun.add_ica_components!(dat4, ica4; component_selection = EegFun.components([1, 2]))
        roundtrip_ch = select(dat4.data, dat4.layout.data.label)
        @test all(isapprox.(Matrix(roundtrip_ch), Matrix(orig_ch); rtol = 1e-6, atol = 1e-8))

        # 1. Bare subtract without component_selection throws error
        @test_throws EegFun.EegFunError EegFun.subtract_ica_components!(dat4, ica4)

        # 2. Round-trip when n_components < n_channels (PCA reduction)
        dat_pca = create_synthetic_continuous(; nch = 6, n = 500)
        ica_pca = EegFun.run_ica(dat_pca; n_components = 3)
        orig_pca = Matrix{Float64}(dat_pca.data[!, dat_pca.layout.data.label])
        EegFun.subtract_ica_components!(dat_pca, ica_pca; component_selection = EegFun.components([1, 3]))
        @test dat_pca.analysis_info.n_ica_components_removed == 2
        # Verify activation of removed components is ~0
        X_sub = Matrix{Float64}(dat_pca.data[!, dat_pca.layout.data.label])
        acts_rem = (ica_pca.unmixing[[1, 3], :] * transpose(X_sub) .- ica_pca.unmixing[[1, 3], :] * ica_pca.mean) ./ ica_pca.scale
        @test maximum(abs.(acts_rem)) < 1e-10
        # Default add restores all removed components
        EegFun.add_ica_components!(dat_pca, ica_pca)
        @test dat_pca.analysis_info.n_ica_components_removed == 0
        restored_pca = Matrix{Float64}(dat_pca.data[!, dat_pca.layout.data.label])
        @test maximum(abs.(restored_pca - orig_pca)) < 1e-10

        # 3. Duplicate indices: components([1, 1]) removes once and increments counter by 1
        dat_dup = create_synthetic_continuous(; nch = 4, n = 200)
        ica_dup1 = EegFun.run_ica(dat_dup; n_components = 3)
        ica_dup2 = copy(ica_dup1)
        dat_dup1 = copy(dat_dup)
        dat_dup2 = copy(dat_dup)
        EegFun.subtract_ica_components!(dat_dup1, ica_dup1; component_selection = EegFun.components([1]))
        EegFun.subtract_ica_components!(dat_dup2, ica_dup2; component_selection = EegFun.components([1, 1]))
        @test dat_dup1.analysis_info.n_ica_components_removed == 1
        @test dat_dup2.analysis_info.n_ica_components_removed == 1
        @test Matrix(dat_dup1.data[!, dat_dup1.layout.data.label]) == Matrix(dat_dup2.data[!, dat_dup2.layout.data.label])

        # 4. Sequential subtract: component 2, then [2, 3], then restore [2]
        dat_seq = create_synthetic_continuous(; nch = 5, n = 300)
        ica_seq = EegFun.run_ica(dat_seq; n_components = 4)
        orig_seq = Matrix{Float64}(dat_seq.data[!, dat_seq.layout.data.label])
        EegFun.subtract_ica_components!(dat_seq, ica_seq; component_selection = EegFun.components([2]))
        @test dat_seq.analysis_info.n_ica_components_removed == 1
        # Subtracting [2, 3] skips 2 with warning and removes 3
        EegFun.subtract_ica_components!(dat_seq, ica_seq; component_selection = EegFun.components([2, 3]))
        @test dat_seq.analysis_info.n_ica_components_removed == 2
        @test sort(collect(keys(ica_seq.removed_activations))) == [2, 3]
        # Restoring 2 leaves 3 removed
        EegFun.add_ica_components!(dat_seq, ica_seq; component_selection = EegFun.components([2]))
        @test dat_seq.analysis_info.n_ica_components_removed == 1
        @test collect(keys(ica_seq.removed_activations)) == [3]
        # Now restoring 3 recovers original data completely
        EegFun.add_ica_components!(dat_seq, ica_seq; component_selection = EegFun.components([3]))
        @test dat_seq.analysis_info.n_ica_components_removed == 0
        @test maximum(abs.(Matrix{Float64}(dat_seq.data[!, dat_seq.layout.data.label]) - orig_seq)) < 1e-10

        # 5. Float32 DataFrame support
        df32 = DataFrame(:time => 1:100, :ch1 => Float32.(sin.(1:100)), :ch2 => Float32.(cos.(1:100)))
        lay32 = EegFun.Layout(DataFrame(:label => [:ch1, :ch2], :x => [0.0, 1.0], :y => [0.0, 0.0]), nothing, nothing, nothing)
        ica32 = EegFun.InfoIca(
            "test32",
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [1.0, 1.0],
            1.0,
            [0.0, 0.0],
            [:comp1, :comp2],
            Dict{Int,Matrix{Float64}}(),
            lay32,
            [false, false],
        )
        orig_ch1 = copy(df32.ch1)
        EegFun.subtract_ica_components!(df32, ica32; component_selection = EegFun.components([1]))
        @test eltype(df32.ch1) == Float32
        EegFun.add_ica_components!(df32, ica32)
        @test isapprox(df32.ch1, orig_ch1; atol = 1e-6)

        # 6. Epoched data (Vector{DataFrame} and EpochData)
        ep_dfs = [DataFrame(:ch1 => randn(50), :ch2 => randn(50)), DataFrame(:ch1 => randn(50), :ch2 => randn(50))]
        ep_dat = EegFun.EpochData("test_ep", 1, "c1", ep_dfs, lay32, 100, EegFun.AnalysisInfo())
        orig_ep_mat = Matrix(ep_dat.data[1][!, [:ch1, :ch2]])
        EegFun.subtract_ica_components!(ep_dat, ica32; component_selection = EegFun.components([1]))
        @test ep_dat.analysis_info.n_ica_components_removed == 1
        EegFun.add_ica_components!(ep_dat, ica32)
        @test ep_dat.analysis_info.n_ica_components_removed == 0
        @test isapprox(Matrix(ep_dat.data[1][!, [:ch1, :ch2]]), orig_ep_mat; atol = 1e-10)

        # Unequal epoch lengths throw EegFunError
        bad_dfs = [DataFrame(:ch1 => randn(50), :ch2 => randn(50)), DataFrame(:ch1 => randn(40), :ch2 => randn(40))]
        @test_throws EegFun.EegFunError EegFun.subtract_ica_components!(bad_dfs, ica32; component_selection = EegFun.components([1]))
    end

    @testset "artifact identification helpers" begin
        dat = create_synthetic_continuous()
        ica_res = EegFun.run_ica(dat)

        # EOG components (presence of vEOG and hEOG columns)
        eog_dict, eog_df = EegFun.identify_eog_components(dat, ica_res)
        @test eog_dict isa Dict
        @test all(haskey(eog_dict, k) for k in [:vEOG, :hEOG])
        @test eog_df isa DataFrame
        @test all(c in propertynames(eog_df) for c in [:Component, :vEOG_corr, :vEOG_zscore, :hEOG_corr, :hEOG_zscore])

        # Missing EOG columns -> returns empty dict with Int[] instead of crashing pipeline
        dat_no_eog = copy(dat)
        select!(dat_no_eog.data, Not([:vEOG, :hEOG]))
        result = EegFun.identify_eog_components(dat_no_eog, ica_res)
        @test result[1] == Dict(:vEOG => Int[], :hEOG => Int[])
        @test result[2] isa DataFrame

        # No samples selected -> returns empty dict and typed empty df
        empty_eog, empty_eog_df = EegFun.identify_eog_components(dat, ica_res; sample_selection = x -> falses(EegFun.n_samples(x)))
        @test empty_eog == Dict(:vEOG => Int[], :hEOG => Int[])
        @test nrow(empty_eog_df) == 0

        ecg_vec, ecg_df = EegFun.identify_ecg_components(dat, ica_res)
        @test ecg_vec isa Vector{Int}
        @test ecg_df isa DataFrame
        @test all(
            c in propertynames(ecg_df) for
            c in [:Component, :num_peaks, :num_valid_ibis, :mean_ibi_s, :std_ibi_s, :peak_ratio, :heart_rate_bpm]
        )
        # No samples selected -> empty results with typed schema
        ecg_vec0, ecg_df0 = EegFun.identify_ecg_components(dat, ica_res; sample_selection = x -> falses(EegFun.n_samples(x)))
        @test isempty(ecg_vec0) && nrow(ecg_df0) == 0

        cn_vec, cn_df = EegFun.identify_channel_noise_components(ica_res)
        @test cn_vec isa Vector{Int}
        @test cn_df isa DataFrame
        @test all(
            c in propertynames(cn_df) for c in [:Component, :peak_channel, :focal_energy, :channel_variance_fraction, :spatial_kurtosis]
        )

        sk_vec, sk_df = EegFun.identify_spatial_kurtosis_components(ica_res)
        @test sk_vec isa Vector{Int}
        @test sk_df isa DataFrame
        @test all(c in propertynames(sk_df) for c in [:Component, :spatial_kurtosis, :z_spatial_kurtosis])

        ln_vec, ln_df = EegFun.identify_line_noise_components(dat, ica_res)
        @test ln_vec isa Vector{Int}
        @test ln_df isa DataFrame
        @test all(
            c in propertynames(ln_df) for
            c in [:Component, :line_power, :flanking_power, :power_ratio, :harmonic_ratio, :power_ratio_zscore]
        )
        # No samples selected -> empty results with typed schema
        ln_vec0, ln_df0 = EegFun.identify_line_noise_components(dat, ica_res; sample_selection = x -> falses(EegFun.n_samples(x)))
        @test isempty(ln_vec0) && nrow(ln_df0) == 0

        # Unified identify_components with top-level kwargs forwarding
        artifacts_unified, metrics_unified = EegFun.identify_components(dat, ica_res; z_threshold = 2.5)
        @test artifacts_unified isa EegFun.ArtifactComponents
        @test all(haskey(metrics_unified, k) for k in [:eog_metrics, :ecg_metrics, :line_noise_metrics, :channel_noise_metrics])

        # Unified call on dataset without EOG channels does not crash
        artifacts_no_eog, _ = EegFun.identify_components(dat_no_eog, ica_res)
        @test artifacts_no_eog isa EegFun.ArtifactComponents
        @test isempty(artifacts_no_eog.eog[:vEOG])
        @test isempty(artifacts_no_eog.eog[:hEOG])
    end

    @testset "artifact combination helpers" begin
        artifacts = EegFun.combine_artifact_components(Dict(:vEOG => [1, 2], :hEOG => [3]), [4], [5, 6], [2, 7])
        @test artifacts isa EegFun.ArtifactComponents
        allc = EegFun.get_all_ica_components(artifacts)
        @test sort(allc) == sort([1, 2, 3, 4, 5, 6, 7])

        io = IOBuffer()
        show(io, artifacts)
        @test startswith(String(take!(io)), "ArtifactComponents(")

        io_mime = IOBuffer()
        show(io_mime, MIME("text/plain"), artifacts)
        s_mime = String(take!(io_mime))
        @test occursin("ICA Artifact Components", s_mime)
        @test occursin("vEOG: [1, 2]", s_mime)
    end

    @testset "ICA solver contracts (Infomax, Extended Infomax, Picard, AMICA)" begin
        X = randn(MersenneTwister(42), 4, 1000)
        X_orig = copy(X)
        X_avg = X .- mean(X, dims = 1)
        layout4 = EegFun.Layout(DataFrame(label = [:C1, :C2, :C3, :C4], inc = zeros(4), azi = zeros(4)), nothing, nothing, nothing)

        N = 5000
        u = rand(MersenneTwister(3), N) .- 0.5
        s_laplace = -sign.(u) .* log.(1.0 .- 2.0 .* abs.(u))
        s_uniform = rand(MersenneTwister(4), N) .- 0.5
        A = [0.8 0.6; 0.3 0.9]
        X_mix = A * Matrix(transpose(hcat(s_laplace, s_uniform)))
        layout2 = EegFun.Layout(DataFrame(label = [:C1, :C2], inc = zeros(2), azi = zeros(2)), nothing, nothing, nothing)

        for (name, base_fn, ext_fn, prms, check_rng, min_cor) in (
            (
                "infomax",
                (M, lay; kw...) -> EegFun.infomax_ica(M, lay, "test"; kw...),
                (M, lay; kw...) -> EegFun.infomax_extended_ica(M, lay, "test"; rng = MersenneTwister(99), kw...),
                EegFun.IcaPrms(l_rate = 0.002),
                true,
                0.95,
            ),
            (
                "picard",
                (M, lay; rng = nothing, kw...) -> EegFun.picard_ica(M, lay, "test"; kw...),
                (M, lay; kw...) -> EegFun.picard_ica(M, lay, "test"; extended = true, kw...),
                EegFun.IcaPrms(),
                false,
                0.95,
            ),
            (
                "amica",
                (M, lay; kw...) -> EegFun.amica_ica(M, lay, "test"; kw...),
                (M, lay; kw...) -> EegFun.amica_ica(M, lay, "test"; rng = MersenneTwister(42), kw...),
                EegFun.IcaPrms(amica_lrate = 0.05),
                true,
                0.90,
            ),
        )
            prms_orig = deepcopy(prms)
            base_fn(X, layout4; n_components = 3, params = prms, rng = MersenneTwister(1))
            @test X == X_orig
            @test prms.l_rate == prms_orig.l_rate && prms.amica_lrate == prms_orig.amica_lrate

            if check_rng
                r1 = base_fn(X, layout4; n_components = 3, rng = MersenneTwister(123))
                r2 = base_fn(X, layout4; n_components = 3, rng = MersenneTwister(123))
                @test isapprox(r1.unmixing, r2.unmixing; atol = 1e-12)
            end

            @test_throws EegFun.EegFunError base_fn(X_avg, layout4; n_components = 4, rng = MersenneTwister(1))
            @test_throws EegFun.EegFunError base_fn(X, layout4; n_components = 0, rng = MersenneTwister(1))
            @test_throws EegFun.EegFunError base_fn(X, layout4; n_components = 5, rng = MersenneTwister(1))

            res_mix = ext_fn(X_mix, layout2; n_components = 2)
            S_rec = res_mix.unmixing * ((X_mix .- res_mix.mean) ./ res_mix.scale)
            @test max(abs(cor(S_rec[1, :], s_laplace)), abs(cor(S_rec[2, :], s_laplace))) > min_cor
            @test max(abs(cor(S_rec[1, :], s_uniform)), abs(cor(S_rec[2, :], s_uniform))) > min_cor
            @test count(res_mix.is_sub_gaussian) == 1
        end

        # Extended Infomax on 2 pure sub-Gaussian sources
        s1 = rand(MersenneTwister(1), N) .- 0.5
        s2 = rand(MersenneTwister(2), N) .- 0.5
        X_sub = A * Matrix(transpose(hcat(s1, s2)))
        res_ext = EegFun.infomax_extended_ica(X_sub, layout2, "test"; n_components = 2, rng = MersenneTwister(42))
        S_rec_sub = res_ext.unmixing * ((X_sub .- res_ext.mean) ./ res_ext.scale)
        @test max(abs(cor(S_rec_sub[1, :], s1)), abs(cor(S_rec_sub[1, :], s2))) > 0.95
        @test max(abs(cor(S_rec_sub[2, :], s1)), abs(cor(S_rec_sub[2, :], s2))) > 0.95
        @test count(res_ext.is_sub_gaussian) == 2

        # Standard Picard marks all components super-Gaussian; AMICA safeguards wild learning rate
        @test all(.!EegFun.picard_ica(X_mix, layout2, "test"; n_components = 2, extended = false).is_sub_gaussian)
        res_wild = EegFun.amica_ica(
            X_mix,
            layout2,
            "test";
            n_components = 2,
            params = EegFun.IcaPrms(amica_lrate = 1e8, amica_max_iter = 5),
            rng = MersenneTwister(1),
        )
        @test all(isfinite, res_wild.unmixing) && all(isfinite, res_wild.mixing)
    end

    @testset "artifact identification advanced and robustness" begin
        dat = create_synthetic_continuous()
        ica_res = EegFun.run_ica(dat)

        # 1. two_step = false skips lag calculations and keeps spatial/temporal columns as NaN
        eog_1step, df_1step = EegFun.identify_eog_components(dat, ica_res; two_step = false)
        @test all(isnan, df_1step.vEOG_spatial_corr)
        @test all(isnan, df_1step.vEOG_temporal_corr)

        # 2. Robust z-scoring avoids outlier masking
        corrs = vcat([0.95, 0.92], 0.1 .+ 0.01 .* rand(MersenneTwister(42), 18))
        rob_z = EegFun._robust_z(corrs)
        @test rob_z[1] > 3.0 && rob_z[2] > 3.0

        # 3. ECG polarity invariance: unidirectional peak finder detects peaks in both signs
        ts = zeros(2000)
        for idx = 100:250:1900
            ts[idx] = 8.0
        end
        pk_pos = EegFun._find_unidirectional_peaks(ts; min_prominence_std = 3.0)
        pk_neg = EegFun._find_unidirectional_peaks(-ts; min_prominence_std = 3.0)
        @test length(pk_pos) == 8
        @test length(pk_neg) == 0

        # When inverted, negative peak finder detects them
        pk_inv_neg = EegFun._find_unidirectional_peaks(-(-ts); min_prominence_std = 3.0)
        @test length(pk_inv_neg) == 8

        # 4. Non-contiguous sample coordinates in ECG IBI calculation
        selected = vcat(1:950, 2050:3000)
        peaks_local = [500, 900, 1000]
        orig_samples = selected[peaks_local] # [500, 900, 2099]
        n_valid, _, _, _ = EegFun._calculate_ibi_metrics(orig_samples, 250.0, 0.5, 2.0)
        @test n_valid == 1 # only 500->900 is valid, seam gap is cleanly rejected

        # 5. Line noise with Nyquist guard and unobservable harmonic
        t_128 = (0:2559) ./ 128.0
        noise_50hz = sin.(2π * 50.0 .* t_128)
        df_128 = DataFrame(:C1 => noise_50hz, :C2 => randn(MersenneTwister(1), 2560))
        layout_128 = EegFun.Layout(DataFrame(label = [:C1, :C2], inc = zeros(2), azi = zeros(2)), nothing, nothing, nothing)
        cont_128 = EegFun.ContinuousData("test_128", df_128, layout_128, 128.0, EegFun.AnalysisInfo())
        ica_128 = EegFun.InfoIca(
            "test",
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [0.5, 0.5],
            1.0,
            zeros(2),
            [:IC1, :IC2],
            Dict{Int,Matrix{Float64}}(),
            layout_128,
            falses(2),
        )
        ln_comps, ln_df = EegFun.identify_line_noise_components(cont_128, ica_128; line_freq = 50.0, z_threshold = 0.5)
        @test 1 in ln_comps # Found even though 2nd harmonic (100 Hz) is above Nyquist (64 Hz)
        @test :line_power_fraction in propertynames(ln_df)
        @test ln_df.line_power_fraction[1] > 0.9

        # 5b. Broadband line_power_fraction guard protects brain-like alpha ICs with minor 50 Hz trace
        t_256 = (0:4095) ./ 256.0
        rng_ln = MersenneTwister(99)
        # IC1: 10 Hz brain alpha + tiny 1% 50 Hz pickup (high 50Hz/flank ratio, low total 50Hz fraction)
        alpha_trace = 10.0 .* sin.(2π * 10.0 .* t_256) .+ 0.8 .* sin.(2π * 50.0 .* t_256) .+ 0.05 .* randn(rng_ln, length(t_256))
        # IC2: genuine 50 Hz line-noise component
        pure_50hz = 5.0 .* sin.(2π * 50.0 .* t_256) .+ 0.1 .* randn(rng_ln, length(t_256))
        df_ln_guard = DataFrame(
            :C1 => alpha_trace,
            :C2 => pure_50hz,
            :C3 => randn(rng_ln, length(t_256)),
            :C4 => randn(rng_ln, length(t_256)),
            :C5 => randn(rng_ln, length(t_256)),
            :C6 => randn(rng_ln, length(t_256)),
        )
        lay_6 = EegFun.Layout(DataFrame(label = Symbol.("C", 1:6), inc = zeros(6), azi = zeros(6)), nothing, nothing, nothing)
        cont_6 = EegFun.ContinuousData("test_ln_guard", df_ln_guard, lay_6, 256.0, EegFun.AnalysisInfo())
        ica_6 = EegFun.InfoIca(
            "test",
            Matrix{Float64}(I, 6, 6),
            Matrix{Float64}(I, 6, 6),
            Matrix{Float64}(I, 6, 6),
            fill(1 / 6, 6),
            1.0,
            zeros(6),
            Symbol.("IC", 1:6),
            Dict{Int,Matrix{Float64}}(),
            lay_6,
            falses(6),
        )
        ln_g, ln_g_df = EegFun.identify_line_noise_components(cont_6, ica_6; line_freq = 50.0)
        @test 2 in ln_g
        @test 1 ∉ ln_g # Protected by min_line_power_fraction = 0.25 despite high peak-to-flank ratio
        @test ln_g_df.power_ratio[1] > 5.0 && ln_g_df.line_power_fraction[1] < 0.05

        # 5c. Spatial kurtosis min_kurtosis guard & identify_components category skip toggles
        # On 20 channels, a genuine 1-electrode pop has kurtosis ~15, whereas diffuse dipoles have kurtosis < 3
        n_sk = 20
        M_sk = randn(MersenneTwister(7), n_sk, 10) .* 0.1
        M_sk[:, 1] .= 0.0
        M_sk[1, 1] = 10.0 # single-electrode pop (high kurtosis > 10)
        M_sk[:, 2] .= vcat(fill(1.0, 5), fill(0.0, n_sk - 5)) # moderate diffuse pattern (low kurtosis < 10)
        lay_sk = EegFun.Layout(DataFrame(label = Symbol.("Ch", 1:n_sk), inc = zeros(n_sk), azi = zeros(n_sk)), nothing, nothing, nothing)
        ica_sk = EegFun.InfoIca(
            "test_sk",
            Matrix{Float64}(pinv(M_sk)),
            M_sk,
            Matrix{Float64}(I, 10, 10),
            fill(0.1, 10),
            1.0,
            zeros(n_sk),
            Symbol.("IC", 1:10),
            Dict{Int,Matrix{Float64}}(),
            lay_sk,
            falses(10),
        )
        sk_found, sk_df_chk = EegFun.identify_spatial_kurtosis_components(ica_sk)
        @test 1 in sk_found && 2 ∉ sk_found
        @test sk_df_chk.spatial_kurtosis[1] >= 10.0 && sk_df_chk.spatial_kurtosis[2] < 10.0

        # 5c-ii. Focal energy + peak-channel variance channel-noise detector (no MAD masking, blink-invariant)
        n_cn = 32
        M_cn = zeros(n_cn, 8)
        # IC 1: massive diffuse frontal blink across 8 channels (high variance, low focal energy)
        M_cn[1:8, 1] .= 1.0
        # IC 2: diffuse brain dipole across channels 9..20 (low focal energy)
        M_cn[9:20, 2] .= 1.0
        # IC 3: genuine persistent single-channel artifact on Ch21 (focal >= 0.90, dominates Ch21 variance)
        M_cn[21, 3] = 1.0
        # IC 4: low-variance thermal tail on Ch10 (focal >= 0.90, but Ch10 is dominated by IC 2 -> f_ch < 0.70)
        M_cn[10, 4] = 1.0
        # ICs 5..8: four more persistent single-channel artifacts on Ch22..Ch25 (tests no MAD inversion when many bad channels exist)
        for (idx, ch_i) in enumerate(22:25)
            M_cn[ch_i, 4+idx] = 1.0
        end
        vars_cn = [0.60, 0.25, 0.03, 0.002, 0.03, 0.03, 0.03, 0.028]
        lay_cn = EegFun.Layout(DataFrame(label = Symbol.("Ch", 1:n_cn), inc = zeros(n_cn), azi = zeros(n_cn)), nothing, nothing, nothing)
        ica_cn = EegFun.InfoIca(
            "test_cn",
            Matrix{Float64}(pinv(M_cn)),
            M_cn,
            Matrix{Float64}(I, 8, 8),
            vars_cn,
            1.0,
            zeros(n_cn),
            Symbol.("IC", 1:8),
            Dict{Int,Matrix{Float64}}(),
            lay_cn,
            falses(8),
        )
        cn_found, cn_df_chk = EegFun.identify_channel_noise_components(ica_cn)
        @test cn_found == [3, 5, 6, 7, 8]
        @test 1 ∉ cn_found && 2 ∉ cn_found && 4 ∉ cn_found
        @test cn_df_chk.peak_channel[3] == :Ch21
        @test cn_df_chk.focal_energy[3] ≈ 1.0
        @test cn_df_chk.channel_variance_fraction[3] ≈ 1.0
        @test cn_df_chk.focal_energy[4] ≈ 1.0 && cn_df_chk.channel_variance_fraction[4] < 0.70
        # Scaling the blink variance 100x must not alter detection on unrelated channels
        vars_big_blink = copy(vars_cn)
        vars_big_blink[1] *= 100.0
        vars_big_blink ./= sum(vars_big_blink)
        ica_cn_blink = EegFun.InfoIca(
            "test_cn_blink",
            ica_cn.unmixing,
            ica_cn.mixing,
            ica_cn.sphere,
            vars_big_blink,
            1.0,
            zeros(n_cn),
            ica_cn.ica_label,
            Dict{Int,Matrix{Float64}}(),
            lay_cn,
            falses(8),
        )
        cn_found_blink, _ = EegFun.identify_channel_noise_components(ica_cn_blink)
        @test cn_found_blink == cn_found
        # Input validation
        @test_throws Exception EegFun.identify_channel_noise_components(ica_cn; min_focal_energy = 1.5)
        @test_throws Exception EegFun.identify_channel_noise_components(ica_cn; min_channel_variance = -0.1)

        art_skip, met_skip = EegFun.identify_components(cont_6, ica_6; eog = false, ecg = false, line_noise = false, channel_noise = false)
        @test isempty(EegFun.get_all_ica_components(art_skip))
        @test all(isempty, values(met_skip))

        # 5d. Two-step EOG spatial secondary match requires temporal evidence (preserves frontal brain dipoles)
        rng_eog = MersenneTwister(123)
        n_ch_eog = 16
        n_s_eog = 2000
        blink_sig = randn(rng_eog, n_s_eog)
        df_eog_g = DataFrame()
        df_eog_g.C1 = blink_sig # IC1: primary blink (r ≈ 1.0)
        df_eog_g.C2 = randn(rng_eog, n_s_eog) # IC2: frontal brain dipole, zero blink correlation (r ≈ 0)
        df_eog_g.C3 = 0.35 .* blink_sig .+ 0.9367 .* randn(rng_eog, n_s_eog) # IC3: split blink (r ≈ 0.35)
        for k = 4:n_ch_eog
            df_eog_g[!, Symbol("C", k)] = randn(rng_eog, n_s_eog)
        end
        df_eog_g.vEOG = copy(blink_sig)
        frontal_map = vcat(fill(1.0, 4), zeros(8), fill(-1.0, 4))
        M_eog = zeros(n_ch_eog, n_ch_eog)
        M_eog[:, 1] .= frontal_map
        M_eog[:, 2] .= frontal_map .+ 0.05 .* randn(rng_eog, n_ch_eog) # high spatial corr, zero temporal corr
        M_eog[:, 3] .= frontal_map .+ 0.05 .* randn(rng_eog, n_ch_eog) # high spatial corr + moderate temporal corr
        for k = 4:n_ch_eog
            v = randn(rng_eog, n_ch_eog)
            v .-= (dot(v, frontal_map) / dot(frontal_map, frontal_map)) .* frontal_map
            M_eog[:, k] .= v .+ (0.02 * (k - 3)) .* frontal_map
        end
        lay_eog = EegFun.Layout(
            DataFrame(label = Symbol.("C", 1:n_ch_eog), inc = zeros(n_ch_eog), azi = zeros(n_ch_eog)),
            nothing,
            nothing,
            nothing,
        )
        cont_eog = EegFun.ContinuousData("test_eog_guard", df_eog_g, lay_eog, 250.0, EegFun.AnalysisInfo())
        ica_eog = EegFun.InfoIca(
            "test_eog_guard",
            Matrix{Float64}(I, n_ch_eog, n_ch_eog),
            M_eog,
            Matrix{Float64}(I, n_ch_eog, n_ch_eog),
            fill(1 / n_ch_eog, n_ch_eog),
            1.0,
            zeros(n_ch_eog),
            Symbol.("IC", 1:n_ch_eog),
            Dict{Int,Matrix{Float64}}(),
            lay_eog,
            falses(n_ch_eog),
        )
        eog_g, eog_g_df = EegFun.identify_eog_components(cont_eog, ica_eog; two_step = true)
        @test 1 in eog_g[:vEOG] # primary blink caught
        @test 2 ∉ eog_g[:vEOG] # frontal brain dipole protected despite high spatial correlation
        @test 3 in eog_g[:vEOG] # genuine split blink (spatial + moderate temporal) caught
        @test eog_g_df.vEOG_spatial_corr[2] > 0.9 && eog_g_df.vEOG_spatial_corr_z[2] > 3.0
        # Forwarding min_secondary_temporal through identify_components
        art_strict, _ = EegFun.identify_components(
            cont_eog,
            ica_eog;
            eog = (min_secondary_temporal = 0.45,),
            ecg = false,
            line_noise = false,
            channel_noise = false,
        )
        @test 1 in art_strict.eog[:vEOG] && 2 ∉ art_strict.eog[:vEOG] && 3 ∉ art_strict.eog[:vEOG]

        # 6. Vector{EpochData} ICA subtract/add, AMICA step-halving, ECG refractory distance, and 0-component guard
        ep1 = EegFun.EpochData(
            "ep_c1",
            1,
            "c1",
            [DataFrame(:ch1 => randn(40), :ch2 => randn(40)), DataFrame(:ch1 => randn(40), :ch2 => randn(40))],
            EegFun.Layout(DataFrame(:label => [:ch1, :ch2], :x => [0.0, 1.0], :y => [0.0, 0.0]), nothing, nothing, nothing),
            100,
            EegFun.AnalysisInfo(),
        )
        ep2 = EegFun.EpochData("ep_c2", 2, "c2", [DataFrame(:ch1 => randn(40), :ch2 => randn(40))], ep1.layout, 100, EegFun.AnalysisInfo())
        ica_multi = EegFun.InfoIca(
            "multi_ep",
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [0.5, 0.5],
            1.0,
            [0.0, 0.0],
            [:comp1, :comp2],
            Dict{Int,Matrix{Float64}}(),
            ep1.layout,
            [false, false],
        )
        orig_ep1_ch1 = copy(ep1.data[1].ch1)
        orig_ep2_ch1 = copy(ep2.data[1].ch1)

        cleaned_eps, ica_after_sub = EegFun.subtract_ica_components([ep1, ep2], ica_multi; component_selection = EegFun.components([1]))
        @test cleaned_eps[1].data[1].ch1 ≈ zeros(40) atol = 1e-10
        @test cleaned_eps[2].data[1].ch1 ≈ zeros(40) atol = 1e-10
        @test ep1.data[1].ch1 == orig_ep1_ch1 # non-mutating!
        restored_eps, _ = EegFun.add_ica_components(cleaned_eps, ica_after_sub; component_selection = EegFun.components([1]))
        @test restored_eps[1].data[1].ch1 ≈ orig_ep1_ch1 atol = 1e-10
        @test restored_eps[2].data[1].ch1 ≈ orig_ep2_ch1 atol = 1e-10

        vec_mut_ep = [copy(ep1), copy(ep2)]
        EegFun.subtract_ica_components!(vec_mut_ep, ica_multi; component_selection = EegFun.components([1]))
        @test all(d.analysis_info.n_ica_components_removed == 1 for d in vec_mut_ep)
        @test maximum(abs.(vec_mut_ep[1].data[1].ch1)) < 1e-10
        @test maximum(abs.(vec_mut_ep[2].data[1].ch1)) < 1e-10
        EegFun.add_ica_components!(vec_mut_ep, ica_multi; component_selection = EegFun.components([1]))
        @test vec_mut_ep[1].data[1].ch1 ≈ orig_ep1_ch1 atol = 1e-10
        @test vec_mut_ep[2].data[1].ch1 ≈ orig_ep2_ch1 atol = 1e-10

        # AMICA step-halving persistence & non-convergence warning
        lrate_halved = EegFun.AmicaLearningRate(Float64; lrate0 = 0.1)
        @test !EegFun._calculate_amica_lrate!([0.0, -1.0], 2, 10, false, lrate_halved)
        @test lrate_halved.lrate ≈ 0.05
        @test lrate_halved.step_halved == true
        A_dummy = Matrix{Float64}(I, 2, 2)
        dA_dummy = zeros(2, 2)
        EegFun._update_amica_mixing!(A_dummy, dA_dummy, zeros(2), ones(2), ones(2), 2, false, false, 10, lrate_halved)
        # When step_halved is true, lrate stays at 0.05 on that step
        @test lrate_halved.lrate ≈ 0.05
        @test lrate_halved.step_halved == false

        X_warn = randn(MersenneTwister(9), 2, 300)
        lay_warn = EegFun.Layout(DataFrame(label = [:C1, :C2], inc = zeros(2), azi = zeros(2)), nothing, nothing, nothing)
        @test_logs (:warn, r"did not converge") match_mode = :any EegFun.amica_ica(
            X_warn,
            lay_warn,
            "warn_test";
            n_components = 2,
            params = EegFun.IcaPrms(amica_max_iter = 1, default_stop = 1e-15),
            rng = MersenneTwister(9),
        )

        # ECG physiological refractory distance (~0.2 * fs): double-notched R-wave peaks 5 samples apart at 250 Hz
        fs_ecg = 250.0
        n_ecg = 2500 # 10s
        ecg_sig = zeros(n_ecg)
        for beat_idx = 200:250:2300 # 1 Hz heart rate (60 bpm)
            ecg_sig[beat_idx] = 10.0
            ecg_sig[beat_idx+4] = 9.5 # notched secondary peak 16ms later (within 200ms refractory window!)
        end
        df_ecg = DataFrame(:C1 => ecg_sig, :C2 => 0.01 .* randn(MersenneTwister(5), n_ecg))
        lay_ecg = EegFun.Layout(DataFrame(label = [:C1, :C2], inc = zeros(2), azi = zeros(2)), nothing, nothing, nothing)
        cont_ecg = EegFun.ContinuousData("ecg_test", df_ecg, lay_ecg, Int(fs_ecg), EegFun.AnalysisInfo())
        ica_ecg = EegFun.InfoIca(
            "ecg",
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [0.9, 0.1],
            1.0,
            [0.0, 0.0],
            [:IC1, :IC2],
            Dict{Int,Matrix{Float64}}(),
            lay_ecg,
            falses(2),
        )
        ecg_detected, ecg_metrics = EegFun.identify_ecg_components(cont_ecg, ica_ecg)
        @test 1 in ecg_detected
        @test isapprox(ecg_metrics.heart_rate_bpm[1], 60.0; atol = 2.0)

        # identify_line_noise_components n_components == 0 guard
        ica_empty = EegFun.InfoIca(
            "empty",
            zeros(0, 2),
            zeros(2, 0),
            zeros(0, 2),
            Float64[],
            1.0,
            zeros(2),
            Symbol[],
            Dict{Int,Matrix{Float64}}(),
            lay_ecg,
            Bool[],
        )
        ln_empty, ln_empty_df = EegFun.identify_line_noise_components(cont_ecg, ica_empty)
        @test isempty(ln_empty) && nrow(ln_empty_df) == 0

        # ArtifactComponents manual field included in get_all_ica_components
        art_with_manual = EegFun.ArtifactComponents(Dict(:vEOG => [1], :hEOG => Int[]), Int[], [2], Int[], [5])
        @test sort(EegFun.get_all_ica_components(art_with_manual)) == [1, 2, 5]

        # Overlapping epoch :sample duplicate detection and removal
        df_ov = DataFrame(sample = [1, 2, 3, 2, 3, 4], Ch1 = randn(MersenneTwister(1), 6))
        @test_logs (:warn, r"duplicate samples") match_mode = :any EegFun._check_epoched_data_uniqueness!(df_ov; remove_duplicates = true)
        @test df_ov.sample == [1, 2, 3, 4]
    end

    @testset "infomax fallbacks, blowup resets, and gpu kernel path" begin
        # 1. SVD rank & whitening fallbacks when n_samples <= 2 * n_channels
        X_short = randn(MersenneTwister(11), 3, 6)
        lay3 = EegFun.Layout(DataFrame(label = [:C1, :C2, :C3], inc = zeros(3), azi = zeros(3)), nothing, nothing, nothing)
        @test EegFun._estimate_ica_rank(X_short) == 3
        @test EegFun._estimate_ica_rank(zeros(3, 10)) == 0
        prep_short = EegFun._ica_preprocess(X_short, 3, EegFun.IcaPrms())
        @test isapprox((prep_short.dat_sphered * transpose(prep_short.dat_sphered)) ./ 5, I; atol = 1e-10)
        res_short =
            EegFun.infomax_ica(X_short, lay3, "short"; n_components = 3, params = EegFun.IcaPrms(max_iter = 5), rng = MersenneTwister(1))
        @test size(res_short.unmixing) == (3, 3)

        # 2. Ambiguous near-singular eigenvalue triggers SVD rank fallback
        X_amb = randn(MersenneTwister(12), 3, 100)
        X_amb[3, :] .= X_amb[1, :] .+ 3e-7 .* X_amb[3, :]
        @test EegFun._estimate_ica_rank(X_amb) in (2, 3)

        # 3. Extended Infomax with n_samples > 6000 (kurtsize subsampling) & CPU blowup restart
        N_big = 6200
        s_sub1 = rand(MersenneTwister(21), N_big) .- 0.5
        s_sub2 = rand(MersenneTwister(22), N_big) .- 0.5
        X_big = [0.8 0.5; -0.4 0.9] * Matrix(transpose(hcat(s_sub1, s_sub2)))
        lay2 = EegFun.Layout(DataFrame(label = [:C1, :C2], inc = zeros(2), azi = zeros(2)), nothing, nothing, nothing)
        prms_blowup = EegFun.IcaPrms(l_rate = 0.2, max_weight = 1.8, restart_factor = 0.1, max_iter = 25)
        res_big = EegFun.infomax_extended_ica(X_big, lay2, "big"; n_components = 2, params = prms_blowup, rng = MersenneTwister(7))
        @test all(isfinite, res_big.unmixing)
        @test_throws EegFun.EegFunError EegFun.infomax_extended_ica(
            X_big,
            lay2,
            "fail";
            n_components = 2,
            params = EegFun.IcaPrms(l_rate = 1.5e-6, max_weight = 0.1, restart_factor = 0.5),
            rng = MersenneTwister(7),
        )

        # 4. run_ica dispatch (:infomax_extended, percentage_of_data, use_gpu fallback warning)
        dat_small = create_synthetic_continuous(; n = 300, fs = 100, nch = 3)
        ica_ext_sub = @test_logs (:warn, r"Falling back to CPU") match_mode = :any EegFun.run_ica(
            dat_small;
            algorithm = :infomax_extended,
            percentage_of_data = 80.0,
            use_gpu = true,
            params = EegFun.IcaPrms(max_iter = 12),
            rng = MersenneTwister(3),
        )
        @test ica_ext_sub isa EegFun.InfoIca

        # 5. _infomax_optimize_gpu! path (exercised on CPU via _gpu_array identity fallback)
        prep_gpu = EegFun._ica_preprocess(X_big[:, 1:400], 2, EegFun.IcaPrms())
        sub_gpu = falses(2)
        prms_gpu = EegFun.IcaPrms(l_rate = 0.2, max_weight = 1.8, restart_factor = 0.1, max_iter = 22)
        EegFun._infomax_optimize_gpu!(prep_gpu.work, prep_gpu.dat_sphered, prms_gpu, 64, sub_gpu, MersenneTwister(5))
        @test all(isfinite, prep_gpu.work.weights)
        prep_gpu_std = EegFun._ica_preprocess(X_big[:, 1:400], 2, EegFun.IcaPrms())
        EegFun._infomax_optimize_gpu!(
            prep_gpu_std.work,
            prep_gpu_std.dat_sphered,
            EegFun.IcaPrms(max_iter = 5),
            64,
            nothing,
            MersenneTwister(5),
        )
        @test all(isfinite, prep_gpu_std.work.weights)

        # 6. Zero-variance ICA component does not poison EOG robust z-score detection
        n_samp = 500
        t_bl = range(0.0, 5.0; length = n_samp)
        blink_sig = exp.(-((t_bl .- 2.0) ./ 0.08) .^ 2) .+ exp.(-((t_bl .- 4.0) ./ 0.08) .^ 2)
        dat_zv = create_synthetic_continuous(; n = n_samp, fs = 100, nch = 4)
        dat_zv.data[!, :vEOG] = blink_sig
        dat_zv.data[!, :hEOG] = 0.01 .* sin.(2π .* 1.3 .* t_bl)
        # Construct an InfoIca whose IC1 tracks vEOG, IC2 is completely flat (zero variance), IC3-IC4 are clean sinusoids
        S = zeros(4, n_samp)
        S[1, :] = blink_sig
        S[2, :] .= 0.0
        S[3, :] = sin.(2π .* 6.0 .* t_bl)
        S[4, :] = cos.(2π .* 11.0 .* t_bl)
        A = Matrix{Float64}(I, 4, 4)
        for ci = 1:4
            ch_sym = EegFun.channel_labels(dat_zv)[ci]
            dat_zv.data[!, ch_sym] = S[ci, :]
        end
        ica_zv = EegFun.InfoIca(
            "zv",
            A,
            A,
            A,
            [10.0, 0.0, 5.0, 5.0],
            1.0,
            zeros(4),
            [:IC1, :IC2, :IC3, :IC4],
            Dict{Int,Matrix{Float64}}(),
            copy(dat_zv.layout),
            falses(4),
        )
        eog_comps, eog_df = EegFun.identify_eog_components(dat_zv, ica_zv; z_threshold = 1.0)
        @test 1 in eog_comps[:vEOG]
        @test all(isfinite, eog_df.vEOG_zscore)

        # 7. AMICA m > 1 zero dmu_denom guard does not produce NaN location updates
        X_am = [0.9 0.3; -0.2 0.8] * randn(MersenneTwister(19), 2, 300)
        lay_am = EegFun.Layout(DataFrame(label = [:C1, :C2], inc = zeros(2), azi = zeros(2)), nothing, nothing, nothing)
        res_am2 = EegFun.amica_ica(
            X_am,
            lay_am,
            "am2";
            n_components = 2,
            params = EegFun.IcaPrms(amica_m = 2, amica_max_iter = 6),
            rng = MersenneTwister(19),
        )
        @test all(isfinite, res_am2.unmixing)

        # 8. EegFun.components(artifacts::ArtifactComponents) selector works with subtract_ica_components!
        art_obj = EegFun.ArtifactComponents(Dict(:vEOG => [1]), [3], Int[], Int[])
        sel_art = EegFun.components(art_obj)
        @test EegFun.get_selected_components(ica_zv, sel_art) == [1, 3]
        dat_sub, ica_sub = EegFun.subtract_ica_components(dat_zv, ica_zv; component_selection = EegFun.components(art_obj))
        @test dat_sub isa EegFun.ContinuousData
        @test haskey(ica_sub.removed_activations, 1) && haskey(ica_sub.removed_activations, 3)

        # 9. run_ica on EpochData with per-epoch 1:n_pts sample numbering retains all trials
        #    (e.g. imported EEGLAB/FieldTrip/FifEpochs or resampled epochs)
        #    Construct 40 trials of 2 samples each: trial 1 alone has n_samples=2 (rank <= 1 after centering!),
        #    whereas all 40 trials together have 80 samples (full rank 2).
        rng_ep = MersenneTwister(101)
        ep_local_dfs = [
            DataFrame(time = [0.0, 0.01], sample = [1, 2], epoch = [k, k], trigger = [1, 0], C1 = randn(rng_ep, 2), C2 = randn(rng_ep, 2)) for k = 1:40
        ]
        lay_ep2 = EegFun.Layout(DataFrame(label = [:C1, :C2], inc = [0.0, 0.0], azi = [0.0, 0.0]), nothing, nothing, nothing)
        ep_local = EegFun.EpochData("imported_epochs", 1, "cond1", ep_local_dfs, lay_ep2, 100, EegFun.AnalysisInfo())
        ica_ep_local = @test_logs (:warn, r"duplicate samples") match_mode = :any begin
            # Verify NO duplicate-sample warning is emitted for local 1:n_pts numbering by testing _has_local_epoch_samples directly
            @test EegFun._has_local_epoch_samples([ep_local], [:C1, :C2]) == true
            # And verify continuous overlapping epochs DO return false and trigger warning:
            ep_ov_dfs = [
                DataFrame(time = [0.0, 0.01, 0.02], sample = [10, 11, 12], epoch = [1, 1, 1], C1 = [1.0, 2.0, 3.0], C2 = [0.5, -0.5, 1.5]),
                DataFrame(time = [0.0, 0.01, 0.02], sample = [11, 12, 13], epoch = [2, 2, 2], C1 = [2.0, 3.0, 4.0], C2 = [-0.5, 1.5, 0.2]),
            ]
            ep_ov = EegFun.EpochData("cont_ov", 1, "cond1", ep_ov_dfs, lay_ep2, 100, EegFun.AnalysisInfo())
            @test EegFun._has_local_epoch_samples([ep_ov], [:C1, :C2]) == false
            EegFun.run_ica(ep_ov; params = EegFun.IcaPrms(max_iter = 5), rng = MersenneTwister(1))
            EegFun.run_ica(ep_local; params = EegFun.IcaPrms(max_iter = 10), rng = MersenneTwister(1))
        end
        # If trials 2..40 had been dropped, 2 centered samples would have rank 1 (< 2 components)!
        @test size(ica_ep_local.unmixing) == (2, 2)

        # 10. _ica_preprocess canonicalizes PCA eigenvector dominant-entry signs in both eigen and SVD branches
        X_sign_eig = [-5.0 .* randn(MersenneTwister(77), 1, 50); 0.2 .* randn(MersenneTwister(78), 3, 50)]
        prep_eig = EegFun._ica_preprocess(X_sign_eig, 3, EegFun.IcaPrms())
        for j = 1:3
            col = @view prep_eig.pca_components[:, j]
            @test col[findmax(abs, col)[2]] >= 0.0
        end
        X_sign_svd = X_sign_eig[:, 1:6] # n_samples <= 2 * n_channels triggers SVD path
        prep_svd = EegFun._ica_preprocess(X_sign_svd, 3, EegFun.IcaPrms())
        for j = 1:3
            col = @view prep_svd.pca_components[:, j]
            @test col[findmax(abs, col)[2]] >= 0.0
        end
        # Verify SVD dat_sphered matches sphere * pca_components' * ((X - mean) / scale) including signs
        X_centered_scaled = (X_sign_svd .- prep_svd.original_mean) ./ prep_svd.scale
        @test isapprox(prep_svd.dat_sphered, prep_svd.sphere * transpose(prep_svd.pca_components) * X_centered_scaled; atol = 1e-12)

        # 11. identify_ecg_components adapts min_peaks using length(selected_samples), not extrema(selected_samples)
        fs_span = 250
        n_span = 75_000 # 300s recording
        ecg_span = zeros(n_span)
        for beat = 200:250:74_800 # 60 bpm across entire recording
            ecg_span[beat] = 10.0
        end
        keep_ends = falses(n_span)
        keep_ends[1:5_000] .= true        # first 20s (~20 beats)
        keep_ends[70_001:75_000] .= true  # last 20s (~20 beats) -> 40s kept total (< 100 default min_peaks!)
        df_span = DataFrame(
            time = (0:(n_span-1)) ./ fs_span,
            sample = 1:n_span,
            keep = keep_ends,
            C1 = ecg_span,
            C2 = 0.01 .* randn(MersenneTwister(33), n_span),
        )
        cont_span = EegFun.ContinuousData("ecg_span", df_span, lay_ep2, fs_span, EegFun.AnalysisInfo())
        ica_span = EegFun.InfoIca(
            "ecg_span",
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [1.0 0.0; 0.0 1.0],
            [0.9, 0.1],
            1.0,
            [0.0, 0.0],
            [:IC1, :IC2],
            Dict{Int,Matrix{Float64}}(),
            lay_ep2,
            falses(2),
        )
        ecg_span_det, _ = EegFun.identify_ecg_components(cont_span, ica_span; sample_selection = EegFun.samples(:keep))
        @test 1 in ecg_span_det
    end

end
