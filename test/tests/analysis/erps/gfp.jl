# Tests for Global Field Power (GFP) and global dissimilarity computation.

using Test
using DataFrames
using Statistics
using CairoMakie
using EegFun

@testset "Global Field Power (GFP)" begin
    @testset "Basic GFP calculation" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate GFP
        gfp_result = EegFun.gfp(erp_data)

        # Check structure
        @test gfp_result isa DataFrame
        @test hasproperty(gfp_result, :time)
        @test hasproperty(gfp_result, :gfp)
        @test hasproperty(gfp_result, :condition)
        @test hasproperty(gfp_result, :condition_name)

        # Check dimensions
        @test nrow(gfp_result) == 126

        # Check that GFP values are non-negative (std deviation can't be negative)
        @test all(gfp_result.gfp .>= 0)

        # Check that GFP is not constant (we created varying patterns)
        @test std(gfp_result.gfp) > 0
    end

    @testset "GFP normalization" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate normalized GFP
        gfp_result = EegFun.gfp(erp_data, normalize = true)

        # Check that values are in 0-100 range
        @test all(0 .<= gfp_result.gfp .<= 100)

        # Check that min is 0 and max is 100 (normalization should give this)
        @test minimum(gfp_result.gfp) ≈ 0.0 atol = 1e-10
        @test maximum(gfp_result.gfp) ≈ 100.0 atol = 1e-10
    end

    @testset "GFP with channel selection" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate GFP with subset of channels
        gfp_result = EegFun.gfp(erp_data, channel_selection = EegFun.channels([:Ch1, :Ch2, :Ch3]))

        @test gfp_result isa DataFrame
        @test nrow(gfp_result) == 126

        # Should produce different result than using all channels
        gfp_all = EegFun.gfp(erp_data)
        @test gfp_result.gfp != gfp_all.gfp
    end

    @testset "GFP for multiple datasets" begin
        erps = [EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5) for _ = 1:3]

        # Calculate GFP for all
        gfp_results = EegFun.gfp(erps)

        @test gfp_results isa Vector{DataFrame}
        @test length(gfp_results) == 3

        for gfp_result in gfp_results
            @test hasproperty(gfp_result, :gfp)
            @test nrow(gfp_result) == 126
        end
    end

    @testset "GFP error handling" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Should error with no channels selected
        @test_throws Exception EegFun.gfp(erp_data, channel_selection = EegFun.channels([]))
    end

    @testset "GFP calculation correctness" begin
        # Create simple data where GFP can be verified manually
        df = DataFrame()
        df.time = [0.0, 0.1, 0.2]
        df.condition = [1, 1, 1]
        df.condition_name = ["test", "test", "test"]

        # Three channels with known values
        df.Ch1 = [1.0, 2.0, 3.0]
        df.Ch2 = [2.0, 3.0, 4.0]
        df.Ch3 = [3.0, 4.0, 5.0]

        layout =
            EegFun.Layout(DataFrame(label = [:Ch1, :Ch2, :Ch3], inc = [0.0, 0.0, 0.0], azi = [0.0, 0.0, 0.0]), nothing, nothing, nothing)
        erp_data = EegFun.ErpData("test_data", 1, "test", df, layout, 1000, EegFun.AnalysisInfo(), 10)

        # Calculate GFP
        gfp_result = EegFun.gfp(erp_data, normalize = false)

        # Verify GFP values (std of [1,2,3], [2,3,4], [3,4,5])
        # Note: GFP uses population std (corrected=false) as per Lehmann & Skrandies
        expected_gfp =
            [std([1.0, 2.0, 3.0], corrected = false), std([2.0, 3.0, 4.0], corrected = false), std([3.0, 4.0, 5.0], corrected = false)]
        @test all(abs.(gfp_result.gfp .- expected_gfp) .< 1e-10)
    end
end

@testset "Global Dissimilarity" begin
    @testset "Basic dissimilarity calculation" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate dissimilarity
        gd_result = EegFun.global_dissimilarity(erp_data)

        # Check structure
        @test gd_result isa DataFrame
        @test hasproperty(gd_result, :time)
        @test hasproperty(gd_result, :dissimilarity)

        # Check dimensions
        @test nrow(gd_result) == 126

        # Check that dissimilarity values are non-negative
        @test all(gd_result.dissimilarity .>= 0)
    end

    @testset "Dissimilarity normalization" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate normalized dissimilarity
        gd_result = EegFun.global_dissimilarity(erp_data, normalize = true)

        # Check that values are in 0-100 range
        @test all(0 .<= gd_result.dissimilarity .<= 100)
        @test minimum(gd_result.dissimilarity) ≈ 0.0 atol = 1e-10
        @test maximum(gd_result.dissimilarity) ≈ 100.0 atol = 1e-10
    end

    @testset "Dissimilarity for multiple datasets" begin
        erps = [EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5) for _ = 1:3]

        # Calculate dissimilarity for all
        gd_results = EegFun.global_dissimilarity(erps)

        @test gd_results isa Vector{DataFrame}
        @test length(gd_results) == 3

        for gd_result in gd_results
            @test hasproperty(gd_result, :dissimilarity)
            @test nrow(gd_result) == 126
        end
    end
end

@testset "GFP and Dissimilarity combined" begin
    @testset "Basic combined calculation" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate both
        result = EegFun.gfp_and_dissimilarity(erp_data)

        # Check structure
        @test result isa DataFrame
        @test hasproperty(result, :time)
        @test hasproperty(result, :gfp)
        @test hasproperty(result, :dissimilarity)
        @test nrow(result) == 126
    end

    @testset "Combined calculation with normalization" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate both with normalization
        result = EegFun.gfp_and_dissimilarity(erp_data, normalize = true)

        # Check normalization
        @test all(0 .<= result.gfp .<= 100)
        @test all(0 .<= result.dissimilarity .<= 100)
    end

    @testset "Combined vs separate calculations" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5)

        # Calculate combined
        combined = EegFun.gfp_and_dissimilarity(erp_data, normalize = true)

        # Calculate separately
        gfp_only = EegFun.gfp(erp_data, normalize = true)
        gd_only = EegFun.global_dissimilarity(erp_data, normalize = true)

        # Results should match
        @test all(abs.(combined.gfp .- gfp_only.gfp) .< 1e-10)
        @test all(abs.(combined.dissimilarity .- gd_only.dissimilarity) .< 1e-10)
    end

    @testset "Combined for multiple datasets" begin
        erps = [EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 50, n_channels = 5) for _ = 1:3]

        # Calculate for all
        results = EegFun.gfp_and_dissimilarity(erps)

        @test results isa Vector{DataFrame}
        @test length(results) == 3

        for result in results
            @test hasproperty(result, :gfp)
            @test hasproperty(result, :dissimilarity)
        end
    end
end

@testset "Plot GFP" begin
    _is_fig_or_nt(res) = (res isa Figure) || (res isa NamedTuple && hasproperty(res, :fig) && res.fig isa Figure)

    @testset "Basic plot creation" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5)

        # Create plot (without displaying)
        fig = EegFun.plot_gfp(erp_data, display_plot = false)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot with ERP traces" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5)

        fig = EegFun.plot_gfp(erp_data, display_plot = false, show_erp_traces = true)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot with dissimilarity" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5)

        fig = EegFun.plot_gfp(erp_data, display_plot = false, show_dissimilarity = true)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot all panels" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5)

        fig = EegFun.plot_gfp(erp_data, display_plot = false, show_erp_traces = true, show_dissimilarity = true)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot multiple datasets" begin
        erps = [EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5) for _ = 1:3]

        fig = EegFun.plot_gfp(erps, display_plot = false)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot from pre-computed GFP" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5)
        gfp_result = EegFun.gfp(erp_data, normalize = true)

        fig = EegFun.plot_gfp(gfp_result, display_plot = false)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot from pre-computed GFP with dissimilarity" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5)
        result = EegFun.gfp_and_dissimilarity(erp_data, normalize = true)

        fig = EegFun.plot_gfp(result, display_plot = false, show_dissimilarity = true)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot multiple pre-computed GFP" begin
        erps = [EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5) for _ = 1:3]
        gfp_results = EegFun.gfp.(erps, normalize = true)

        fig = EegFun.plot_gfp(gfp_results, display_plot = false)

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot with custom styling" begin
        erp_data = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 100, n_channels = 5)

        fig = EegFun.plot_gfp(erp_data, display_plot = false, color = :blue, linewidth = 3, xlim = (-0.1, 0.5), plot_title = "Test GFP")

        @test _is_fig_or_nt(fig)
    end

    @testset "Plot error handling" begin
        # DataFrame without required columns
        bad_df = DataFrame(x = [1, 2, 3])

        @test_throws Exception EegFun.plot_gfp(bad_df, display_plot = false)
    end
end

@testset "GFP with realistic data patterns" begin
    @testset "Constant signal (zero GFP)" begin
        # Create data where all channels have the same value
        df = DataFrame()
        df.time = [0.0, 0.1, 0.2]
        df.condition = [1, 1, 1]
        df.condition_name = ["test", "test", "test"]
        df.Ch1 = [1.0, 2.0, 3.0]
        df.Ch2 = [1.0, 2.0, 3.0]
        df.Ch3 = [1.0, 2.0, 3.0]

        layout =
            EegFun.Layout(DataFrame(label = [:Ch1, :Ch2, :Ch3], inc = [0.0, 0.0, 0.0], azi = [0.0, 0.0, 0.0]), nothing, nothing, nothing)
        erp_data = EegFun.ErpData("test_data", 1, "test", df, layout, 1000, EegFun.AnalysisInfo(), 10)

        # Calculate GFP
        gfp_result = EegFun.gfp(erp_data, normalize = false)

        # GFP should be zero (all channels identical)
        @test all(gfp_result.gfp .≈ 0.0)
    end

    @testset "High variance signal (high GFP)" begin
        # Create data with high variance across channels
        df = DataFrame()
        df.time = [0.0, 0.1, 0.2]
        df.condition = [1, 1, 1]
        df.condition_name = ["test", "test", "test"]
        df.Ch1 = [10.0, 10.0, 10.0]
        df.Ch2 = [0.0, 0.0, 0.0]
        df.Ch3 = [-10.0, -10.0, -10.0]

        layout =
            EegFun.Layout(DataFrame(label = [:Ch1, :Ch2, :Ch3], inc = [0.0, 0.0, 0.0], azi = [0.0, 0.0, 0.0]), nothing, nothing, nothing)
        erp_data = EegFun.ErpData("test_data", 1, "test", df, layout, 1000, EegFun.AnalysisInfo(), 10)

        # Calculate GFP
        gfp_result = EegFun.gfp(erp_data, normalize = false)

        # GFP should be high (large variance)
        @test all(gfp_result.gfp .> 5.0)
    end

    @testset "Spatial mean subtraction, zero-GFP, and single-timepoint guards" begin
        lay3 = EegFun.Layout(DataFrame(label = [:Ch1, :Ch2, :Ch3], inc = zeros(3), azi = zeros(3)), nothing, nothing, nothing)
        # Same topography at t=0.0 and t=0.1 up to a +100 μV DC shift across channels at t=0.1
        df_dc1 = DataFrame(time = [0.0, 0.1], Ch1 = [1.0, 1.0], Ch2 = [0.0, 0.0], Ch3 = [-1.0, -1.0])
        df_dc2 = DataFrame(time = [0.0, 0.1], Ch1 = [1.0, 101.0], Ch2 = [0.0, 100.0], Ch3 = [-1.0, 99.0])
        erp_dc1 = EegFun.ErpData("dc1", 1, "c1", df_dc1, lay3, 100, EegFun.AnalysisInfo(), 10)
        erp_dc2 = EegFun.ErpData("dc2", 1, "c1", df_dc2, lay3, 100, EegFun.AnalysisInfo(), 10)

        # Dissimilarity is reference-independent after spatial mean subtraction
        gd1 = EegFun.global_dissimilarity(erp_dc1)
        gd2 = EegFun.global_dissimilarity(erp_dc2)
        comb2 = EegFun.gfp_and_dissimilarity(erp_dc2)
        @test gd1.dissimilarity ≈ [0.0, 0.0] atol = 1e-12
        @test gd2.dissimilarity ≈ [0.0, 0.0] atol = 1e-12
        @test comb2.dissimilarity ≈ [0.0, 0.0] atol = 1e-12

        # Opposite polarity topographies yield maximum dissimilarity = 2.0
        df_opp = DataFrame(time = [0.0, 0.1], Ch1 = [1.0, -1.0], Ch2 = [0.0, 0.0], Ch3 = [-1.0, 1.0])
        erp_opp = EegFun.ErpData("opp", 1, "c1", df_opp, lay3, 100, EegFun.AnalysisInfo(), 10)
        @test EegFun.global_dissimilarity(erp_opp).dissimilarity[2] ≈ 2.0 atol = 1e-12

        # Zero GFP guard (all channels equal at t=0.0 -> gfp <= eps(Float64) -> finite 0.0, no NaN/Inf)
        df_zero_gfp = DataFrame(time = [0.0, 0.1], Ch1 = [5.0, 1.0], Ch2 = [5.0, -1.0], Ch3 = [5.0, 0.0])
        erp_zero_gfp = EegFun.ErpData("zg", 1, "c1", df_zero_gfp, lay3, 100, EegFun.AnalysisInfo(), 10)
        gd_zg = EegFun.global_dissimilarity(erp_zero_gfp)
        @test all(isfinite, gd_zg.dissimilarity)

        # Single timepoint guard (n_timepoints == 1)
        df_1tp = DataFrame(time = [0.0], Ch1 = [1.0], Ch2 = [0.0], Ch3 = [-1.0])
        erp_1tp = EegFun.ErpData("1tp", 1, "c1", df_1tp, lay3, 100, EegFun.AnalysisInfo(), 10)
        gd_1tp = EegFun.global_dissimilarity(erp_1tp)
        comb_1tp = EegFun.gfp_and_dissimilarity(erp_1tp)
        @test nrow(gd_1tp) == 1 && gd_1tp.dissimilarity == [0.0]
        @test nrow(comb_1tp) == 1 && comb_1tp.dissimilarity == [0.0]

        # Multi-participant Vector{ErpData} condition_selection matches .condition field (not positional index)
        erp_p1_c2 = copy(erp_dc1)
        erp_p1_c2.condition = 2
        erp_p2_c2 = copy(erp_opp)
        erp_p2_c2.condition = 2
        gfp_c2 = EegFun.gfp([erp_dc1, erp_dc2, erp_p1_c2, erp_p2_c2]; condition_selection = EegFun.conditions(2))
        @test length(gfp_c2) == 2
    end
end
