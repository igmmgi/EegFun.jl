# Tests for applying custom transformations across channels and epochs.

using Test
using DataFrames
using Random
using Statistics
using OrderedCollections
using EegFun

@testset "apply" begin

    Random.seed!(1234)

    @testset "apply_analysis_settings! - ContinuousData" begin

        # Test: High-pass filter only
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 3)
        settings = EegFun.AnalysisSettings(0.1, 0.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        @test dat.analysis_info.hp_filter == 0.1
        @test dat.analysis_info.lp_filter == 0.0

        # Test: Low-pass filter only
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 3)
        settings = EegFun.AnalysisSettings(0.0, 40.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        @test dat.analysis_info.hp_filter == 0.0
        @test dat.analysis_info.lp_filter == 40.0

        # Test: Both filters
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 3)
        settings = EegFun.AnalysisSettings(0.1, 40.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        @test dat.analysis_info.hp_filter == 0.1
        @test dat.analysis_info.lp_filter == 40.0

        # Test: Rereference (average)
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 3)
        original_mean = mean(Matrix(dat.data[:, [:Ch1, :Ch2, :Ch3]]))
        settings = EegFun.AnalysisSettings(0.0, 0.0, :avg, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        @test dat.analysis_info.reference == :avg
        # After average reference, mean should be approximately zero
        new_mean = mean(Matrix(dat.data[:, [:Ch1, :Ch2, :Ch3]]))
        @test abs(new_mean) < 1e-10

        # Test: Channel repair (neighbor interpolation)
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 5)
        # Create a layout with neighbors for repair
        layout_df = DataFrame(label = [:Ch1, :Ch2, :Ch3, :Ch4, :Ch5], inc = zeros(5), azi = zeros(5))
        # Create neighbors dict manually for testing
        neighbors_dict = OrderedCollections.OrderedDict(
            :Ch1 => EegFun.Neighbors([:Ch2, :Ch3], [1.0, 1.0], [1.0, 1.0]),
            :Ch2 => EegFun.Neighbors([:Ch1, :Ch3, :Ch4], [1.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
            :Ch3 => EegFun.Neighbors([:Ch1, :Ch2, :Ch4], [1.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
            :Ch4 => EegFun.Neighbors([:Ch2, :Ch3, :Ch5], [1.0, 1.0, 1.0], [1.0, 1.0, 1.0]),
            :Ch5 => EegFun.Neighbors([:Ch3, :Ch4], [1.0, 1.0], [1.0, 1.0]),
        )
        layout = EegFun.Layout(layout_df, neighbors_dict, nothing, nothing)
        dat.layout = layout

        # Set a channel to NaN to test repair
        dat.data[!, :Ch3] .= NaN

        settings = EegFun.AnalysisSettings(0.0, 0.0, :none, [:Ch3], :neighbor_interpolation, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        # Ch3 should be repaired (no longer all NaN)
        @test !all(isequal(NaN), dat.data.Ch3)

        # Test: Selected regions
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 3)
        settings = EegFun.AnalysisSettings(0.0, 0.0, :none, Symbol[], :none, [(0.1, 0.3), (0.5, 0.7)], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        @test hasproperty(dat.data, :selected_region)
        @test dat.data.selected_region isa AbstractVector{Bool}
        @test length(dat.data.selected_region) == nrow(dat.data)

        # Test: Combined settings
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 3)
        settings = EegFun.AnalysisSettings(0.1, 40.0, :avg, Symbol[], :none, [(0.1, 0.3)], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        @test dat.analysis_info.hp_filter == 0.1
        @test dat.analysis_info.lp_filter == 40.0
        @test dat.analysis_info.reference == :avg
        @test hasproperty(dat.data, :selected_region)
    end

    @testset "apply_analysis_settings! - ErpData" begin
        # Create test ERP data
        erp = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 1000, n_channels = 3)
        original_data = copy(erp.data)

        # Test with low-pass filter
        settings = EegFun.AnalysisSettings(0.0, 40.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(erp, settings)
        @test erp.analysis_info.lp_filter == 40.0

        # Test with rereference
        erp = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 1000, n_channels = 3)
        settings = EegFun.AnalysisSettings(0.0, 0.0, :avg, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(erp, settings)
        @test erp.analysis_info.reference == :avg

        # Test with selected regions
        erp = EegFun._create_test_erp_data(participant = 1, condition = 1, fs = 1000, n_channels = 3)
        settings = EegFun.AnalysisSettings(0.0, 0.0, :none, Symbol[], :none, [(-0.1, 0.1)], Int[])
        EegFun.apply_analysis_settings!(erp, settings)
        @test hasproperty(erp.data, :selected_region)
    end

    @testset "apply_analysis_settings! - EpochData" begin
        # Create test epoch data
        epochs = EegFun._create_test_epoch_data(n = 500, fs = 1000, n_channels = 3, n_epochs = 3)
        original_data = copy(epochs.data)

        # Test with low-pass filter
        settings = EegFun.AnalysisSettings(0.0, 40.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(epochs, settings)
        @test epochs.analysis_info.lp_filter == 40.0

        # Test with rereference
        epochs = EegFun._create_test_epoch_data(n = 500, fs = 1000, n_channels = 3, n_epochs = 3)
        settings = EegFun.AnalysisSettings(0.0, 0.0, :avg, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(epochs, settings)
        @test epochs.analysis_info.reference == :avg

        # Test with selected regions
        epochs = EegFun._create_test_epoch_data(n = 500, fs = 1000, n_channels = 3, n_epochs = 3)
        settings = EegFun.AnalysisSettings(0.0, 0.0, :none, Symbol[], :none, [(-0.1, 0.1)], Int[])
        EegFun.apply_analysis_settings!(epochs, settings)
        # Each epoch DataFrame should have selected_region column
        for epoch_df in epochs.data
            @test hasproperty(epoch_df, :selected_region)
        end
    end

    @testset "apply_analysis_settings! - with ICA" begin

        # Create shared ICA result (expensive — compute once)
        base_dat = EegFun._create_test_continuous_data(n = 500, fs = 1000, n_channels = 3)
        ica_result = EegFun.run_ica(base_dat, n_components = 2)

        # Test without ICA component removal
        dat = copy(base_dat)
        settings = EegFun.AnalysisSettings(0.1, 40.0, :avg, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, ica_result, settings)
        @test dat.analysis_info.hp_filter == 0.1
        @test dat.analysis_info.lp_filter == 40.0
        @test dat.analysis_info.reference == :avg

        # Test with ICA component removal
        dat = copy(base_dat)
        original_n_channels = EegFun.n_channels(dat)
        settings = EegFun.AnalysisSettings(0.0, 0.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], [1])
        EegFun.apply_analysis_settings!(dat, ica_result, settings)
        # After removing 1 component, should still have same number of channels
        # (ICA removal affects data values, not channel count)
        @test EegFun.n_channels(dat) == original_n_channels

        # Test with all settings including ICA
        dat = copy(base_dat)
        settings = EegFun.AnalysisSettings(0.1, 40.0, :avg, Symbol[], :none, [(0.1, 0.3)], [1])
        EegFun.apply_analysis_settings!(dat, ica_result, settings)
        @test dat.analysis_info.hp_filter == 0.1
        @test dat.analysis_info.lp_filter == 40.0
        @test dat.analysis_info.reference == :avg
        @test hasproperty(dat.data, :selected_region)
    end

    @testset "apply_analysis_settings - non-mutating" begin
        # Test non-mutating version
        dat = EegFun._create_test_continuous_data(n = 500, fs = 1000, n_channels = 3)
        original_hp = dat.analysis_info.hp_filter
        original_lp = dat.analysis_info.lp_filter

        settings = EegFun.AnalysisSettings(0.1, 40.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        dat_new = EegFun.apply_analysis_settings(dat, settings)

        # Original should be unchanged
        @test dat.analysis_info.hp_filter == original_hp
        @test dat.analysis_info.lp_filter == original_lp

        # New data should be modified
        @test dat_new.analysis_info.hp_filter == 0.1
        @test dat_new.analysis_info.lp_filter == 40.0

        # Test with ICA (reuse shared ICA from above is not possible across testsets,
        # but we use smaller n to keep it fast)
        dat = EegFun._create_test_continuous_data(n = 500, fs = 1000, n_channels = 3)
        ica_result = EegFun.run_ica(dat, n_components = 2)
        original_hp = dat.analysis_info.hp_filter

        settings = EegFun.AnalysisSettings(0.1, 0.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], [1])
        dat_new = EegFun.apply_analysis_settings(dat, ica_result, settings)

        # Original should be unchanged
        @test dat.analysis_info.hp_filter == original_hp
        @test isempty(ica_result.removed_activations)

        # Calling non-mutating apply_analysis_settings again should produce identical results
        dat_new2 = EegFun.apply_analysis_settings(dat, ica_result, settings)
        @test dat_new2.data.Ch1 == dat_new.data.Ch1

        # New data should be modified
        @test dat_new.analysis_info.hp_filter == 0.1
    end

    @testset "Edge cases" begin
        # No-op settings should leave data unchanged
        dat = EegFun._create_test_continuous_data(n = 1000, fs = 1000, n_channels = 3)
        original_hp = dat.analysis_info.hp_filter
        original_lp = dat.analysis_info.lp_filter
        original_ref = dat.analysis_info.reference
        settings = EegFun.AnalysisSettings(0.0, 0.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, settings)
        @test dat.analysis_info.hp_filter == original_hp
        @test dat.analysis_info.lp_filter == original_lp
        @test dat.analysis_info.reference == original_ref
        @test !hasproperty(dat.data, :selected_region)

        # Empty ICA components (should not error)
        dat = EegFun._create_test_continuous_data(n = 500, fs = 1000, n_channels = 3)
        ica_result = EegFun.run_ica(dat, n_components = 2)
        settings = EegFun.AnalysisSettings(0.0, 0.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], Int[])
        EegFun.apply_analysis_settings!(dat, ica_result, settings)
        # Should complete without error

        # Custom multi-channel reference_channels, repair-before-rereference order, and non-mutating ICA replay
        dat_cr = EegFun._create_test_continuous_data(n = 400, fs = 1000, n_channels = 4, seed = 77)
        neighbors_cr = OrderedCollections.OrderedDict(
            :Ch1 => EegFun.Neighbors([:Ch2, :Ch3], [1.0, 1.0], [0.5, 0.5]),
            :Ch2 => EegFun.Neighbors([:Ch1, :Ch3, :Ch4], [1.0, 1.0, 1.0], [1 / 3, 1 / 3, 1 / 3]),
            :Ch3 => EegFun.Neighbors([:Ch1, :Ch2, :Ch4], [1.0, 1.0, 1.0], [1 / 3, 1 / 3, 1 / 3]),
            :Ch4 => EegFun.Neighbors([:Ch2, :Ch3], [1.0, 1.0], [0.5, 0.5]),
        )
        dat_cr.layout.neighbors = neighbors_cr

        # Corrupt Ch4 with a massive spike; repairing before custom rereference prevents spike contamination
        dat_cr.data[!, :Ch4] .= 1e6
        settings_custom = EegFun.AnalysisSettings(
            hp_filter = 0.0,
            lp_filter = 0.0,
            reference = :custom,
            repaired_channels = [:Ch4],
            repair_method = :neighbor_interpolation,
            reference_channels = [:Ch1, :Ch2],
        )
        EegFun.apply_analysis_settings!(dat_cr, settings_custom)
        @test maximum(abs, dat_cr.data.Ch3) < 10.0

        # Calling mutating apply_analysis_settings!(dat, ica, settings) twice does not mutate ica or skip 2nd dataset
        d1 = copy(dat)
        d2 = copy(dat)
        settings_ica = EegFun.AnalysisSettings(0.0, 0.0, :none, Symbol[], :none, Tuple{Float64,Float64}[], [1])
        EegFun.apply_analysis_settings!(d1, ica_result, settings_ica)
        EegFun.apply_analysis_settings!(d2, ica_result, settings_ica)
        @test isempty(ica_result.removed_activations)
        @test d1.data.Ch1 ≈ d2.data.Ch1
        @test !(d1.data.Ch1 ≈ dat.data.Ch1)
    end
end
