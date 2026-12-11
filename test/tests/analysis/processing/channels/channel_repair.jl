# Tests for spherical-spline and weighted-neighbor bad-channel interpolation.

using Test
using DataFrames
using Statistics
using OrderedCollections
using EegFun

@testset "channel_repair" begin
    @testset "neighbor_interpolation_continuous" begin
        dat = EegFun._create_test_continuous_data(n = 100, n_channels = 4)

        dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        EegFun.get_neighbors_xyz!(dat.layout, 0.5)

        original_data = copy(dat.data)

        EegFun.repair_channels!(dat, [:Ch2], method = :neighbor_interpolation)

        @test !isapprox(dat.data.Ch2, original_data.Ch2, rtol = 1e-10)

        @test isapprox(dat.data.Ch1, original_data.Ch1, rtol = 1e-10)
        @test isapprox(dat.data.Ch3, original_data.Ch3, rtol = 1e-10)
        @test isapprox(dat.data.Ch4, original_data.Ch4, rtol = 1e-10)
    end

    @testset "spherical_spline_continuous" begin
        dat = EegFun._create_test_continuous_data(n = 100, n_channels = 4)

        dat.layout.data.x3 = [0.0, 1.0, 0.0, -1.0]
        dat.layout.data.y3 = [1.0, 0.0, -1.0, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        original_data = copy(dat.data)

        EegFun.repair_channels!(dat, [:Ch2], method = :spherical_spline)

        @test !isapprox(dat.data.Ch2, original_data.Ch2, rtol = 1e-10)

        @test isapprox(dat.data.Ch1, original_data.Ch1, rtol = 1e-10)
        @test isapprox(dat.data.Ch3, original_data.Ch3, rtol = 1e-10)
        @test isapprox(dat.data.Ch4, original_data.Ch4, rtol = 1e-10)
    end

    @testset "non_mutating_version" begin
        dat = EegFun._create_test_continuous_data(n = 100, n_channels = 4)

        dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        EegFun.get_neighbors_xyz!(dat.layout, 0.5)

        original_data = copy(dat.data)

        repaired_dat = EegFun.repair_channels(dat, [:Ch2], method = :neighbor_interpolation)

        @test isapprox(dat.data.Ch2, original_data.Ch2, rtol = 1e-10)

        @test !isapprox(repaired_dat.data.Ch2, original_data.Ch2, rtol = 1e-10)

        @test isapprox(repaired_dat.data.Ch1, original_data.Ch1, rtol = 1e-10)
        @test isapprox(repaired_dat.data.Ch3, original_data.Ch3, rtol = 1e-10)
        @test isapprox(repaired_dat.data.Ch4, original_data.Ch4, rtol = 1e-10)
    end

    @testset "neighbor_interpolation_epoch" begin
        dat = EegFun._create_test_epoch_data(n = 100, n_epochs = 3, n_channels = 4)

        dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        EegFun.get_neighbors_xyz!(dat.layout, 0.5)

        original_data = [copy(epoch) for epoch in dat.data]

        EegFun.repair_channels!(dat, [:Ch2], method = :neighbor_interpolation)

        for i = 1:3
            @test !isapprox(dat.data[i].Ch2, original_data[i].Ch2, rtol = 1e-10)
        end

        for i = 1:3
            @test isapprox(dat.data[i].Ch1, original_data[i].Ch1, rtol = 1e-10)
            @test isapprox(dat.data[i].Ch3, original_data[i].Ch3, rtol = 1e-10)
            @test isapprox(dat.data[i].Ch4, original_data[i].Ch4, rtol = 1e-10)
        end
    end

    @testset "spherical_spline_epoch" begin
        dat = EegFun._create_test_epoch_data(n = 100, n_epochs = 3, n_channels = 4)

        dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        original_data = [copy(epoch) for epoch in dat.data]

        EegFun.repair_channels!(dat, [:Ch2], method = :spherical_spline)

        for i = 1:3
            @test !isapprox(dat.data[i].Ch2, original_data[i].Ch2, rtol = 1e-10)
        end

        for i = 1:3
            @test isapprox(dat.data[i].Ch1, original_data[i].Ch1, rtol = 1e-10)
            @test isapprox(dat.data[i].Ch3, original_data[i].Ch3, rtol = 1e-10)
            @test isapprox(dat.data[i].Ch4, original_data[i].Ch4, rtol = 1e-10)
        end
    end

    @testset "multiple_channels" begin
        dat = EegFun._create_test_continuous_data(n = 100, n_channels = 4)

        dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        EegFun.get_neighbors_xyz!(dat.layout, 0.5)

        original_data = copy(dat.data)

        EegFun.repair_channels!(dat, [:Ch2, :Ch3], method = :neighbor_interpolation)

        @test !isapprox(dat.data.Ch2, original_data.Ch2, rtol = 1e-10)
        @test !isapprox(dat.data.Ch3, original_data.Ch3, rtol = 1e-10)

        @test isapprox(dat.data.Ch1, original_data.Ch1, rtol = 1e-10)
        @test isapprox(dat.data.Ch4, original_data.Ch4, rtol = 1e-10)
    end

    @testset "error_handling" begin
        dat = EegFun._create_test_continuous_data(n = 100, n_channels = 4)

        @test_throws EegFun.EegFunError EegFun.repair_channels!(dat, [:Ch2], method = :unknown_method)
    end

    @testset "custom_parameters" begin
        dat = EegFun._create_test_continuous_data(n = 100, n_channels = 4)

        dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        original_data = copy(dat.data)

        EegFun.repair_channels!(dat, [:Ch2], method = :spherical_spline, m = 6, lambda = 1e-6)

        @test !isapprox(dat.data.Ch2, original_data.Ch2, rtol = 1e-10)
    end

    @testset "epoch_selection" begin
        dat = EegFun._create_test_epoch_data(n = 100, n_epochs = 3, n_channels = 4)

        dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]

        EegFun.get_neighbors_xyz!(dat.layout, 0.5)

        original_data = [copy(epoch) for epoch in dat.data]

        EegFun.repair_channels!(dat, [:Ch2], method = :neighbor_interpolation, epoch_selection = EegFun.epochs(1))

        @test !isapprox(dat.data[1].Ch2, original_data[1].Ch2, rtol = 1e-10)
        @test isapprox(dat.data[2].Ch2, original_data[2].Ch2, rtol = 1e-10)
        @test isapprox(dat.data[3].Ch2, original_data[3].Ch2, rtol = 1e-10)
    end

    @testset "Vector{<:EegData} methods" begin
        dat1 = EegFun._create_test_continuous_data(n = 100, n_channels = 4)
        dat2 = EegFun._create_test_continuous_data(n = 100, n_channels = 4)
        for d in [dat1, dat2]
            d.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
            d.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
            d.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]
            EegFun.get_neighbors_xyz!(d.layout, 0.5)
        end
        orig1_Ch2 = copy(dat1.data.Ch2)
        orig2_Ch2 = copy(dat2.data.Ch2)

        repaired_vec = EegFun.repair_channels([dat1, dat2], [:Ch2], method = :neighbor_interpolation)
        @test isapprox(dat1.data.Ch2, orig1_Ch2, rtol = 1e-10)
        @test !isapprox(repaired_vec[1].data.Ch2, orig1_Ch2, rtol = 1e-10)
        @test !isapprox(repaired_vec[2].data.Ch2, orig2_Ch2, rtol = 1e-10)

        EegFun.repair_channels!([dat1, dat2], [:Ch2], method = :neighbor_interpolation)
        @test !isapprox(dat1.data.Ch2, orig1_Ch2, rtol = 1e-10)
        @test !isapprox(dat2.data.Ch2, orig2_Ch2, rtol = 1e-10)
    end

    @testset "String channels and AbstractVector views" begin
        dat1 = EegFun._create_test_continuous_data(n = 100, n_channels = 4)
        dat1.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        dat1.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        dat1.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]
        EegFun.get_neighbors_xyz!(dat1.layout, 0.5)

        orig_Ch2 = copy(dat1.data.Ch2)
        repaired = EegFun.repair_channels(dat1, "Ch2", method = :neighbor_interpolation)
        @test !isapprox(repaired.data.Ch2, orig_Ch2, rtol = 1e-10)

        dats = [copy(dat1), copy(dat1), copy(dat1)]
        v = @view dats[1:2]
        EegFun.repair_channels!(v, ["Ch2"], method = :neighbor_interpolation)
        @test !isapprox(dats[1].data.Ch2, orig_Ch2, rtol = 1e-10)
        @test !isapprox(dats[2].data.Ch2, orig_Ch2, rtol = 1e-10)
        @test isapprox(dats[3].data.Ch2, orig_Ch2, rtol = 1e-10)
    end

    @testset "Order-independent neighbor repair, bad-neighbor exclusion, ErpData, and analysis_info" begin
        # 1. Exclude co-bad channels from neighbor weights independent of channel order
        df_rep = DataFrame(
            time = [0.0, 0.01, 0.02],
            sample = [1, 2, 3],
            Ch1 = [1000.0, 1000.0, 1000.0], # corrupted bad channel
            Ch2 = [-500.0, -500.0, -500.0], # corrupted bad channel (neighbor of Ch1!)
            Ch3 = [10.0, 20.0, 30.0],       # clean neighbor
            Ch4 = [30.0, 40.0, 50.0],       # clean neighbor
        )
        nb_dict = EegFun.OrderedDict(
            :Ch1 => EegFun.Neighbors([:Ch2, :Ch3, :Ch4], [1.0, 1.0, 1.0], [0.5, 0.25, 0.25]),
            :Ch2 => EegFun.Neighbors([:Ch1, :Ch3, :Ch4], [1.0, 1.0, 1.0], [0.5, 0.25, 0.25]),
            :Ch3 => EegFun.Neighbors([:Ch1, :Ch2, :Ch4], [1.0, 1.0, 1.0], [1 / 3, 1 / 3, 1 / 3]),
            :Ch4 => EegFun.Neighbors([:Ch1, :Ch2, :Ch3], [1.0, 1.0, 1.0], [1 / 3, 1 / 3, 1 / 3]),
        )
        lay_rep = EegFun.Layout(DataFrame(label = [:Ch1, :Ch2, :Ch3, :Ch4], inc = zeros(4), azi = zeros(4)), nb_dict, 0.5, :xyz)
        cont_ab = EegFun.ContinuousData("rep_ab", copy(df_rep), lay_rep, 100, EegFun.AnalysisInfo())
        cont_ba = EegFun.ContinuousData("rep_ba", copy(df_rep), lay_rep, 100, EegFun.AnalysisInfo())

        EegFun.repair_channels!(cont_ab, [:Ch1, :Ch2]; method = :neighbor_interpolation)
        EegFun.repair_channels!(cont_ba, [:Ch2, :Ch1]; method = :neighbor_interpolation)

        # Equal re-normalized clean weights (0.25/(0.25+0.25) = 0.5 each on Ch3 and Ch4) -> exact mean [20, 30, 40]
        @test cont_ab.data.Ch1 ≈ [20.0, 30.0, 40.0]
        @test cont_ab.data.Ch2 ≈ [20.0, 30.0, 40.0]
        # Order-independent!
        @test cont_ab.data.Ch1 ≈ cont_ba.data.Ch1
        @test cont_ab.data.Ch2 ≈ cont_ba.data.Ch2
        @test sort(cont_ab.analysis_info.repaired_channels) == [:Ch1, :Ch2]

        # 2. All neighbors bad -> warns, skips channel cleanly without corrupting with NaN, and omits from analysis_info
        cont_allbad = EegFun.ContinuousData("rep_skip", copy(df_rep), lay_rep, 100, EegFun.AnalysisInfo())
        @test_logs (:warn,) match_mode = :any EegFun.repair_channels!(
            cont_allbad,
            [:Ch1, :Ch2, :Ch3, :Ch4];
            method = :neighbor_interpolation,
        )
        @test cont_allbad.data.Ch1 == df_rep.Ch1
        @test isempty(cont_allbad.analysis_info.repaired_channels)

        # 3. ErpData support for both :neighbor_interpolation and :spherical_spline
        erp_dat = EegFun._create_test_erp_data(n_channels = 4, seed = 10)
        erp_dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        erp_dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        erp_dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]
        EegFun.get_neighbors_xyz!(erp_dat.layout, 0.5)
        erp_dat.data[!, :Ch2] .= 999.0

        erp_nb = EegFun.repair_channels(erp_dat, [:Ch2]; method = :neighbor_interpolation)
        @test erp_nb isa EegFun.ErpData
        @test all(abs.(erp_nb.data.Ch2) .< 100.0)
        @test erp_nb.analysis_info.repaired_channels == [:Ch2]

        erp_sp = EegFun.repair_channels(erp_dat, [:Ch2]; method = :spherical_spline)
        @test erp_sp isa EegFun.ErpData
        @test all(abs.(erp_sp.data.Ch2) .< 100.0)
        @test erp_sp.analysis_info.repaired_channels == [:Ch2]

        # 4. repair_channels!(dat, repair_info::ContinuousRepairInfo) defaults to repair_info.method
        cdat_sp = EegFun._create_test_continuous_data(n = 80, n_channels = 4, seed = 21)
        cdat_sp.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        cdat_sp.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        cdat_sp.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]
        cdat_sp.data[!, :Ch2] .= 500.0
        cdat_ref = EegFun.repair_channels(cdat_sp, [:Ch2]; method = :spherical_spline)
        rinfo = EegFun.ContinuousRepairInfo("sp_test", :spherical_spline, [:Ch2], Symbol[])
        EegFun.repair_channels!(cdat_sp, rinfo)
        @test cdat_sp.analysis_info.repaired_channels == [:Ch2]
        @test cdat_sp.data.Ch2 ≈ cdat_ref.data.Ch2

        # 5. ContinuousRepairInfo preserves .skipped and excludes skipped bad channels from spherical-spline donors
        lay_df6 = DataFrame(
            label = [:Ch1, :Ch2, :Ch3, :Ch4, :Ch5, :Ch6],
            inc = [60.0, 60.0, 60.0, 60.0, 60.0, 0.0],
            azi = [0.0, 20.0, 120.0, 180.0, 250.0, 0.0],
            x3 = [0.866, 0.814, -0.433, -0.866, -0.296, 0.0],
            y3 = [0.0, 0.296, 0.75, 0.0, -0.814, 0.0],
            z3 = [0.5, 0.5, 0.5, 0.5, 0.5, 1.0],
        )
        lay6 = EegFun.Layout(lay_df6, nothing, nothing, nothing)
        EegFun.get_neighbors_xyz!(lay6, 1.1)
        df6 = DataFrame(
            time = collect(0:49) ./ 100.0,
            sample = 1:50,
            Ch1 = fill(1.0e6, 50),  # adjacent bad pair (Ch1, Ch2) -> skipped by channel_repairable!
            Ch2 = fill(1.0e6, 50),
            Ch3 = sin.(range(0, 2π; length = 50)),
            Ch4 = cos.(range(0, 2π; length = 50)),
            Ch5 = fill(-1.0e6, 50), # isolated bad channel -> repairable
            Ch6 = 0.5 .* sin.(range(0, 4π; length = 50)),
        )

        # Neighbor interpolation preserves skipped
        cdat6_nb = EegFun.ContinuousData("c6_nb", copy(df6), copy(lay6), 100, EegFun.AnalysisInfo())
        rinfo6_nb = EegFun.create_continuous_repair_info(:neighbor_interpolation)
        EegFun.channel_repairable!(rinfo6_nb, [:Ch1, :Ch2, :Ch5], cdat6_nb.layout)
        @test rinfo6_nb.repaired == [:Ch5]
        @test sort(rinfo6_nb.skipped) == [:Ch1, :Ch2]
        EegFun.repair_channels!(cdat6_nb, rinfo6_nb)
        @test rinfo6_nb.repaired == [:Ch5]
        @test sort(rinfo6_nb.skipped) == [:Ch1, :Ch2]
        @test maximum(abs, cdat6_nb.data.Ch5) < 5.0

        # Spherical spline does not gate on neighbors (repairs adjacent bad pair too)
        cdat6_sp = EegFun.ContinuousData("c6_sp", copy(df6), copy(lay6), 100, EegFun.AnalysisInfo())
        rinfo6_sp = EegFun.create_continuous_repair_info(:spherical_spline)
        EegFun.channel_repairable!(rinfo6_sp, [:Ch1, :Ch2, :Ch5], cdat6_sp.layout)
        @test rinfo6_sp.repaired == [:Ch1, :Ch2, :Ch5]
        @test isempty(rinfo6_sp.skipped)
        EegFun.repair_channels!(cdat6_sp, rinfo6_sp)
        @test rinfo6_sp.repaired == [:Ch1, :Ch2, :Ch5]
        @test isempty(rinfo6_sp.skipped)
        @test maximum(abs, cdat6_sp.data.Ch1) < 5.0
        @test maximum(abs, cdat6_sp.data.Ch2) < 5.0
        @test maximum(abs, cdat6_sp.data.Ch5) < 5.0

        # When ContinuousRepairInfo already has pre-populated skipped channels, spherical spline preserves them
        # AND excludes those skipped bad channels (1e6 uV) from clean donors
        cdat6_sp_skip = EegFun.ContinuousData("c6_sp_skip", copy(df6), copy(lay6), 100, EegFun.AnalysisInfo())
        rinfo6_sp_skip = EegFun.ContinuousRepairInfo("continuous_repair", :spherical_spline, [:Ch5], [:Ch1, :Ch2])
        EegFun.repair_channels!(cdat6_sp_skip, rinfo6_sp_skip)
        @test rinfo6_sp_skip.repaired == [:Ch5]
        @test sort(rinfo6_sp_skip.skipped) == [:Ch1, :Ch2]
        @test maximum(abs, cdat6_sp_skip.data.Ch5) < 5.0
    end

    @testset "EpochData analysis_info tracking for whole vs partial epoch_selection" begin
        ep_whole = EegFun._create_test_epoch_data(n_epochs = 3, n_channels = 4, seed = 42)
        ep_whole.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        ep_whole.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        ep_whole.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]
        EegFun.get_neighbors_xyz!(ep_whole.layout, 0.5)

        ep_explicit_all = copy(ep_whole)
        ep_partial = copy(ep_whole)

        EegFun.repair_channels!(ep_whole, [:Ch2]; method = :neighbor_interpolation)
        @test ep_whole.analysis_info.repaired_channels == [:Ch2]
        @test ep_whole.analysis_info.n_channels_repaired == 1

        EegFun.repair_channels!(ep_explicit_all, [:Ch2]; method = :neighbor_interpolation, epoch_selection = EegFun.epochs())
        @test ep_explicit_all.analysis_info.repaired_channels == [:Ch2]

        EegFun.repair_channels!(ep_partial, [:Ch2]; method = :neighbor_interpolation, epoch_selection = EegFun.epochs([1]))
        @test isempty(ep_partial.analysis_info.repaired_channels)
        @test ep_partial.analysis_info.n_channels_repaired == 0
    end

end
