# Tests for 2D scalp potential topography interpolation and plotting.

using Test
using DataFrames
using CairoMakie
using EegFun

@testset "plot_topography" begin
    erp1 = EegFun._create_test_erp_data(n_channels = 6, condition = 1)
    erp2 = EegFun._create_test_erp_data(n_channels = 6, condition = 2)
    for erp in (erp1, erp2)
        erp.layout.data.inc = [10.0, 20.0, 30.0, 40.0, 50.0, 60.0]
        erp.layout.data.azi = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
        EegFun.polar_to_cartesian_xy!(erp.layout)
    end

    @testset "ErpData and Vector{ErpData} return shape & kwargs" begin
        res1 = EegFun.plot_topography(erp1; colorrange = (-5.0, 5.0), display_plot = false)
        @test res1 isa NamedTuple
        @test res1.fig isa Figure
        @test res1.axes isa Vector{Axis}
        @test length(res1.axes) == 1
        @test !haskey(res1.axes[1].interactions, :dragpan)

        res_bins = EegFun.plot_topography(erp1; colorrange = (-4.0, 4.0), n_topo = 3, display_plot = false)
        @test res_bins.fig isa Figure
        @test length(res_bins.axes) == 3

        res_vec = EegFun.plot_topography([erp1, erp2]; n_topo = 2, colorbar_plot = true, display_plot = false)
        @test res_vec.fig isa Figure
        @test length(res_vec.axes) == 4
    end

    @testset "EpochData and Vector{EpochData} forward kwargs" begin
        ep1 = EegFun._create_test_epoch_data(n_channels = 6, n_epochs = 4, condition = 1)
        ep2 = EegFun._create_test_epoch_data(n_channels = 6, n_epochs = 4, condition = 2)
        for ep in (ep1, ep2)
            ep.layout.data.inc = [10.0, 20.0, 30.0, 40.0, 50.0, 60.0]
            ep.layout.data.azi = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
            EegFun.polar_to_cartesian_xy!(ep.layout)
        end

        res_ep = EegFun.plot_topography(ep1, 2; colorrange = (-3.0, 3.0), display_plot = false)
        @test res_ep.fig isa Figure
        @test length(res_ep.axes) == 1

        erp_conv = EegFun._convert_to_erp_for_plotting([ep1, ep2])
        @test length(erp_conv) == 2
        @test all(x -> x isa EegFun.ErpData, erp_conv)

        res_vec_ep = EegFun.plot_topography(
            [ep1, ep2],
            2;
            colormap = :viridis,
            colorrange = (-2.5, 2.5),
            colorbar_plot = false,
            display_plot = false,
        )
        @test length(res_vec_ep) == 2
        @test res_vec_ep[1].fig isa Figure
        @test length(res_vec_ep[1].axes) == 1
        cf = only(filter(p -> p isa Makie.Contourf, res_vec_ep[1].axes[1].scene.plots))
        @test cf.colorrange[] == (-2.5, 2.5)
    end

    @testset "_scale_topo_levels! updates Contourf levels and colorrange in sync" begin
        res = EegFun.plot_topography(erp1; colorrange = (-4.0, 4.0), num_levels = 10, point_plot = true, display_plot = false)
        EegFun._scale_topo_levels!(res.axes[1], 0.5)
        cf = only(filter(p -> p isa Makie.Contourf, res.axes[1].scene.plots))
        @test cf.colorrange[] == (-2.0, 2.0)
        @test first(cf.levels[]) ≈ -2.0
        @test last(cf.levels[]) ≈ 2.0
    end

    @testset "dark theme background mask resolution" begin
        Makie.with_theme(Makie.Theme(backgroundcolor = Makie.RGBf(0.1, 0.1, 0.12))) do
            res_dark = EegFun.plot_topography(erp1; display_plot = false)
            @test res_dark.fig isa Figure
            polys = filter(p -> p isa Makie.Poly, res_dark.axes[1].scene.plots)
            @test !isempty(polys)
            @test polys[end].color[] == Makie.to_color(Makie.RGBf(0.1, 0.1, 0.12))
        end
    end

    @testset "Vector, Dict, and DataFrame + Layout overloads" begin
        lay = copy(erp1.layout)
        vals = [0.4, -0.2, 0.8, -0.6, 0.1, 0.5]

        # AbstractVector standalone & mutating
        res_v = EegFun.plot_topography(vals, lay; colorrange = (-1.0, 1.0), display_plot = false)
        @test res_v.fig isa Figure && length(res_v.axes) == 1
        cf_v = only(filter(p -> p isa Makie.Contourf, res_v.axes[1].scene.plots))
        @test cf_v.colorrange[] == (-1.0, 1.0)

        fig_m = Figure()
        ax_m = Axis(fig_m[1, 1]; aspect = DataAspect(), titlesize = 11.0)
        EegFun.plot_topography!(
            fig_m,
            ax_m,
            vals,
            lay;
            channel_selection = EegFun.channels([:Ch1, :Ch2, :Ch3, :Ch4]),
            plot_title = "Correlation r",
            colorbar_plot = false,
            clip_to_head = true,
        )
        @test ax_m.title[] == "Correlation r"
        @test ax_m.titlesize[] == 11.0
        @test any(p -> p isa Makie.Contourf, ax_m.scene.plots)
        @test_throws EegFun.EegFunError EegFun.plot_topography(vals[1:3], lay; display_plot = false)

        # AbstractDict (Symbol & String keys, including subset of layout)
        d_sym = Dict(lay.data.label[i] => vals[i] for i = 1:5)
        res_d = EegFun.plot_topography(d_sym, lay; colorbar_plot = false, display_plot = false)
        @test res_d.fig isa Figure
        d_str = Dict(String(lay.data.label[i]) => vals[i] for i = 1:6)
        ax_d = Axis(fig_m[1, 2]; aspect = DataAspect())
        EegFun.plot_topography!(fig_m, ax_d, d_str, lay; colorbar_plot = false)
        @test any(p -> p isa Makie.Contourf, ax_d.scene.plots)
        @test_throws EegFun.EegFunError EegFun.plot_topography(Dict(:NoSuchCh => 1.0), lay; display_plot = false)

        # Wide DataFrame (multi-row average) + Long/tidy DataFrame (explicit & auto-detected value_col)
        wide_df = DataFrame([lay.data.label[i] => [vals[i], vals[i] + 0.2] for i = 1:6])
        res_wide = EegFun.plot_topography(wide_df, lay; display_plot = false)
        @test res_wide.fig isa Figure

        long_df = DataFrame(channel = lay.data.label, r = vals, p = fill(0.01, 6))
        res_long = EegFun.plot_topography(long_df, lay; value_col = :r, colorbar_plot = false, display_plot = false)
        @test res_long.fig isa Figure
        @test_throws EegFun.EegFunError EegFun.plot_topography(long_df, lay; display_plot = false)

        long_single = DataFrame(label = String.(lay.data.label), score = vals)
        ax_l = Axis(fig_m[1, 3]; aspect = DataAspect())
        EegFun.plot_topography!(fig_m, ax_l, long_single, lay; colorbar_plot = false)
        @test any(p -> p isa Makie.Contourf, ax_l.scene.plots)
    end
end
