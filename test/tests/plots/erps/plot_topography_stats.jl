# Tests for statistical t-value and cluster-masked scalp topography plotting.

using Test
using DataFrames
using CairoMakie
using EegFun

@testset "plot_topography_stats" begin
    dats = EegFun.ErpData[]
    for p = 1:3, c = 1:2
        erp = EegFun._create_test_erp_data(participant = p, condition = c, n_channels = 6)
        erp.layout.data.inc = [10.0, 20.0, 30.0, 40.0, 50.0, 60.0]
        erp.layout.data.azi = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
        EegFun.polar_to_cartesian_xy!(erp.layout)
        push!(dats, erp)
    end

    stat_data = EegFun.prepare_stats(dats; design = :paired)
    analytic_res = EegFun.analytic_test(stat_data)
    perm_res = EegFun.permutation_test(stat_data; n_permutations = 10)

    @testset "AnalyticResult and PermutationResult return shapes & modes" begin
        for res_stat in (analytic_res, perm_res)
            for mode in (:tvalues, :difference)
                out = EegFun.plot_topography_stats(res_stat; topo_data = mode, n_topos = 3, colorbar_plot = true, display_plot = false)
                @test out isa NamedTuple
                @test out.fig isa Figure
                @test out.axes isa Vector{Axis}
                @test length(out.axes) == 3
                @test haskey(out, :colorbar)
            end
        end

        out_cr = EegFun.plot_topography_stats(analytic_res; colorrange = (-3.0, 3.0), n_topos = 2, display_plot = false)
        @test out_cr.fig isa Figure
        cf = only(filter(p -> p isa Makie.Contourf, out_cr.axes[1].scene.plots))
        @test cf.colorrange[] == (-3.0, 3.0)

        # Narrow analysis_interval aligns :difference rows to result.time_points (not row 1 = -0.5s)
        dats_win = deepcopy(dats)
        for erp in dats_win, ch in EegFun.channel_labels(erp)
            erp.data[!, ch] .= ifelse.(erp.data.time .>= 0.2, erp.condition == 1 ? 10.0 : 0.0, 0.0)
        end
        prep_win = EegFun.prepare_stats(dats_win; design = :paired, analysis_interval = (0.3, 0.5))
        res_win = EegFun.analytic_test(prep_win)
        out_diff = EegFun.plot_topography_stats(res_win; topo_data = :difference, n_topos = 1, display_plot = false)
        cf_diff = only(filter(p -> p isa Makie.Contourf, out_diff.axes[1].scene.plots))
        @test cf_diff.colorrange[][2] ≈ 10.0 atol = 1e-6
    end

    @testset "Subsets layout to result.electrodes instead of zero-filling unanalyzed channels" begin
        # Add an unanalyzed channel :ExtraCh to a copy of the layout on result.data
        extra_layout = copy(analytic_res.data[1].layout)
        push!(extra_layout.data, (label = :ExtraCh, inc = 15.0, azi = 30.0, x2 = 0.15, y2 = 0.25); cols = :subset)
        d1_extra = copy(analytic_res.data[1])
        d2_extra = copy(analytic_res.data[2])
        d1_extra.layout = extra_layout
        d2_extra.layout = copy(extra_layout)
        res_subset = EegFun.AnalyticResult(
            analytic_res.test_info,
            [d1_extra, d2_extra],
            analytic_res.stat_matrix,
            analytic_res.masks,
            analytic_res.electrodes,
            analytic_res.time_points,
            analytic_res.critical_t,
            analytic_res.se,
            analytic_res.se_cond1,
            analytic_res.se_cond2,
            analytic_res.se_diff,
        )
        out_sub = EegFun.plot_topography_stats(res_subset; n_topos = 2, point_plot = true, display_plot = false)
        @test out_sub.fig isa Figure
        scatters = filter(p -> p isa Makie.Scatter, out_sub.axes[1].scene.plots)
        # Only the 6 analyzed electrodes are plotted
        @test any(sc -> length(sc[1][]) == 6, scatters)
        @test !any(sc -> length(sc[1][]) == 7, scatters)
    end

    @testset "plot_topography_stats!, clip_to_head, and to_data_frame(::PermutationResult)" begin
        fig = Figure(size = (600, 300))
        ax1 = Axis(fig[1, 1], aspect = DataAspect())
        ax2 = Axis(fig[1, 2], aspect = DataAspect())

        out1 = EegFun.plot_topography_stats!(
            fig,
            ax1,
            perm_res;
            interval_selection = (0.0, 0.2),
            colorrange = (-4.0, 4.0),
            clip_to_head = true,
            highlight_electrodes = [:Ch1, :Ch2],
            plot_title = "Cluster T-map",
        )
        @test out1.fig === fig
        @test out1.ax === ax1
        @test ax1.title[] == "Cluster T-map"

        out2 = EegFun.plot_topography_stats!(
            fig,
            ax2,
            analytic_res;
            topo_data = :difference,
            interval_selection = (0.0, 0.2),
            clip_to_head = true,
        )
        @test out2.ax === ax2

        # Direct plot_topography! with clip_to_head = true
        fig_t = Figure(size = (300, 300))
        ax_t = Axis(fig_t[1, 1], aspect = DataAspect())
        EegFun.plot_topography!(fig_t, ax_t, dats[1]; interval_selection = (0.0, 0.2), clip_to_head = true, colorbar_plot = false)
        @test any(p -> p isa Makie.Contourf, ax_t.scene.plots)

        # to_data_frame(::PermutationResult)
        cdf_all = EegFun.to_data_frame(perm_res)
        @test cdf_all isa DataFrame
        for col in (:polarity, :cluster_id, :t_start, :t_end, :n_electrodes, :cluster_stat, :p_value, :is_significant, :electrodes)
            @test col in propertynames(cdf_all)
        end
        @test nrow(cdf_all) == length(perm_res.clusters.positive) + length(perm_res.clusters.negative)

        cdf_sig = EegFun.to_data_frame(perm_res; significant_only = true)
        @test all(cdf_sig.is_significant)
    end
end
