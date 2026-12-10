# Tests for RDM heatmap, timecourse, and model correlation RSA plotting.

using Test
using CairoMakie
using EegFun

@testset "plot_rsa" begin
    dat = EegFun._create_test_epoch_data_vector(conditions = 1:3, n_epochs = 5, n_channels = 3)

    model = EegFun.create_rdm([1, 1, 2])

    res = EegFun.rsa(dat)
    res = EegFun.compare_models(res, [model])
    # Populate significant p_values so horizontal significance bar path is exercised
    res.p_values = fill(0.01, length(res.times), 1)

    @testset "basic functionality and return shape" begin
        result = EegFun.plot_rsa(res; display_plot = false)
        @test result isa NamedTuple
        @test result.fig isa Figure
        @test result.axes isa Vector{Axis}
        @test length(result.axes) == 1
        @test result.axes[1].title[] == "Model Correlations"
        # Contiguous significance bar Poly should be drawn (no :star5 scatter clutter)
        @test any(p -> p isa Makie.Poly, result.axes[1].scene.plots)
        @test !any(p -> p isa Makie.Scatter, result.axes[1].scene.plots)
    end

    @testset "tuple xlim/ylim/colorrange, show_title, and plot_type dispatch" begin
        res_cor = EegFun.plot_rsa(
            res;
            plot_type = :correlations,
            xlim = (-0.1, 0.4),
            ylim = (-0.5, 1.0),
            show_title = false,
            display_plot = false,
        )
        @test res_cor.fig isa Figure
        @test res_cor.axes[1].title[] == ""

        res_rdm = EegFun.plot_rsa(res; plot_type = :rdm, colorrange = (0.0, 1.5), show_title = true, display_plot = false)
        @test res_rdm.fig isa Figure
        @test startswith(res_rdm.axes[1].title[], "RDM at ")
        @test res_rdm.axes[1].yreversed[] == true
        hm = only(filter(p -> p isa Makie.Heatmap, res_rdm.axes[1].scene.plots))
        @test hm.colormap[] === :Blues
        # Auto cell annotations for <= 10 conditions
        @test any(p -> p isa Makie.Text, res_rdm.axes[1].scene.plots)

        res_rdm_noann = EegFun.plot_rdm_heatmap(res; annotate = false, colormap = :viridis, display_plot = false)
        @test !any(p -> p isa Makie.Text, res_rdm_noann.axes[1].scene.plots)

        res_tc = EegFun.plot_rdm_timecourse(res; xlim = (-0.1, 0.4), display_plot = false)
        @test res_tc.fig isa Figure
        @test res_tc.axes[1].title[] == "RDM Timecourse"

        res_tc_dispatch = EegFun.plot_rsa(res; plot_type = :timecourse, condition_pairs = :mean, display_plot = false)
        @test res_tc_dispatch.fig isa Figure
        @test res_tc_dispatch.axes[1].title[] == "Mean RDM Dissimilarity"
        @test any(p -> p isa Makie.Band, res_tc_dispatch.axes[1].scene.plots)

        # Noise-ceiling band rendering and auto y-limits expansion
        res_nc = copy(res)
        n_t = length(res_nc.times)
        res_nc.noise_ceiling = EegFun.NoiseCeiling(fill(0.2, n_t), fill(0.6, n_t), 4)
        out_nc = EegFun.plot_model_correlations(res_nc; display_plot = false)
        @test out_nc.fig isa Figure && length(out_nc.axes) == 1
        @test any(p -> p isa Makie.Band, out_nc.axes[1].scene.plots)
    end

    @testset "multi-timepoint RDM heatmap grid" begin
        tps = [res.times[1], res.times[div(end, 2)], res.times[end]]
        res_multi = EegFun.plot_rdm_heatmap(res; time_point = tps, display_plot = false)
        @test res_multi.fig isa Figure
        @test length(res_multi.axes) == 3
        @test all(ax -> ax.yreversed[] == true, res_multi.axes)
        @test count(c -> c isa Colorbar, res_multi.fig.content) == 1
    end
end
