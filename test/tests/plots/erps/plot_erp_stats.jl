# Tests for ERP condition-comparison and significant-interval statistical plotting.

using Test
using CairoMakie
using EegFun

@testset "plot_erp_stats" begin
    dat1 = EegFun._create_test_erp_data(participant = 1, n_channels = 3)
    dat2 = EegFun._create_test_erp_data(participant = 2, n_channels = 3)
    dat3 = EegFun._create_test_erp_data(participant = 1, condition = 2, n_channels = 3)
    dat4 = EegFun._create_test_erp_data(participant = 2, condition = 2, n_channels = 3)

    all_dat = [dat1, dat2, dat3, dat4]

    stat_data = EegFun.prepare_stats(all_dat; design = :paired)
    res = EegFun.analytic_test(stat_data)

    @testset "basic functionality" begin
        result = EegFun.plot_erp_stats(res; display_plot = false)
        @test result.fig isa Figure
        @test length(result.axes) > 0
    end

    @testset "channel selection" begin
        result = EegFun.plot_erp_stats(res; channel_selection = EegFun.channels([1]), display_plot = false)
        @test result.fig isa Figure

        res_sym = EegFun.plot_erp_stats(res; channel_selection = :Ch1, channel_plot_order = ["Ch1"], display_plot = false)
        @test res_sym.fig isa Figure

        res_str = EegFun.plot_erp_stats(res; channel_selection = ["Ch1", "Ch2"], channel_plot_order = ["Ch2", "Ch1"], display_plot = false)
        @test res_str.fig isa Figure

        res_custom = EegFun.plot_erp_stats(
            res;
            layout = :grid,
            channel_selection = EegFun.channels([:Ch1, :Ch2]),
            ylabel = "Custom Y",
            plot_title = "Custom Title",
            display_plot = false,
        )
        @test res_custom.axes[1].ylabel[] == "Custom Y"
        @test res_custom.axes[1].title[] == "Custom Title"

        res_inner = EegFun.plot_erp_stats(
            res;
            layout = :grid,
            channel_selection = EegFun.channels([:Ch1, :Ch2]),
            plot_title_position = (0.5, 0.9),
            display_plot = false,
        )
        @test res_inner.axes[1].title[] == ""
        @test any(p -> p isa Makie.Text, res_inner.axes[1].scene.plots)
    end

    @testset "PermutationResult critical_t shapes and significance_position" begin
        for thresh_method in (:parametric, :nonparametric_common, :nonparametric_individual)
            perm_res = EegFun.permutation_test(stat_data; n_permutations = 10, threshold_method = thresh_method)
            out_perm =
                EegFun.plot_erp_stats(perm_res; plot_critical_t = true, significance_position = :top, legend = false, display_plot = false)
            @test out_perm.fig isa Figure
            @test out_perm.axes isa Vector{Axis}
            @test length(out_perm.axes) > 0
        end
    end

    @testset "plot_erp_measurements and plot_erp_measurement_gui" begin
        # Multi-participant vector returns one figure NamedTuple per participant
        res_meas_multi = EegFun.plot_erp_measurements(all_dat, "mean_amplitude"; analysis_interval = (0.0, 0.2), display_plot = false)
        @test res_meas_multi isa Vector{NamedTuple}
        @test length(res_meas_multi) == 2
        @test res_meas_multi[1].fig isa Figure
        @test res_meas_multi[1].axes isa Vector{Axis}

        # Single-participant condition overlay aligns overlays with channel_plot_order
        p1_c1 = copy(dat1)
        p1_c1.data[!, :Ch1] .= 10.0
        p1_c1.data[!, :Ch2] .= -20.0
        res_ord = EegFun.plot_erp_measurements(
            [p1_c1],
            "mean_amplitude";
            layout = :grid,
            channel_selection = EegFun.channels([:Ch1, :Ch2]),
            channel_plot_order = [:Ch2, :Ch1],
            analysis_interval = (0.0, 0.2),
            display_plot = false,
        )
        @test res_ord.axes[1].title[] == "Ch2"
        @test res_ord.axes[2].title[] == "Ch1"
        txt_ax1 = only(filter(p -> p isa Makie.Text, res_ord.axes[1].scene.plots))
        txt_ax2 = only(filter(p -> p isa Makie.Text, res_ord.axes[2].scene.plots))
        @test occursin("-20.00", string(txt_ax1.text[]))
        @test occursin("10.00", string(txt_ax2.text[]))

        gui_res = EegFun.plot_erp_measurement_gui(dat1; analysis_type = "max_peak_latency", display_plot = false)
        @test gui_res.fig isa Figure
        @test gui_res.axes isa Vector{Axis}
        @test haskey(gui_res, :screen)
    end

    @testset "plot_stat_heatmap sort_channels and caller Axis styling preservation" begin
        # Assign distinct anterior-to-posterior coordinates: Ch1 frontal (+y2), Ch2 central (0), Ch3 occipital (-y2)
        d_sorted = [copy(d) for d in all_dat]
        for d in d_sorted
            d.layout.data.inc = [90.0, 0.0, 90.0]
            d.layout.data.azi = [90.0, 0.0, -90.0]
            EegFun.polar_to_cartesian_xy!(d.layout)
        end
        prep_s = EegFun.prepare_stats(d_sorted; design = :paired)
        res_s = EegFun.analytic_test(prep_s)

        hm_pa = EegFun.plot_stat_heatmap(res_s; sort_channels = :posterior_anterior, display_plot = false)
        @test hm_pa.axes[1].yticks[][2] == ["Ch3", "Ch2", "Ch1"]

        hm_ap = EegFun.plot_stat_heatmap(res_s; sort_channels = :anterior_posterior, display_plot = false)
        @test hm_ap.axes[1].yticks[][2] == ["Ch1", "Ch2", "Ch3"]

        hm_vec = EegFun.plot_stat_heatmap(res_s; sort_channels = [:Ch2, :Ch3], display_plot = false)
        @test hm_vec.axes[1].yticks[][2] == ["Ch2", "Ch3"]

        @test_throws EegFun.EegFunError EegFun.plot_stat_heatmap(res_s; sort_channels = :bogus, display_plot = false)
        @test_throws EegFun.EegFunError EegFun.plot_stat_heatmap(res_s; sort_channels = [:NoSuchCh], display_plot = false)

        # Caller Axis styling preserved in plot_stat_heatmap!
        fig = Figure()
        ax = Axis(
            fig[1, 1];
            title = "Panel D",
            titlesize = 16.5,
            titlefont = :bold,
            xlabel = "",
            ylabel = "",
            xlabelsize = 18.5,
            ylabelsize = 17.5,
            xticklabelsize = 17.0,
            yticklabelsize = 15.5,
            yticks = ([1, 3], ["Post", "Ant"]),
            limits = ((-0.1, 0.5), nothing),
            ygridvisible = true,
        )
        EegFun.plot_stat_heatmap!(nothing, ax, res_s; sort_channels = :posterior_anterior, colorbar_plot = false)
        @test ax.title[] == "Panel D"
        @test ax.titlesize[] == 16.5
        @test ax.xlabel[] == ""
        @test ax.ylabel[] == ""
        @test ax.xlabelsize[] == 18.5
        @test ax.ylabelsize[] == 17.5
        @test ax.xticklabelsize[] == 17.0
        @test ax.yticklabelsize[] == 15.5
        @test ax.yticks[] == ([1, 3], ["Post", "Ant"])
        @test ax.ygridvisible[] == true
        @test ax.limits[][1] == (-0.1, 0.5)
    end
end
