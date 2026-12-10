# Headless generator for README.md showcase images.
#
# Usage:
#   julia --project=docs scripts/generate_readme_images.jl                  # all images
#   julia --project=docs scripts/generate_readme_images.jl data_browser tf  # selected images

using CairoMakie
using CairoMakie.Colors: RGB, N0f8, red, green, blue
using EegFun
using Printf
using Random

CairoMakie.activate!(; px_per_unit = 1.25)

const IMAGES_DIR = normpath(joinpath(@__DIR__, "..", "images", "readme"))
mkpath(IMAGES_DIR)

# ---------------------------------------------------------------------------
# Helpers: saving, widget lookup, and floating card compositing
# ---------------------------------------------------------------------------

function save_showcase(filename::String, fig::Figure; size::Union{Nothing,Tuple{Int,Int}} = nothing, px_per_unit::Real = 1.25)
    !isnothing(size) && resize!(fig, size...)
    filepath = joinpath(IMAGES_DIR, filename)
    CairoMakie.save(filepath, fig; px_per_unit = px_per_unit)
    kb = round(filesize(filepath) / 1024; digits = 1)
    println("  saved $(filename) ($(kb) KB)")
    return filepath
end

function _to_rgb(img::AbstractMatrix)
    return RGB{Float64}[RGB{Float64}(red(p), green(p), blue(p)) for p in img]
end

function save_showcase_image(filename::String, img::AbstractMatrix)
    filepath = joinpath(IMAGES_DIR, filename)
    out = RGB{N0f8}[RGB{N0f8}(clamp(red(p), 0, 1), clamp(green(p), 0, 1), clamp(blue(p), 0, 1)) for p in img]
    CairoMakie.FileIO.save(filepath, out)
    kb = round(filesize(filepath) / 1024; digits = 1)
    println("  saved $(filename) ($(kb) KB)")
    return filepath
end

_widgets(fig::Figure, ::Type{T}) where {T} = T[c for c in fig.content if c isa T]

function _set_toggle!(fig::Figure, tog::Toggle, val::Bool)
    tog.active[] = val
    tick_obs = events(fig).tick
    cur = tick_obs[]
    dur = Float64(tog.toggleduration[]) + 0.1
    tick_obs[] = Makie.Tick(cur.state, cur.count + 1, cur.time + dur, dur)
    return tog
end

"""
Composite `card_img` on top of `base_img` with a subtle drop shadow and crisp border.
`x_frac` and `y_frac` specify the top-left corner as fractions of `(width, height)`.
"""
function composite_card!(
    base_img::Matrix{RGB{Float64}},
    card_img::AbstractMatrix;
    x_frac::Float64,
    y_frac::Float64,
    border_px::Int = 2,
    shadow_px::Int = 12,
    shadow_offset::Tuple{Int,Int} = (4, 6),
    shadow_strength::Float64 = 0.28,
)
    bh, bw = size(base_img)
    ch, cw = size(card_img)

    c0 = clamp(round(Int, x_frac * bw) + 1, 1, max(1, bw - cw + 1))
    r0 = clamp(round(Int, y_frac * bh) + 1, 1, max(1, bh - ch + 1))
    r1 = min(bh, r0 + ch - 1)
    c1 = min(bw, c0 + cw - 1)

    # Soft drop shadow behind card
    dx, dy = shadow_offset
    sr0 = max(1, r0 + dy - shadow_px)
    sr1 = min(bh, r1 + dy + shadow_px)
    sc0 = max(1, c0 + dx - shadow_px)
    sc1 = min(bw, c1 + dx + shadow_px)

    @inbounds for r = sr0:sr1, c = sc0:sc1
        dr = max(0, (r0 + dy) - r, r - (r1 + dy))
        dc = max(0, (c0 + dx) - c, c - (c1 + dx))
        dist = hypot(dr, dc)
        if dist < shadow_px
            t = 1.0 - dist / shadow_px
            alpha = shadow_strength * t * t
            px = base_img[r, c]
            scale = 1.0 - alpha
            base_img[r, c] = RGB{Float64}(px.r * scale, px.g * scale, px.b * scale)
        end
    end

    # Card pixels
    @inbounds for dr = 0:(r1-r0), dc = 0:(c1-c0)
        p = card_img[dr+1, dc+1]
        base_img[r0+dr, c0+dc] = RGB{Float64}(red(p), green(p), blue(p))
    end

    # Crisp thin border
    border_col = RGB{Float64}(0.72, 0.72, 0.76)
    @inbounds for b = 0:(border_px-1)
        for c = c0:c1
            r0 + b <= r1 && (base_img[r0+b, c] = border_col)
            r1 - b >= r0 && (base_img[r1-b, c] = border_col)
        end
        for r = r0:r1
            c0 + b <= c1 && (base_img[r, c0+b] = border_col)
            c1 - b >= c0 && (base_img[r, c1-b] = border_col)
        end
    end

    return base_img
end

function _make_context_menu_fig(labels::Vector{String}; width::Int = 230)
    h = max(125, 42 * length(labels) + 16)
    fig = Figure(size = (width, h), figure_padding = 12, backgroundcolor = :white)
    for (i, lbl) in enumerate(labels)
        Button(fig[i, 1], label = lbl, fontsize = 13, tellwidth = false)
    end
    rowgap!(fig.layout, 8)
    return fig
end

# ---------------------------------------------------------------------------
# Lazy shared data cache
# ---------------------------------------------------------------------------

mutable struct ShowcaseData
    raw_cont::Any
    ica_dat::Any
    ica_res::Any
    ica_artifacts::Any
    epochs::Any
    erps_first::Any
    erps_flat::Any
    grand_avg::Any
    erp_stats::Any
end
ShowcaseData() = ShowcaseData(nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing)

function get_raw_cont!(ctx::ShowcaseData)
    if isnothing(ctx.raw_cont)
        raw = EegFun.read_raw_data(EegFun.example_path("data/bdf/example1.bdf"))
        layout = EegFun.read_layout("biosemi72")
        EegFun.polar_to_cartesian_xy!(layout)
        EegFun.polar_to_cartesian_xyz!(layout)
        ctx.raw_cont = EegFun.create_eegfun_data(raw, layout)
    end
    return ctx.raw_cont
end

function get_ica_bundle!(ctx::ShowcaseData)
    if isnothing(ctx.ica_res)
        dat = copy(get_raw_cont!(ctx))
        EegFun.rereference!(dat, :avg)
        EegFun.highpass_filter!(dat, 1.0)
        EegFun.channel_difference!(
            dat;
            channel_selection1 = EegFun.channels([:Fp1, :Fp2]),
            channel_selection2 = EegFun.channels([:IO1, :IO2]),
            channel_out = :vEOG,
        )
        EegFun.channel_difference!(
            dat;
            channel_selection1 = EegFun.channels([:F9]),
            channel_selection2 = EegFun.channels([:F10]),
            channel_out = :hEOG,
        )
        EegFun.is_extreme_value!(dat, 200)
        ica = EegFun.run_ica(dat; sample_selection = EegFun.samples_not(:is_extreme_value_200))
        artifacts, _ = EegFun.identify_components(dat, ica)
        ctx.ica_dat = dat
        ctx.ica_res = ica
        ctx.ica_artifacts = artifacts
    end
    return (dat = ctx.ica_dat, ica = ctx.ica_res, artifacts = ctx.ica_artifacts)
end

function get_epochs!(ctx::ShowcaseData)
    if isnothing(ctx.epochs)
        dat = copy(get_raw_cont!(ctx))
        EegFun.rereference!(dat, :avg)
        EegFun.highpass_filter!(dat, 0.1)
        conds = [EegFun.EpochCondition(name = "Trigger1", trigger_sequences = [[1]])]
        ep = EegFun.extract_epochs(dat, conds, (-0.5, 2.0))[1]
        EegFun.baseline!(ep, (-0.2, 0.0))
        ctx.epochs = ep
    end
    return ctx.epochs
end

function get_erps!(ctx::ShowcaseData)
    if isnothing(ctx.erps_flat)
        per_part = [EegFun.read_data(EegFun.example_path("data/julia/erps/example$(i)_erps.jld2")) for i = 1:12]
        ctx.erps_first = per_part[1]
        ctx.erps_flat = reduce(vcat, per_part)
        ctx.grand_avg = EegFun.grand_average(ctx.erps_flat)
    end
    return (first = ctx.erps_first, flat = ctx.erps_flat, grand_avg = ctx.grand_avg)
end

# ---------------------------------------------------------------------------
# Individual showcase generators
# ---------------------------------------------------------------------------

function gen_data_browser(ctx::ShowcaseData)
    dat = copy(get_raw_cont!(ctx))
    res = EegFun.plot_databrowser(dat; figure_size = (1320, 760), window_duration = 18.0, default_hp_freq = 0.5, display_plot = false)

    # Enable HP-Filter toggle and set Extreme = 50 uV slider
    toggles = _widgets(res.fig, Toggle)
    # Order: Remove DC (1), Butterfly Plot (2), Trigger (3), HP-Filter (4), LP-Filter (5)
    length(toggles) >= 4 && _set_toggle!(res.fig, toggles[4], true)

    for s in _widgets(res.fig, Slider)
        if first(s.range[]) == 0 && last(s.range[]) == 100
            Makie.set_close_to!(s, 50)
            break
        end
    end

    # Highlight the frontal blink at 5.90–6.10 s just like interactive region selection
    vspan!(res.ax, 5.90, 6.10; color = (:royalblue, 0.22))

    # Build matching topoplot popup on the HP-filtered signal + compact context menu
    dat_hp = copy(dat)
    EegFun.highpass_filter!(dat_hp, 0.5)
    topo_res = EegFun.plot_topography(
        dat_hp;
        interval_selection = EegFun.times(5.90, 6.10),
        plot_title = "5.90 to 6.10 s",
        label_plot = false,
        point_markersize = 6,
        display_plot = false,
    )
    resize!(topo_res.fig, 440, 360)

    menu_fig = _make_context_menu_fig(["Topoplot", "Spectrum", "Get Selected Regions"])

    px = 1.25
    base_img = _to_rgb(Makie.colorbuffer(res.fig; px_per_unit = px))
    topo_img = Makie.colorbuffer(topo_res.fig; px_per_unit = px)
    menu_img = Makie.colorbuffer(menu_fig; px_per_unit = px)

    composite_card!(base_img, topo_img; x_frac = 0.31, y_frac = 0.08)
    composite_card!(base_img, menu_img; x_frac = 0.39, y_frac = 0.62)

    save_showcase_image("data_browser.png", base_img)
end

function gen_ica_activation(ctx::ShowcaseData)
    b = get_ica_bundle!(ctx)
    res = EegFun.plot_ica_component_activation(b.dat, b.ica; additional_channels = :vEOG, display_plot = false)

    # Scroll to a clear vEOG blink window so IC 1 and vEOG peaks align visibly
    veog = abs.(b.dat.data.vEOG)
    sr = b.dat.sample_rate
    start_search = min(length(veog), round(Int, 10.0 * sr))
    peak_idx = start_search - 1 + argmax(@view veog[start_search:end])
    target_sample = max(1, peak_idx - 800)
    for s in _widgets(res.fig, Slider)
        Makie.set_close_to!(s, target_sample)
        break
    end

    save_showcase("ica_components_activation.png", res.fig; size = (1360, 860))
end

function gen_ica_topography(ctx::ShowcaseData)
    b = get_ica_bundle!(ctx)
    res = EegFun.plot_topography(
        b.ica;
        component_selection = EegFun.components(1:12),
        label_plot = false,
        point_plot = true,
        point_markersize = 4,
        display_plot = false,
    )
    # Tighten per-component colorbars so dipole patterns are vivid rather than outlier-dominated
    EegFun._scale_topo_levels!.(res.axes, 0.5)
    save_showcase("ica_components_topography.png", res.fig; size = (1150, 760))
end

function gen_ica_spectrum(ctx::ShowcaseData)
    b = get_ica_bundle!(ctx)
    res = EegFun.plot_ica_component_spectrum(
        b.dat,
        b.ica;
        component_selection = EegFun.components(1:12),
        unit = :dB,
        max_freq = 100.0,
        display_plot = false,
    )
    save_showcase("ica_components_spectrum.png", res.fig; size = (1240, 640))
end

function gen_epochs_grid(ctx::ShowcaseData)
    ep = get_epochs!(ctx)
    sel = EegFun.channels([
        :Fp1,
        :Fpz,
        :Fp2,
        :AF3,
        :AF4,
        :F7,
        :F3,
        :Fz,
        :F4,
        :F8,
        :FC1,
        :FC2,
        :C3,
        :Cz,
        :C4,
        :CP1,
        :CP2,
        :P7,
        :P3,
        :Pz,
        :P4,
        :P8,
        :O1,
        :O2,
    ])
    res =
        EegFun.plot_epochs(ep; channel_selection = sel, layout = :grid, interval_selection = EegFun.times(-0.2, 1.0), display_plot = false)
    resize!(res.fig, 1200, 740)

    # Highlight the frontal blink window (0.72–0.92 s) + composite matching inset topoplot
    t1, t2 = 0.72, 0.92
    for ax in res.axes
        vspan!(ax, t1, t2; color = (:royalblue, 0.20))
    end

    erp_ep = EegFun.average_epochs(ep)
    topo_res = EegFun.plot_topography(
        erp_ep;
        interval_selection = EegFun.times(t1, t2),
        plot_title = "0.72 to 0.92 s",
        label_plot = false,
        point_markersize = 6,
        display_plot = false,
    )
    resize!(topo_res.fig, 400, 340)

    px = 1.25
    base_img = _to_rgb(Makie.colorbuffer(res.fig; px_per_unit = px))
    topo_img = Makie.colorbuffer(topo_res.fig; px_per_unit = px)
    composite_card!(base_img, topo_img; x_frac = 0.33, y_frac = 0.24)
    save_showcase_image("epochs_grid_layout.png", base_img)
end

function gen_erp_topo(ctx::ShowcaseData)
    erps = get_erps!(ctx)
    ga = EegFun.baseline(erps.grand_avg, (-0.2, 0.0))
    res = EegFun.plot_erp(
        ga;
        channel_selection = EegFun.channels_not([:vEOG, :hEOG]),
        layout = :topo,
        layout_kwargs = (topo_plot_width = 0.064, topo_plot_height = 0.064),
        legend = false,
        interval_selection = EegFun.times(-0.2, 1.0),
        display_plot = false,
    )
    Legend(res.fig[1, 1], res.axes[1]; halign = 0.97, valign = 0.96, tellwidth = false, tellheight = false, framevisible = true)
    save_showcase("erp_topo_layout.png", res.fig; size = (1460, 940))
end

function get_erp_stats!(ctx::ShowcaseData)
    if isnothing(ctx.erp_stats)
        Random.seed!(42)
        erps = get_erps!(ctx)
        ga = erps.grand_avg
        cond_ids = [e.condition for e in ga[1:min(2, length(ga))]]
        prepared = EegFun.prepare_stats(
            erps.flat;
            condition_selection = EegFun.conditions(cond_ids),
            baseline_interval = (-0.2, 0.0),
            interval_selection = EegFun.times(-0.2, 1.0),
            analysis_interval = (0.0, 1.0),
        )
        ctx.erp_stats = EegFun.permutation_test(prepared; n_permutations = 500, show_progress = false)
    end
    return ctx.erp_stats
end

function gen_erp_stats(ctx::ShowcaseData)
    stats_res = get_erp_stats!(ctx)
    res = EegFun.plot_erp_stats(
        stats_res;
        channel_selection = EegFun.channels(:Pz),
        plot_erp = true,
        plot_difference = true,
        plot_se = true,
        plot_significance = true,
        display_plot = false,
    )
    save_showcase("erp_stats.png", res.fig; size = (1100, 640))
end

function gen_erp_topo_stats(ctx::ShowcaseData)
    stats_res = get_erp_stats!(ctx)
    res = EegFun.plot_topography_stats(
        stats_res;
        n_topos = 8,
        interval_selection = EegFun.times(0.1, 0.9),
        topo_data = :tvalues,
        highlight_significant = true,
        highlight_color = :white,
        highlight_size = 7,
        point_markersize = 4,
        display_plot = false,
    )
    save_showcase("erp_topography_stats.png", res.fig; size = (1200, 680))
end

function gen_erp_image_topo(ctx::ShowcaseData)
    ep = get_epochs!(ctx)
    res = EegFun.plot_erp_image(
        ep;
        channel_selection = EegFun.channels_not([:vEOG, :hEOG]),
        layout = :topo,
        layout_kwargs = (topo_plot_width = 0.062, topo_plot_height = 0.062),
        colorrange = (-50, 50),
        interval_selection = EegFun.times(-0.2, 1.0),
        display_plot = false,
    )
    save_showcase("erp_image_topo_layout.png", res.fig; size = (1480, 920))
end

function gen_erp_measurement_gui(ctx::ShowcaseData)
    erps = get_erps!(ctx)
    ga = erps.grand_avg
    res = EegFun.plot_erp_measurement_gui(
        ga;
        channel = :Pz,
        analysis_type = "max_peak_amplitude",
        analysis_interval = (0.25, 0.60),
        baseline_interval = (-0.2, 0.0),
        display_plot = false,
    )
    # Enable "Show Result Markers" toggle so peak markers appear on the plot
    for tog in _widgets(res.fig, Toggle)
        _set_toggle!(res.fig, tog, true)
    end
    save_showcase("erp_measurement_gui.png", res.fig; size = (1240, 920))
end

function gen_erp_filter_gui(ctx::ShowcaseData)
    erps = get_erps!(ctx)
    erp1 = erps.first[1]
    res = EegFun.plot_erp_filter_gui(erp1; channel = :PO7, display_plot = false)

    # Order of toggles in plot_erp_filter_gui: Mirror (1), Lowpass (2), Highpass (3)
    toggles = _widgets(res.fig, Toggle)
    length(toggles) >= 2 && _set_toggle!(res.fig, toggles[2], true)
    sliders = _widgets(res.fig, Slider)
    !isempty(sliders) && Makie.set_close_to!(sliders[1], 20.0)

    save_showcase("erp_filter.png", res.fig; size = (1200, 780))
end

function gen_tf(_::ShowcaseData)
    data_cohen = EegFun.read_data(EegFun.example_path("data/julia/tf/tf_test_epochs.jld2"))
    tf_res = EegFun.tf_morlet(data_cohen; frequencies = logrange(2.0, 80.0, length = 160), cycles = (3, 10), filter_edges = false)
    res = EegFun.plot_tf(
        tf_res;
        baseline_interval = (-0.5, -0.2),
        baseline_method = :db,
        xlim = (-0.2, 1.0),
        colorrange = (-3, 3),
        yscale = :log10,
        yticks = [3, 10, 32],
        interpolate = false,
        plot_title = "Time-Frequency Power (Morlet Wavelet)",
        display_plot = false,
    )
    save_showcase("tf.png", res.fig; size = (1100, 640))
end

function gen_triggers(ctx::ShowcaseData)
    dat = get_raw_cont!(ctx)
    res = EegFun.plot_trigger_overview(dat; display_plot = false)
    save_showcase("triggers.png", res.fig; size = (1100, 600))
end

function gen_artifact_detection(ctx::ShowcaseData)
    ep = get_epochs!(ctx)
    rej = EegFun.detect_bad_epochs_automatic(ep)
    res = EegFun.plot_artifact_detection(ep, rej; display_plot = false)

    # Jump to the first rejected artifact epoch if epoch 1 is clean
    for btn in _widgets(res.fig, Button)
        if occursin("Next Artifact", string(btn.label[]))
            btn.clicks[] += 1
            break
        end
    end

    save_showcase("artifact_detection.png", res.fig; size = (1150, 700))
end

function gen_plot_gui(_::ShowcaseData)
    res = EegFun.plot_gui(display_plot = false)
    save_showcase("plot_gui.png", res.fig; size = (720, 660))
end

function gen_decoding(ctx::ShowcaseData)
    Random.seed!(42)
    dat = copy(get_raw_cont!(ctx))
    EegFun.rereference!(dat, :avg)
    EegFun.highpass_filter!(dat, 0.1)
    EegFun.lowpass_filter!(dat, 30.0)
    conds = [
        EegFun.EpochCondition(name = "Cond 1/2", trigger_sequences = [[1], [2]]),
        EegFun.EpochCondition(name = "Cond 5/6", trigger_sequences = [[5], [6]]),
    ]
    epochs = EegFun.extract_epochs(dat, conds, (-0.3, 0.9))
    EegFun.baseline!(epochs, (-0.2, 0.0))
    decoded = EegFun.decode_libsvm(epochs; interval_selection = EegFun.times(-0.2, 0.8), n_iterations = 10, n_folds = 5)
    res = EegFun.plot_decoding(decoded; plot_title = "Time-Resolved MVPA Decoding", display_plot = false)
    save_showcase("decoding.png", res.fig; size = (1000, 620))
end

function gen_rsa_rdm(ctx::ShowcaseData)
    dat = copy(get_raw_cont!(ctx))
    EegFun.rereference!(dat, :avg)
    EegFun.highpass_filter!(dat, 0.1)
    EegFun.lowpass_filter!(dat, 30.0)
    conds = [
        EegFun.EpochCondition(name = "Cond 1", trigger_sequences = [[1]]),
        EegFun.EpochCondition(name = "Cond 2", trigger_sequences = [[2]]),
        EegFun.EpochCondition(name = "Cond 3", trigger_sequences = [[5]]),
        EegFun.EpochCondition(name = "Cond 4", trigger_sequences = [[6]]),
    ]
    epochs = EegFun.extract_epochs(dat, conds, (-0.3, 0.9))
    EegFun.baseline!(epochs, (-0.2, 0.0))
    rsa_res = EegFun.rsa(epochs; interval_selection = EegFun.times(-0.2, 0.8), dissimilarity_measure = :correlation, average_trials = true)
    res = EegFun.plot_rdm_heatmap(
        rsa_res;
        time_point = [0.1, 0.25, 0.4, 0.55],
        plot_title = "Representational Dissimilarity Matrix (RSA)",
        display_plot = false,
    )
    save_showcase("rsa_rdm.png", res.fig; size = (920, 780))
end

# ---------------------------------------------------------------------------
# Registry & CLI runner
# ---------------------------------------------------------------------------

const GENERATORS = [
    "data_browser"              => gen_data_browser,
    "ica_components_activation" => gen_ica_activation,
    "ica_components_topography" => gen_ica_topography,
    "ica_components_spectrum"   => gen_ica_spectrum,
    "epochs_grid_layout"        => gen_epochs_grid,
    "erp_topo_layout"           => gen_erp_topo,
    "erp_stats"                 => gen_erp_stats,
    "erp_topography_stats"      => gen_erp_topo_stats,
    "erp_image_topo_layout"     => gen_erp_image_topo,
    "erp_measurement_gui"       => gen_erp_measurement_gui,
    "erp_filter"                => gen_erp_filter_gui,
    "tf"                        => gen_tf,
    "triggers"                  => gen_triggers,
    "artifact_detection"        => gen_artifact_detection,
    "plot_gui"                  => gen_plot_gui,
    "decoding"                  => gen_decoding,
    "rsa_rdm"                   => gen_rsa_rdm,
]

function main(args::Vector{String} = ARGS)
    selected = isempty(args) ? [k for (k, _) in GENERATORS] : args
    gen_map = Dict(GENERATORS)

    unknown = filter(k -> !haskey(gen_map, k), selected)
    if !isempty(unknown)
        error("Unknown showcase image(s): $(join(unknown, ", ")). Available: $(join([k for (k, _) in GENERATORS], ", "))")
    end

    ctx = ShowcaseData()
    ok, failed = 0, 0
    println("Generating $(length(selected)) README showcase image(s) into $(IMAGES_DIR)...")
    for name in selected
        println("-> $name")
        try
            gen_map[name](ctx)
            ok += 1
        catch e
            @error "Failed to generate $name" exception = (e, catch_backtrace())
            failed += 1
        end
    end
    println("Done: $ok succeeded, $failed failed.")
    failed > 0 && exit(1)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
