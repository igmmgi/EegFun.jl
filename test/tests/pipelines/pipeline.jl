# Tests for configurable preprocessing pipeline execution, repair tracking, and templates.

using Test
using EegFun
using DataFrames
using Random
using Statistics

function _write_short_bdf_pipe(src_bdf::String, dst_bdf::String, n_records::Int)
    hdr = EegFun.read_raw_data(src_bdf; header_only = true)
    n_chan = length(hdr.channel_labels)
    sr = Int(hdr.sample_rate[1])
    total_bytes = 256 * (n_chan + 1) + n_records * n_chan * sr * 3
    buf = open(io -> read(io, total_bytes), src_bdf, "r")
    buf[237:244] .= codeunits(rpad(string(n_records), 8))
    mkpath(dirname(dst_bdf))
    write(dst_bdf, buf)
    return dst_bdf
end

@testset "Pipeline Utilities" begin
    @testset "section formatting" begin
        s = EegFun.section("Test Section")
        @test contains(s, "Test Section")
        @test contains(s, "-")

        sub = EegFun.subsection("Sub Test")
        @test contains(sub, "Sub Test")

        subsub = EegFun.subsubsection("Sub Sub")
        @test contains(subsub, "Sub Sub")
        @test startswith(subsub, "\n# ")
    end

    @testset "_center_title" begin
        title = EegFun._center_title("Hello", 40)
        @test length(title) == 40
        @test contains(title, "Hello")
    end

    @testset "_flag_symbol" begin
        s = EegFun._flag_symbol("is_extreme_value", 200)
        @test s == :is_extreme_value_200

        s2 = EegFun._flag_symbol("is_artifact_value", 100.0)
        @test s2 == Symbol("is_artifact_value_100.0")
    end

    @testset "check_files_exist" begin
        dir = mktempdir()
        f1 = joinpath(dir, "file1.txt")
        f2 = joinpath(dir, "file2.txt")
        write(f1, "test")
        write(f2, "test")

        @test EegFun.check_files_exist([f1, f2]) == true
        @test EegFun.check_files_exist([f1, "/nonexistent/file.txt"]) == false
        @test EegFun.check_files_exist(String[]) == true
    end

    @testset "ContinuousRepairInfo" begin
        info = EegFun.create_continuous_repair_info(:neighbor_interpolation; name = "test_repair")

        @test info isa EegFun.ContinuousRepairInfo
        @test info.name == "test_repair"
        @test info.method == :neighbor_interpolation
        @test isempty(info.repaired)
        @test isempty(info.skipped)

        io = IOBuffer()
        show(io, info)
        output = String(take!(io))
        @test contains(output, "ContinuousRepairInfo")
        @test contains(output, "test_repair")
    end

    @testset "ArtifactInfo" begin
        info = EegFun.ArtifactInfo()

        @test info isa EegFun.ArtifactInfo
        @test isempty(info.continuous_repairs)
        @test isempty(info.epoch_rejections)
        @test isnothing(info.ica_components)

        io = IOBuffer()
        show(io, info)
        output = String(take!(io))
        @test contains(output, "ArtifactInfo")
    end

    @testset "ChannelRepairInfo" begin
        info = EegFun.ChannelRepairInfo()

        @test isnothing(info.continuous)
        @test isempty(info.epochs)

        io = IOBuffer()
        show(io, info)
        output = String(take!(io))
        @test contains(output, "ChannelRepairInfo")
    end

    @testset "Continuous channel repair" begin
        c_dat = EegFun._create_test_continuous_data(n = 200, fs = 256, n_channels = 4, seed = 1)
        c_dat.layout.data.x3 = [0.0, 0.1, 0.0, -0.1]
        c_dat.layout.data.y3 = [0.1, 0.0, -0.1, 0.0]
        c_dat.layout.data.z3 = [0.0, 0.0, 0.0, 0.0]
        EegFun.get_neighbors_xyz!(c_dat.layout, 0.5)

        rep_info = EegFun.create_continuous_repair_info(:neighbor_interpolation)
        EegFun.channel_repairable!(rep_info, [:Ch2], c_dat.layout)
        @test rep_info.repaired == [:Ch2]
        @test isempty(rep_info.skipped)

        rep_info2 = EegFun.create_continuous_repair_info(:neighbor_interpolation)
        rep_res = EegFun.channel_repairable(rep_info2, [:Ch2], c_dat.layout)
        @test isempty(rep_info2.repaired)
        @test rep_res.repaired == [:Ch2]

        rep_empty = EegFun.create_continuous_repair_info(:neighbor_interpolation)
        EegFun.channel_repairable!(rep_empty, Symbol[], c_dat.layout)
        @test isempty(rep_empty.repaired)
        @test isempty(rep_empty.skipped)

        c_dat_copy = copy(c_dat)
        EegFun.repair_channels!(c_dat, rep_info; method = :neighbor_interpolation)
        @test c_dat.data.Ch2 != c_dat_copy.data.Ch2
        @test c_dat.data.Ch1 == c_dat_copy.data.Ch1

        c_dat_sph = copy(c_dat_copy)
        rep_info_sph = EegFun.create_continuous_repair_info(:spherical_spline)
        EegFun.channel_repairable!(rep_info_sph, [:Ch2], c_dat.layout)
        EegFun.repair_channels!(c_dat_sph, rep_info_sph; method = :spherical_spline)
        @test c_dat_sph.data.Ch2 != c_dat_copy.data.Ch2

        # Spherical spline repairs channels even with no neighbors in layout (e.g., perimeter/mastoid channels)
        lay_no_nb = copy(c_dat_copy.layout)
        lay_no_nb.neighbors = Dict{Symbol,EegFun.Neighbors}()
        rep_nb_iso = EegFun.create_continuous_repair_info(:neighbor_interpolation)
        EegFun.channel_repairable!(rep_nb_iso, [:Ch2], lay_no_nb)
        @test isempty(rep_nb_iso.repaired)
        @test rep_nb_iso.skipped == [:Ch2]

        rep_sph_iso = EegFun.create_continuous_repair_info(:spherical_spline)
        EegFun.channel_repairable!(rep_sph_iso, [:Ch2, :MissingCh], lay_no_nb)
        @test rep_sph_iso.repaired == [:Ch2]
        @test rep_sph_iso.skipped == [:MissingCh]

        # Spherical spline skips all channels if no clean channels remain
        rep_sph_all = EegFun.create_continuous_repair_info(:spherical_spline)
        EegFun.channel_repairable!(rep_sph_all, [:Ch1, :Ch2, :Ch3, :Ch4], lay_no_nb)
        @test isempty(rep_sph_all.repaired)
        @test sort(rep_sph_all.skipped) == [:Ch1, :Ch2, :Ch3, :Ch4]

        @test_throws EegFun.EegFunError EegFun.repair_channels!(c_dat, rep_info; method = :invalid_method)

        summ_df = EegFun.summarize_electrode_repairs([rep_info])
        @test summ_df isa DataFrame
        @test :electrode in propertynames(summ_df)
        @test :n_participants in propertynames(summ_df)
        @test :Ch2 in summ_df.electrode
    end

    @testset "compare_rejections" begin
        ep_dat1, _ = EegFun._create_test_epoch_data_with_artifacts(n_channels = 3, fs = 256, n_timepoints = 200, n_epochs = 5)
        ep_dat2 = copy(ep_dat1)
        rej1 = [EegFun.detect_bad_epochs_automatic(ep_dat1, abs_criterion = 50.0)]
        rej2 = [EegFun.detect_bad_epochs_automatic(ep_dat2, abs_criterion = 100.0)]

        comp_df = EegFun.compare_rejections(rej1, rej2)
        @test comp_df isa DataFrame
        @test nrow(comp_df) == 1
        @test :condition in propertynames(comp_df)
        @test :pct_final_kept in propertynames(comp_df)
    end

    @testset "generate_pipeline_template" begin
        dir = mktempdir()
        output_file = joinpath(dir, "test_pipeline.jl")

        result = EegFun.generate_pipeline_template(
            output_file,
            "test_preprocess";
            options = EegFun.PipelineTemplateOptions(num_steps = 2, subsections_per_step = 1),
        )

        @test isfile(result)
        content = read(result, String)
        @test contains(content, "test_preprocess")
        @test contains(content, "using EegFun")
        @test contains(content, "Step 1")
        @test contains(content, "Step 2")
    end

    @testset "preprocess - missing config" begin
        @test_throws Exception EegFun.preprocess("/nonexistent/config.toml")
    end

    @testset "preprocess - end-to-end" begin
        test_file = EegFun.example_path("data/bdf/example1.bdf")

        @test isfile(test_file)
        mktempdir() do temp_dir
            raw_dir = joinpath(temp_dir, "raw")
            _write_short_bdf_pipe(test_file, joinpath(raw_dir, "example1.bdf"), 65)

            epoch_file = joinpath(temp_dir, "epochs.toml")
            write(
                epoch_file,
                """
  [epochs]
  [[epochs.conditions]]
  name = "Test Condition"
  trigger_sequences = [1]
  """,
            )

            pipeline_file = joinpath(temp_dir, "pipeline.toml")
            bdf_dir = replace(raw_dir, '\\' => '/')
            write(
                pipeline_file,
                """
[files.input]
directory = "$bdf_dir"
raw_data_files = "example1\\\\.bdf"
layout_file = "biosemi72.csv"
epoch_condition_file = "epochs.toml"

[files.output]
directory = "output"
save_continuous_data_raw = false
save_continuous_data_corrected = false

[preprocess]
epoch_start = -0.1
epoch_end = 0.5

[preprocess.resample]
apply = true
target_rate = 128

[preprocess.ica]
percentage_of_data = 20.0
""",
            )

            redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.preprocess(pipeline_file; base_dir = temp_dir)
            end

            out_dir = joinpath(temp_dir, "output")
            @test isdir(out_dir)
            @test isfile(joinpath(out_dir, "example1_epochs.jld2"))
            @test isfile(joinpath(out_dir, "example1_erps.jld2"))
            @test isfile(joinpath(out_dir, "example1_artifact_info.jld2"))
            @test isfile(joinpath(out_dir, "pipeline_report.html"))
            @test isfile(joinpath(out_dir, "pipeline_qc_summary.csv"))
        end
    end

    @testset "preprocess - dry_run" begin
        test_file = EegFun.example_path("data/bdf/example1.bdf")

        @test isfile(test_file)
        mktempdir() do temp_dir
            epoch_file = joinpath(temp_dir, "epochs.toml")
            write(
                epoch_file,
                """
  [epochs]
  [[epochs.conditions]]
  name = "Test Condition"
  trigger_sequences = [1]
  """,
            )

            pipeline_file = joinpath(temp_dir, "pipeline.toml")
            bdf_dir = replace(EegFun.example_path("data/bdf"), '\\' => '/')
            write(
                pipeline_file,
                """
[files.input]
directory = "$bdf_dir"
raw_data_files = "example1\\\\.bdf"
layout_file = "biosemi72.csv"
epoch_condition_file = "epochs.toml"

[files.output]
directory = "output"

[preprocess]
epoch_start = -0.1
epoch_end = 0.5

[preprocess.ica]
percentage_of_data = 20.0
""",
            )

            result = redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.preprocess(pipeline_file; base_dir = temp_dir, dry_run = true)
            end

            @test isnothing(result)
            # dry_run must not touch the disk: no output directory, config copy or data files
            @test !isdir(joinpath(temp_dir, "output"))
        end
    end

    @testset "preprocess - skip_existing" begin
        test_file = EegFun.example_path("data/bdf/example1.bdf")

        @test isfile(test_file)
        mktempdir() do temp_dir
            raw_dir = joinpath(temp_dir, "raw")
            _write_short_bdf_pipe(test_file, joinpath(raw_dir, "example1.bdf"), 65)

            epoch_file = joinpath(temp_dir, "epochs.toml")
            write(
                epoch_file,
                """
  [epochs]
  [[epochs.conditions]]
  name = "Test Condition"
  trigger_sequences = [1]
  """,
            )

            pipeline_file = joinpath(temp_dir, "pipeline.toml")
            bdf_dir = replace(raw_dir, '\\' => '/')
            write(
                pipeline_file,
                """
[files.input]
directory = "$bdf_dir"
raw_data_files = "example1\\\\.bdf"
layout_file = "biosemi72.csv"
epoch_condition_file = "epochs.toml"

[files.output]
directory = "output"
save_continuous_data_raw = false
save_continuous_data_corrected = false

[preprocess]
epoch_start = -0.1
epoch_end = 0.5

[preprocess.resample]
apply = true
target_rate = 128

[preprocess.ica]
apply = false
""",
            )

            redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.preprocess(pipeline_file; base_dir = temp_dir, report = false)
            end

            out_dir = joinpath(temp_dir, "output")
            final_file = joinpath(out_dir, "example1_epochs.jld2")
            report_file = joinpath(out_dir, "pipeline_report.html")
            @test isfile(final_file)
            @test !isfile(report_file)

            mtime_before = mtime(final_file)

            # Small sleep to ensure mtime would differ if file were rewritten
            sleep(0.15)

            # Re-running with skip_existing = true and default save_report = true generates the missing report
            redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.preprocess(pipeline_file; base_dir = temp_dir, skip_existing = true)
            end

            @test mtime(final_file) == mtime_before
            @test isfile(report_file)

            # Re-running again once the report exists skips regenerating it
            report_mtime = mtime(report_file)
            sleep(0.15)
            redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.preprocess(pipeline_file; base_dir = temp_dir, skip_existing = true)
            end
            @test mtime(report_file) == report_mtime
        end
    end

    @testset "ICA summary, pipeline template, and interactive helpers" begin
        # 1. summarize_ica_components counts unique ICA components across categories + manual
        art_overlap = EegFun.ArtifactComponents(
            Dict(:vEOG => [1, 2], :hEOG => [2, 3]),
            [2, 4],     # ecg overlaps component 2
            [3],        # line_noise overlaps component 3
            [1],        # channel_noise overlaps component 1
            [4, 5],     # manual overlaps 4 and adds 5
        )
        per_file_df, avg_df = EegFun.summarize_ica_components([art_overlap])
        @test nrow(per_file_df) == 1
        @test per_file_df.total_components[1] == 5 # unique([1, 2, 3, 4, 5]) == 5
        @test avg_df[avg_df.component_type .== "total", :avg_per_participant][1] == 5.0

        # 2. generate_pipeline_template compiles & executes dry_run inside a fresh zero-export Module
        mktempdir() do temp_dir
            tpl_file = joinpath(temp_dir, "generated_pipe.jl")
            EegFun.generate_pipeline_template(tpl_file, "custom_zero_export_pipe")
            tpl_src = read(tpl_file, String)
            @test !contains(tpl_src, "default.toml")
            @test contains(tpl_src, "EegFun.read_config")

            # Load into an isolated anonymous module (verifies zero reliance on unexported EegFun names!)
            isolated_mod = Module(:IsolatedZeroExportPipeline)
            Base.include(isolated_mod, tpl_file)
            @test Base.invokelatest(isdefined, isolated_mod, :custom_zero_export_pipe)

            raw_dir = joinpath(temp_dir, "raw")
            _write_short_bdf_pipe(EegFun.example_path("data/bdf/example1.bdf"), joinpath(raw_dir, "example1.bdf"), 65)
            bdf_dir = replace(raw_dir, '\\' => '/')
            epoch_file = joinpath(temp_dir, "epochs.toml")
            write(epoch_file, "[epochs]\n[[epochs.conditions]]\nname = \"Cond1\"\ntrigger_sequences = [1]\n")
            cfg_file = joinpath(temp_dir, "cfg.toml")
            write(
                cfg_file,
                """
[files.input]
directory = "$bdf_dir"
raw_data_files = "example1\\\\.bdf"
layout_file = "biosemi72.csv"
epoch_condition_file = "epochs.toml"

[files.output]
directory = "out_tpl"

[preprocess.resample]
apply = true
target_rate = 128

[preprocess.ica]
apply = false
""",
            )
            cd(temp_dir) do
                redirect_stdio(stdout = devnull, stderr = devnull) do
                    Base.invokelatest() do
                        pipe_fn = getfield(isolated_mod, :custom_zero_export_pipe)
                        pipe_fn(cfg_file; base_dir = temp_dir)
                    end
                end
            end
            @test isfile(joinpath(temp_dir, "out_tpl", "config.toml"))
            @test isfile(joinpath(temp_dir, "out_tpl", "neighbors.toml"))
        end

        # 3. _wait_interactive_figure does not throw MethodError on Makie.Figure / Makie.Scene when headless
        fig_headless = EegFun.Makie.Figure()
        @test isnothing(EegFun._wait_interactive_figure(fig_headless, nothing))

        # 4. _to_rejection_info converts EpochRejectionState vector cleanly to EpochRejectionInfo vector
        ep_sample = EegFun._create_test_epoch_data(n = 30, n_epochs = 3, n_channels = 2)
        state = EegFun.detect_bad_epochs_interactive(ep_sample; display_plot = false)
        state.rejected[2] = true
        infos = EegFun._to_rejection_info([state])
        @test length(infos) == 1 && infos[1] isa EegFun.EpochRejectionInfo
        @test unique([r.epoch for r in infos[1].rejected]) == [2]

        # 5. _ica_reference_rank_deficit accounts for layout reference electrodes without penalizing external references
        c_ref = EegFun._create_test_continuous_data(n = 600, fs = 250, n_channels = 4, seed = 11)
        c_ref.data.ExtRef = randn(600)
        @test EegFun._ica_reference_rank_deficit(c_ref, :none) == 0
        @test EegFun._ica_reference_rank_deficit(c_ref, :avg) == 1
        @test EegFun._ica_reference_rank_deficit(c_ref, :Ch1) == 1
        @test EegFun._ica_reference_rank_deficit(c_ref, [:Ch1, :Ch2]) == 1
        @test EegFun._ica_reference_rank_deficit(c_ref, :ExtRef) == 0
        @test EegFun._ica_reference_rank_deficit(c_ref, [:Ch1, :ExtRef]) == 0

        # _pipeline_ica! succeeds on layout-referenced data (rank = n_channels - 1)
        EegFun.rereference!(c_ref, :Ch1)
        c_ref.data.vEOG = randn(600)
        c_ref.data.hEOG = randn(600)
        c_ref.data.is_vEOG = falses(600)
        c_ref.data.is_hEOG = falses(600)
        mktempdir() do ica_dir
            cfg_path = joinpath(ica_dir, "ref_ica.toml")
            write(
                cfg_path,
                """
[files.output]
save_ica_data = true

[preprocess]
reference_channel = "Ch1"

[preprocess.ica]
apply = true
""",
            )
            cfg_dict = EegFun.read_config(cfg_path)
            pipeline_cfg = EegFun.PipelineConfig(cfg_dict)
            ext_col = EegFun._flag_symbol("is_extreme_value", pipeline_cfg.preprocess.eeg.extreme_value_abs_criterion)
            EegFun.is_extreme_value!(c_ref, pipeline_cfg.preprocess.eeg.extreme_value_abs_criterion; channel_out = ext_col)
            comp_art = EegFun._pipeline_ica!(c_ref, pipeline_cfg.preprocess, nothing, ica_dir, "subj1.bdf", pipeline_cfg.files)
            @test comp_art isa EegFun.ArtifactComponents
            ica_saved = EegFun.read_data(joinpath(ica_dir, "subj1_ica.jld2"))
            @test size(ica_saved.unmixing, 1) == 3
        end

        # 6. _pipeline_ica! excludes temporarily repaired channels from ICA and re-interpolates them after ICA
        n_ch_rep = 14
        c_rep = EegFun._create_test_continuous_data(n = 2000, fs = 250, n_channels = n_ch_rep, seed = 23)
        # Distribute 14 channels on the upper hemisphere via inc/azi so spherical spline interpolation is well-conditioned
        c_rep.layout.data.inc = [isodd(i) ? 35.0 : 65.0 for i = 1:n_ch_rep]
        c_rep.layout.data.azi = collect(range(-180.0, 180.0; length = n_ch_rep + 1)[1:n_ch_rep])
        EegFun.polar_to_cartesian_xy!(c_rep.layout)
        EegFun.polar_to_cartesian_xyz!(c_rep.layout)
        # Inject a super-Gaussian blink train across frontal good channels so Infomax reliably isolates it into a single IC
        blink = zeros(2000)
        for center = 120:180:1900
            blink .+= 80.0 .* exp.(-0.5 .* (((1:2000) .- center) ./ 8.0) .^ 2)
        end
        c_rep.data.Ch1 .+= 1.2 .* blink
        c_rep.data.Ch3 .+= 0.9 .* blink
        c_rep.data.Ch4 .-= 0.6 .* blink
        c_rep.data.vEOG = copy(blink)
        c_rep.data.hEOG = randn(2000) .* 0.1
        c_rep.data.is_vEOG = falses(2000)
        c_rep.data.is_hEOG = falses(2000)

        rep_info_ica = EegFun.create_continuous_repair_info(:spherical_spline)
        orig_cols = names(c_rep.data)
        orig_layout_labels = copy(c_rep.layout.data.label)
        EegFun.channel_repairable!(rep_info_ica, [:Ch2], c_rep.layout)
        EegFun.repair_channels!(c_rep, rep_info_ica; method = :spherical_spline)
        EegFun.rereference!(c_rep, :avg)
        ch2_before_ica = copy(c_rep.data.Ch2)

        mktempdir() do ica_dir
            cfg_path = joinpath(ica_dir, "reinterp_ica.toml")
            write(
                cfg_path,
                """
[files.output]
save_ica_data = true

[preprocess]
reference_channel = "avg"

[preprocess.ica]
apply = true
""",
            )
            cfg_dict = EegFun.read_config(cfg_path)
            pipeline_cfg = EegFun.PipelineConfig(cfg_dict)
            ext_col = EegFun._flag_symbol("is_extreme_value", pipeline_cfg.preprocess.eeg.extreme_value_abs_criterion)
            EegFun.is_extreme_value!(c_rep, pipeline_cfg.preprocess.eeg.extreme_value_abs_criterion; channel_out = ext_col)
            comp_art = EegFun._pipeline_ica!(c_rep, pipeline_cfg.preprocess, rep_info_ica, ica_dir, "subj_rep.bdf", pipeline_cfg.files)

            ica_saved = EegFun.read_data(joinpath(ica_dir, "subj_rep_ica.jld2"))
            @test :Ch2 ∉ ica_saved.layout.data.label
            @test length(ica_saved.layout.data.label) == n_ch_rep - 1
            @test size(ica_saved.mixing, 1) == n_ch_rep - 1
            @test size(ica_saved.unmixing, 1) == n_ch_rep - 2
            @test !isempty(EegFun.get_all_ica_components(comp_art))
            @test maximum(abs, c_rep.data.Ch2 .- ch2_before_ica) > 1.0

            # Full channel set and exact column/layout ordering are preserved on the continuous dataset
            @test c_rep.layout.data.label == orig_layout_labels
            @test names(c_rep.data)[1:length(orig_cols)] == orig_cols

            # Re-interpolated Ch2 must exactly match spherical spline interpolation from the ICA-cleaned good channels
            c_check = EegFun.repair_channels(c_rep, [:Ch2]; method = :spherical_spline)
            @test isapprox(c_rep.data.Ch2, c_check.data.Ch2; atol = 1e-10)

            # Balanced full-cap average reference is preserved after ICA removal + post-ICA re-interpolation
            all_mat = Matrix(c_rep.data[:, EegFun.channel_labels(c_rep)])
            @test maximum(abs, mean(all_mat; dims = 2)) < 1e-10
        end

        # 7. _pipeline_ica! supports algorithm = :picard_extended and training-only sample_rate downsampling
        c_pic = EegFun._create_test_continuous_data(n = 4096, fs = 512, n_channels = 6, seed = 29)
        EegFun.rereference!(c_pic, :avg)
        c_pic.data.vEOG = randn(MersenneTwister(29), 4096)
        c_pic.data.hEOG = randn(MersenneTwister(30), 4096)
        c_pic.data.is_vEOG = falses(4096)
        c_pic.data.is_hEOG = falses(4096)
        mktempdir() do pic_dir
            cfg_path = joinpath(pic_dir, "picard_sr.toml")
            write(
                cfg_path,
                """
[files.output]
save_ica_data = true

[preprocess]
reference_channel = "avg"

[preprocess.ica]
apply = true
algorithm = "picard_extended"
sample_rate = 128
""",
            )
            p_cfg = EegFun.PipelineConfig(EegFun.read_config(cfg_path))
            @test p_cfg.preprocess.ica.algorithm == :picard_extended
            @test p_cfg.preprocess.ica.sample_rate == 128
            ext_col = EegFun._flag_symbol("is_extreme_value", p_cfg.preprocess.eeg.extreme_value_abs_criterion)
            EegFun.is_extreme_value!(c_pic, p_cfg.preprocess.eeg.extreme_value_abs_criterion; channel_out = ext_col)
            EegFun._pipeline_ica!(c_pic, p_cfg.preprocess, nothing, pic_dir, "subj_pic.bdf", p_cfg.files)

            # Native continuous sample rate and sample count are untouched after ICA training on 128 Hz copy
            @test c_pic.sample_rate == 512
            @test nrow(c_pic.data) == 4096
            ica_pic = EegFun.read_data(joinpath(pic_dir, "subj_pic_ica.jld2"))
            @test size(ica_pic.unmixing) == (5, 6)
        end
    end

    @testset "preprocess - dynamic epoch_conditions kwarg" begin
        test_file = EegFun.example_path("data/bdf/example1.bdf")
        mktempdir() do temp_dir
            raw_dir = joinpath(temp_dir, "raw")
            _write_short_bdf_pipe(test_file, joinpath(raw_dir, "pt_1.bdf"), 20)
            _write_short_bdf_pipe(test_file, joinpath(raw_dir, "pt_2.bdf"), 20)

            toml_even = joinpath(temp_dir, "epochs_even.toml")
            write(toml_even, "[epochs]\n[[epochs.conditions]]\nname = \"EvenCond\"\ntrigger_sequences = [2]\n")
            toml_odd = joinpath(temp_dir, "epochs_odd.toml")
            write(toml_odd, "[epochs]\n[[epochs.conditions]]\nname = \"OddCond\"\ntrigger_sequences = [1]\n")

            pipeline_file = joinpath(temp_dir, "pipeline.toml")
            bdf_dir = replace(raw_dir, '\\' => '/')
            write(
                pipeline_file,
                """
[files.input]
directory = "$bdf_dir"
layout_file = "biosemi72.csv"

[files.output]
directory = "output"
""",
            )

            # 1. Static Vector{EpochCondition} override (no epoch_condition_file in TOML)
            static_conds = [EegFun.EpochCondition(name = "C1", trigger_sequences = [1])]
            @test_nowarn redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.validate_config(pipeline_file; base_dir = temp_dir, epoch_conditions = static_conds)
            end

            # 2. 1-arg participant::Int callback returning Vector{EpochCondition}
            seen_ids = Int[]
            per_pid_fn(pid) = (push!(seen_ids, pid); [EegFun.EpochCondition(name = "P$(pid)", trigger_sequences = [iseven(pid) ? 2 : 1])])
            @test_nowarn redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.validate_config(pipeline_file; base_dir = temp_dir, epoch_conditions = per_pid_fn)
            end
            @test sort(seen_ids) == [1, 2]

            # 3. 2-arg (participant, file) callback returning relative TOML path
            seen_files = String[]
            per_file_fn(pid, f) = (push!(seen_files, basename(f)); iseven(pid) ? "epochs_even.toml" : "epochs_odd.toml")
            @test_nowarn redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.validate_config(pipeline_file; base_dir = temp_dir, epoch_conditions = per_file_fn)
            end
            @test sort(seen_files) == ["pt_1.bdf", "pt_2.bdf"]

            # 4. 1-arg typed file::String callback
            file_only_fn(f::String) = [EegFun.EpochCondition(name = basename(f), trigger_sequences = [1])]
            @test_nowarn redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.validate_config(pipeline_file; base_dir = temp_dir, epoch_conditions = file_only_fn)
            end

            # 5. Missing both epoch_condition_file and epoch_conditions -> error
            @test_throws Exception redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.validate_config(pipeline_file; base_dir = temp_dir)
            end

            # 6. Invalid callback return type -> error
            @test_throws Exception redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.validate_config(pipeline_file; base_dir = temp_dir, epoch_conditions = _ -> 42)
            end
        end
    end

    for f in filter(f -> startswith(f, "preprocess_log_") && endswith(f, ".txt"), readdir())
        rm(f, force = true)
    end

end # @testset "Pipeline Utilities"
