# Tests for batch file discovery, participant/condition filtering, and JLD2 serialization.

using Test
using JLD2
using DataFrames
using Logging
using EegFun

@testset "Batch Utils" begin
    test_dir = mktempdir()

    # Save initial global logger state to restore later
    initial_logger = global_logger()

    # Track log files created in current directory for cleanup
    created_log_files = String[]

    @testset "BatchResult struct" begin
        result = EegFun.BatchResult(true, "test_file.jld2", "Success message")

        @test result.success == true
        @test result.filename == "test_file.jld2"
        @test result.message == "Success message"

        @test_throws Exception result.success = false

        result_fail = EegFun.BatchResult(false, "error.jld2", "Error message")
        @test result_fail.success == false
        @test result_fail.filename == "error.jld2"
        @test result_fail.message == "Error message"
    end

    @testset "_find_batch_files" begin
        for participant = 1:5
            erps = [EegFun._create_test_erp_data(participant = participant, condition = 1)]
            file_path = joinpath(test_dir, "$(participant)_erps_unrejected.jld2")
            jldsave(file_path; data = erps)
        end

        for participant = 1:3
            erps = [EegFun._create_test_erp_data(participant = participant, condition = 1)]
            file_path = joinpath(test_dir, "$(participant)_epochs_unrejected.jld2")
            jldsave(file_path; data = erps)
        end

        files = EegFun._find_batch_files("erps_unrejected", test_dir)
        @test length(files) == 5
        @test all(endswith.(files, ".jld2"))
        @test all(contains.(files, "erps_unrejected"))

        files_filtered = EegFun._find_batch_files("erps_unrejected", test_dir, EegFun.participants([1, 3, 5]))
        @test length(files_filtered) == 3
        @test "1_erps_unrejected.jld2" in files_filtered
        @test "3_erps_unrejected.jld2" in files_filtered
        @test "5_erps_unrejected.jld2" in files_filtered

        files_single = EegFun._find_batch_files("erps_unrejected", test_dir, EegFun.participants(2))
        @test length(files_single) == 1
        @test "2_erps_unrejected.jld2" in files_single

        @test EegFun._find_batch_files("erps_unrejected", test_dir, [1, 3, 5]) == files_filtered
        @test EegFun._find_batch_files("erps_unrejected", test_dir, 2) == files_single

        files_all = EegFun._find_batch_files("erps_unrejected", test_dir, nothing)
        @test length(files_all) == 5

        files_none = EegFun._find_batch_files("nonexistent", test_dir)
        @test isempty(files_none)

        empty_dir = joinpath(test_dir, "empty")
        mkpath(empty_dir)
        files_empty = EegFun._find_batch_files("pattern", empty_dir)
        @test isempty(files_empty)

        # BIDS / multi-run filenames extract subject ID rather than trailing run number
        @test EegFun._extract_participant_id("sub-07_task-oddball_run-01_erps.jld2") == 7
        @test EegFun._extract_participant_id("/tmp/run2/participant_12_cond1.jld2") == 12
        @test EegFun._extract_participant_id("3_erps_unrejected.jld2") == 3
    end

    @testset "_condition_select" begin
        data = [EegFun._create_test_erp_data(participant = 1, condition = i) for i = 1:5]

        result = EegFun._condition_select(data, nothing)
        @test result == data

        result = EegFun._condition_select(data, 3)
        @test length(result) == 1
        @test result[1] == data[3]

        result = EegFun._condition_select(data, [1, 3, 5])
        @test length(result) == 3
        @test result[1] == data[1]
        @test result[2] == data[3]
        @test result[3] == data[5]

        result = EegFun._condition_select(data, Int[])
        @test isempty(result)

        result = EegFun._condition_select([], [1, 2])
        @test isempty(result)

        result = EegFun._condition_select([], nothing)
        @test isempty(result)
    end

    @testset "_validate_input_dir" begin
        result = EegFun._validate_input_dir(test_dir)
        @test isnothing(result)

        result = EegFun._validate_input_dir("/nonexistent/directory")
        @test result isa String
        @test occursin("does not exist", result)

        test_file = joinpath(test_dir, "test_file.txt")
        write(test_file, "test")
        result = EegFun._validate_input_dir(test_file)
        @test result isa String
        @test occursin("does not exist", result)
    end

    @testset "_validate_condition_groups" begin
        groups = [[1, 2], [3, 4], [5, 6]]
        result = EegFun._validate_condition_groups(groups)
        @test isnothing(result)

        result = EegFun._validate_condition_groups(Vector{Int}[])
        @test result isa String
        @test occursin("cannot be empty", result)

        groups_with_duplicates = [[1, 1, 2], [3, 4]]
        groups_copy = deepcopy(groups_with_duplicates)
        result = EegFun._validate_condition_groups(groups_copy)
        @test isnothing(result)
        @test groups_copy[1] == [1, 2]  # Duplicates should be removed

        groups_multi_dup = [[1, 1, 1, 2, 2], [3, 4]]
        groups_copy2 = deepcopy(groups_multi_dup)
        result = EegFun._validate_condition_groups(groups_copy2)
        @test isnothing(result)
        @test groups_copy2[1] == [1, 2]  # All duplicates removed

        groups_overlap = [[1, 2], [2, 3]]
        groups_copy3 = deepcopy(groups_overlap)
        result = EegFun._validate_condition_groups(groups_copy3)
        @test isnothing(result)  # Should warn but not error

        groups_multi_overlap = [[1, 2], [2, 3], [3, 4]]
        groups_copy4 = deepcopy(groups_multi_overlap)
        result = EegFun._validate_condition_groups(groups_copy4)
        @test isnothing(result)

        groups_single = [[1], [2], [3]]
        result = EegFun._validate_condition_groups(groups_single)
        @test isnothing(result)
    end

    @testset "_validate_condition_pairs" begin
        pairs_tuples = [(1, 2), (3, 4), (5, 6)]
        result = EegFun._validate_condition_pairs(pairs_tuples)
        @test isnothing(result)

        pairs_vectors = [[1, 2], [3, 4], [5, 6]]
        result = EegFun._validate_condition_pairs(pairs_vectors)
        @test isnothing(result)

        result = EegFun._validate_condition_pairs(Tuple{Int,Int}[])
        @test result isa String
        @test occursin("cannot be empty", result)

        result = EegFun._validate_condition_pairs(Vector{Int}[])
        @test result isa String
        @test occursin("cannot be empty", result)

        pairs_identical = [(1, 1), (2, 3)]
        result = EegFun._validate_condition_pairs(pairs_identical)
        @test isnothing(result)  # Should warn but not error

        pairs_multi_identical = [(1, 1), (2, 2), (3, 3)]
        result = EegFun._validate_condition_pairs(pairs_multi_identical)
        @test isnothing(result)

    end

    @testset "_run_batch_operation" begin
        for i = 1:3
            erps = [EegFun._create_test_erp_data(participant = i, condition = 1)]
            file_path = joinpath(test_dir, "test_$i.jld2")
            jldsave(file_path; data = erps)
        end

        files = ["test_1.jld2", "test_2.jld2", "test_3.jld2"]

        process_fn = (input_path, output_path) -> begin
            if basename(input_path) == "test_2.jld2"
                return EegFun.BatchResult(false, basename(input_path), "Simulated error")
            else
                return EegFun.BatchResult(true, basename(input_path), "Success")
            end
        end

        output_dir = joinpath(test_dir, "batch_output")
        mkpath(output_dir)

        results = EegFun._run_batch_operation(process_fn, files, test_dir, output_dir)

        @test length(results) == 3
        @test results[1].success == true
        @test results[2].success == false
        @test results[3].success == true
        @test results[1].filename == "test_1.jld2"
        @test results[2].filename == "test_2.jld2"
        @test results[3].filename == "test_3.jld2"

        error_process_fn = (input_path, output_path) -> error("Test error")

        results_error = EegFun._run_batch_operation(error_process_fn, files[1:1], test_dir, output_dir)

        @test length(results_error) == 1
        @test results_error[1].success == false
        @test occursin("Exception", results_error[1].message)
        @test occursin("Test error", results_error[1].message)

        results_empty = EegFun._run_batch_operation(process_fn, String[], test_dir, output_dir)
        @test isempty(results_empty)

        results_custom = EegFun._run_batch_operation(process_fn, files[1:1], test_dir, output_dir; operation_name = "Custom Operation")
        @test length(results_custom) == 1
    end

    @testset "_log_batch_summary" begin
        results = Vector{EegFun.BatchResult}([
            EegFun.BatchResult(true, "file1.jld2", "Success"),
            EegFun.BatchResult(false, "file2.jld2", "Error"),
            EegFun.BatchResult(true, "file3.jld2", "Success"),
        ])

        output_dir = joinpath(test_dir, "summary_test")
        mkpath(output_dir)

        summary = EegFun._log_batch_summary(results, output_dir)

        @test summary.success == 2
        @test summary.errors == 1

        results_all_success = Vector{EegFun.BatchResult}([
            EegFun.BatchResult(true, "file1.jld2", "Success"),
            EegFun.BatchResult(true, "file2.jld2", "Success"),
        ])
        summary_all = EegFun._log_batch_summary(results_all_success, output_dir)
        @test summary_all.success == 2
        @test summary_all.errors == 0

        results_all_error = Vector{EegFun.BatchResult}([
            EegFun.BatchResult(false, "file1.jld2", "Error 1"),
            EegFun.BatchResult(false, "file2.jld2", "Error 2"),
        ])
        summary_all_error = EegFun._log_batch_summary(results_all_error, output_dir)
        @test summary_all_error.success == 0
        @test summary_all_error.errors == 2

        summary_empty = EegFun._log_batch_summary(Vector{EegFun.BatchResult}(), output_dir)
        @test summary_empty.success == 0
        @test summary_empty.errors == 0
    end

    @testset "_cleanup_logging" begin
        EegFun._cleanup_logging("nonexistent.log", nothing)

        log_file = joinpath(test_dir, "test.log")
        write(log_file, "test log content")
        EegFun._cleanup_logging(log_file, test_dir)

        output_dir = joinpath(test_dir, "cleanup_test")
        mkpath(output_dir)

        # Create a dummy log file in current directory (as expected by _cleanup_logging)
        log_file = "test_cleanup.log"
        write(log_file, "Test log content")
        push!(created_log_files, log_file)

        EegFun._cleanup_logging(log_file, output_dir)

        moved_log = joinpath(output_dir, "test_cleanup.log")
        @test isfile(moved_log)
        @test read(moved_log, String) == "Test log content"

        rm(moved_log, force = true)

        filter!(f -> f != log_file, created_log_files)

        log_file_same = joinpath(output_dir, "same.log")
        write(log_file_same, "Same file")
        EegFun._cleanup_logging(log_file_same, output_dir)
        @test isfile(log_file_same)  # Should still exist (not moved to itself)
    end

    @testset "_with_batch_logging / _prepare_output_dir!" begin
        out = joinpath(test_dir, "wbl_out")
        log_name = "wbl_test.log"
        push!(created_log_files, log_name)

        # Body value is returned, output dir is created and the log is moved into it
        ret = EegFun._with_batch_logging("wbl", log_name, test_dir, nothing) do ctx
            @test ctx isa EegFun.BatchContext
            @test isnothing(ctx.output_dir)
            od = EegFun._prepare_output_dir!(ctx, out)
            @test od == out
            @test ctx.output_dir == out
            42
        end
        @test ret == 42
        @test isdir(out)
        @test isfile(joinpath(out, log_name))
        filter!(f -> f != log_name, created_log_files)

        # A user-supplied output_dir takes precedence over the default
        custom = joinpath(test_dir, "wbl_custom")
        EegFun._with_batch_logging("wbl", log_name, test_dir, custom) do ctx
            @test EegFun._prepare_output_dir!(ctx, out * "_ignored") == custom
        end
        @test isdir(custom)
        @test !isdir(out * "_ignored")

        # Missing input directory raises an EegFunError and cleans up
        @test_throws EegFun.EegFunError EegFun._with_batch_logging("wbl", log_name, joinpath(test_dir, "nope"), nothing) do ctx
            nothing
        end
        push!(created_log_files, log_name)  # no output_dir was set, so the log stays in the cwd
    end

    @testset "@log_call macro" begin
        function test_func1(x, y; opt1 = 1, opt2 = "test")
            EegFun.@log_call "test_func1"
            return x + y + opt1
        end

        result = test_func1(1, 2; opt1 = 3, opt2 = "test")
        @test result == 6

        function test_func2(x, y, z; opt1 = 1)
            EegFun.@log_call "test_func2"
            return x + y + z + opt1
        end

        result = test_func2(1, 2, 3; opt1 = 4)
        @test result == 10

        function test_func3(x; opt1 = 1)
            EegFun.@log_call "test_func3"
            return x + opt1
        end

        result = test_func3(5; opt1 = 2)
        @test result == 7

        function test_func4(; opt1 = 1, opt2 = "test")
            EegFun.@log_call "test_func4"
            return opt1
        end

        result = test_func4(opt1 = 3, opt2 = "test")
        @test result == 3

    end

    @testset "Edge cases and error handling" begin
        @testset "File system edge cases" begin
            @test_throws Base.IOError EegFun._find_batch_files("pattern", "/nonexistent")

            test_file = joinpath(test_dir, "test_file.txt")
            write(test_file, "test")
            @test_throws Base.IOError EegFun._find_batch_files("pattern", test_file)
        end

        @testset "Data validation edge cases" begin
            groups_large = [[1000, 2000], [3000, 4000]]
            result = EegFun._validate_condition_groups(groups_large)
            @test isnothing(result)

            groups_negative = [[-1, 1], [2, 3]]
            result = EegFun._validate_condition_groups(groups_negative)
            @test isnothing(result)  # Should not error, just process

            groups_zero = [[0, 1], [2, 3]]
            result = EegFun._validate_condition_groups(groups_zero)
            @test isnothing(result)
        end

        @testset "Batch operation edge cases" begin
            results = with_logger(NullLogger()) do
                EegFun._run_batch_operation((x, y) -> EegFun.BatchResult(true, "test", "ok"), String[], test_dir, test_dir)
            end
            @test isempty(results)

            long_filename = "a"^200 * ".jld2"
            erps = [EegFun._create_test_erp_data(participant = 1, condition = 1)]
            long_file_path = joinpath(test_dir, long_filename)
            jldsave(long_file_path; data = erps)

            files_long = [long_filename]
            results_long = with_logger(NullLogger()) do
                EegFun._run_batch_operation((x, y) -> EegFun.BatchResult(true, basename(x), "Success"), files_long, test_dir, test_dir)
            end
            @test length(results_long) == 1
            @test results_long[1].success == true
        end

        @testset "Condition selection edge cases" begin
            data = [EegFun._create_test_erp_data(participant = 1, condition = i) for i = 1:5]

            @test_throws BoundsError EegFun._condition_select(data, [10])

            @test_throws BoundsError EegFun._condition_select(data, [-1])

            @test_throws BoundsError EegFun._condition_select(data, [0])
        end
    end

    @testset "Integration tests" begin
        @testset "Full batch workflow simulation" begin
            for participant = 1:3
                erps = [EegFun._create_test_erp_data(participant = participant, condition = 1)]
                file_path = joinpath(test_dir, "$(participant)_test_erps.jld2")
                jldsave(file_path; data = erps)
            end

            files = EegFun._find_batch_files("test_erps", test_dir)
            @test length(files) == 3

            validation = EegFun._validate_input_dir(test_dir)
            @test isnothing(validation)

            process_fn = (input_path, output_path) -> begin
                data_result = EegFun.read_data(input_path)
                if isnothing(data_result)
                    return EegFun.BatchResult(false, basename(input_path), "No data")
                end
                return EegFun.BatchResult(true, basename(input_path), "Processed")
            end

            output_dir = joinpath(test_dir, "integration_output")
            mkpath(output_dir)

            # Use NullLogger to avoid stream initialization issues during tests
            results = with_logger(NullLogger()) do
                EegFun._run_batch_operation(process_fn, files, test_dir, output_dir)
            end
            @test length(results) == 3
            @test all(r.success for r in results)

            summary = with_logger(NullLogger()) do
                EegFun._log_batch_summary(results, output_dir)
            end
            @test summary.success == 3
            @test summary.errors == 0
        end

        @testset "batch_process engine and parallel execution" begin
            bp_input_dir = joinpath(test_dir, "bp_input")
            bp_output_dir = joinpath(test_dir, "bp_output")
            mkpath(bp_input_dir)
            mkpath(bp_output_dir)

            for i = 1:3
                filename = joinpath(bp_input_dir, "subj$(i)_epochs.jld2")
                jldsave(filename; data = [i])
            end

            res_serial = with_logger(NullLogger()) do
                EegFun.batch_process("epochs", bp_input_dir, bp_output_dir, EegFun.participants(), "Test batch engine") do in_path, out_path
                    d = load(in_path, "data")
                    jldsave(out_path; data = d .* 2)
                    return EegFun.BatchResult(true, basename(in_path), "OK")
                end
            end

            @test res_serial.success == 3
            @test res_serial.errors == 0
            @test isfile(joinpath(bp_output_dir, "subj1_epochs.jld2"))

            bp_parallel_out = joinpath(test_dir, "bp_parallel_output")
            mkpath(bp_parallel_out)
            res_parallel = with_logger(NullLogger()) do
                EegFun.batch_process(
                    "epochs",
                    bp_input_dir,
                    bp_parallel_out,
                    EegFun.participants(),
                    "Test parallel engine",
                    parallel = true,
                ) do in_path, out_path
                    d = load(in_path, "data")
                    jldsave(out_path; data = d .* 3)
                    return EegFun.BatchResult(true, basename(in_path), "Parallel OK")
                end
            end

            @test res_parallel.success == 3
            @test res_parallel.errors == 0
            @test isfile(joinpath(bp_parallel_out, "subj1_epochs.jld2"))
        end

        @testset "save_data JLD2 helper" begin
            erp1 = EegFun._create_test_erp_data(participant = 1, condition = 1)
            erp2 = EegFun._create_test_erp_data(participant = 1, condition = 2)

            # Single EegFunData + automatic parent directory creation + omitted extension
            nested_path = joinpath(test_dir, "nested_save", "sub1_erp")
            saved_path = EegFun.save_data(nested_path, erp1)
            @test saved_path == nested_path * ".jld2"
            @test isfile(saved_path)
            @test load(saved_path, "format_version") == EegFun.EEGFUN_FORMAT_VERSION
            loaded_single = EegFun.read_data(saved_path)
            @test loaded_single isa EegFun.ErpData
            @test loaded_single.data.Ch1 == erp1.data.Ch1

            # overwrite = false guard vs overwrite = true
            @test_throws EegFun.EegFunError EegFun.save_data(saved_path, erp2; overwrite = false)
            EegFun.save_data(saved_path, erp2; overwrite = true)
            @test EegFun.read_data(saved_path).condition == 2

            # AbstractVector (including SubArray view) round-trips as Vector{ErpData}
            vec_path = joinpath(test_dir, "nested_save", "sub1_vec.jld2")
            erps_all = [erp1, erp2]
            EegFun.save_data(vec_path, @view erps_all[1:2])
            loaded_vec = EegFun.read_data(vec_path)
            @test loaded_vec isa Vector{EegFun.ErpData}
            @test length(loaded_vec) == 2

            # Invalid non-JLD2 extension throws EegFunError
            @test_throws EegFun.EegFunError EegFun.save_data(joinpath(test_dir, "bad.csv"), erp1)
        end

        @testset "Natural sort, participant ID suffixes, grand_average exclusion, and _clean_pattern" begin
            nat_dir = joinpath(test_dir, "nat_sort")
            mkpath(nat_dir)
            for id in (1, 2, 10)
                jldsave(joinpath(nat_dir, "$(id)_erps_good.jld2"); data = [EegFun._create_test_erp_data(participant = id, condition = 1)])
            end
            jldsave(
                joinpath(nat_dir, "grand_average_erps_good.jld2");
                data = [EegFun._create_test_erp_data(participant = 1, condition = 1)],
            )

            found = EegFun._find_batch_files("erps_good", nat_dir)
            @test found == ["1_erps_good.jld2", "2_erps_good.jld2", "10_erps_good.jld2"]
            @test EegFun._find_batch_files("grand_average_erps_good", nat_dir) == ["grand_average_erps_good.jld2"]
            @test EegFun._find_batch_files(r"^[12]_erps_good\.jld2$", nat_dir) == ["1_erps_good.jld2", "2_erps_good.jld2"]

            @test EegFun._extract_participant_id("3_erps_cond1.jld2") == 3
            @test EegFun._extract_participant_id("01_erps_lp30.jld2") == 1
            @test EegFun._extract_participant_id("pp07_run1_erps.jld2") == 7
            @test EegFun._extract_participant_id("vp07_run1_erps.jld2") == 7
            @test EegFun._extract_participant_id("S07_cond2.jld2") == 7

            @test EegFun._clean_pattern("./erps_good") == "erps_good"
            @test EegFun._clean_pattern("../dir/erps_0.1_30Hz.jld2") == "erps_0.1_30Hz"
            @test EegFun._clean_pattern("erps_0.1_30Hz") == "erps_0.1_30Hz"

            c2 = EegFun._create_test_erp_data(participant = 1, condition = 2)
            c5 = EegFun._create_test_erp_data(participant = 1, condition = 5)
            @test EegFun._condition_select([c2, c5], [5]) == [c5]
        end

        @testset "JLD2 schema upgrade rconvert shims and _eegfun_jld2_typemap" begin
            for p in ("EegFun.LmmStatsResult", "EegFun.AnalysisInfo", "EegFun.RideResult", "EegFun.FilterInfo", "EegFun.EegConfig")
                @test EegFun._eegfun_jld2_typemap(nothing, p, Any[]) isa JLD2.Upgrade
            end

            ai = JLD2.rconvert(
                EegFun.AnalysisInfo,
                (reference = :avg, hp_filter = 0.1, lp_filter = 30.0, sample_rate = 250, repaired_channels = [:Ch1]),
            )
            @test ai isa EegFun.AnalysisInfo && ai.sample_rate == 250.0 && ai.n_channels_repaired == 1

            ecfg = JLD2.rconvert(EegFun.EegConfig, (artifact_value_abs_criterion = 120, rereference = ["M1", "M2"]))
            @test ecfg isa EegFun.EegConfig && ecfg.artifact_value_abs_criterion == 120.0

            finfo_orig = EegFun.create_lowpass_filter(30.0, 250.0)
            finfo_up = JLD2.rconvert(
                EegFun.FilterInfo,
                (
                    filter_type = finfo_orig.filter_type,
                    filter_object = finfo_orig.filter_object,
                    filter_method = finfo_orig.filter_method,
                    cutoff_freq = 30.0,
                    sample_rate = 250,
                    order = 3,
                    n_taps = nothing,
                    transition_band = finfo_orig.transition_band,
                ),
            )
            @test finfo_up isa EegFun.FilterInfo && finfo_up.sample_rate == 250.0

            rr_up = JLD2.rconvert(
                EegFun.RideResult,
                (
                    components = [:S, :C],
                    templates = zeros(10, 2, 2),
                    latencies = zeros(Int, 4, 2),
                    residue = zeros(10, 2, 4),
                    converged = true,
                    iterations = 2,
                ),
            )
            @test rr_up isa EegFun.RideResult && rr_up.latency_offsets == [0, 0] && isnothing(rr_up.erps)

            ep_legacy = EegFun._create_test_epoch_data(n = 5, fs = 100, n_epochs = 2, n_channels = 2)
            z3 = zeros(1, 2, 5)
            lmm_from_epochs = JLD2.rconvert(
                EegFun.LmmStatsResult,
                (
                    coefficients = ["(Intercept)"],
                    channels = [:Ch1, :Ch2],
                    time_points = collect(0.0:0.01:0.04),
                    beta = z3,
                    se = z3,
                    z_values = z3,
                    p_parametric = ones(1, 2, 5),
                    p_corrected = ones(1, 2, 5),
                    null_max = zeros(1, 0),
                    tested = [1],
                    singular_fits = fill(false, 2, 5),
                    fit_status = fill(UInt8(0), 2, 5),
                    inference = (method = :wald, n_permutations = 0),
                    epochs = ep_legacy,
                ),
            )
            @test lmm_from_epochs isa EegFun.LmmStatsResult
            @test lmm_from_epochs.file == ep_legacy.file && lmm_from_epochs.sample_rate == 100.0
            @test !isnothing(lmm_from_epochs.layout)

            lmm_modern = JLD2.rconvert(
                EegFun.LmmStatsResult,
                (
                    file = "modern_lmm",
                    coefficients = ["(Intercept)"],
                    channels = [:Ch1, :Ch2],
                    time_points = collect(0.0:0.01:0.04),
                    beta = z3,
                    se = z3,
                    z_values = z3,
                    p_parametric = ones(1, 2, 5),
                    p_corrected = ones(1, 2, 5),
                    null_max = zeros(1, 0),
                    tested = [1],
                    singular_fits = fill(false, 2, 5),
                    fit_status = fill(UInt8(0), 2, 5),
                    inference = (method = :wald, n_permutations = 0),
                    layout = nothing,
                    sample_rate = 100.0,
                    analysis_info = nothing,
                ),
            )
            @test lmm_modern.file == "modern_lmm" && isnothing(lmm_modern.layout)
        end

        @testset "batch_transform single-pass pipeline & overwrite semantics" begin
            bt_in = joinpath(test_dir, "bt_in")
            bt_out = joinpath(test_dir, "bt_out")
            mkpath(bt_in)

            for p = 1:2
                ep1 = EegFun._create_test_epoch_data(condition = 1, n = 256, fs = 256, n_epochs = 4, n_channels = 4, seed = 10 * p + 1)
                ep2 = EegFun._create_test_epoch_data(condition = 2, n = 256, fs = 256, n_epochs = 4, n_channels = 4, seed = 10 * p + 2)
                EegFun.save_data(joinpath(bt_in, "sub0$(p)_epochs_good.jld2"), [ep1, ep2])
            end

            calls = Ref(0)
            res1 = with_logger(NullLogger()) do
                EegFun.batch_transform("epochs_good"; input_dir = bt_in, output_dir = bt_out, overwrite = false) do eps
                    calls[] += 1
                    eps = EegFun.lowpass_filter(eps, 30.0)
                    EegFun.rereference!(eps, :avg)
                    eps = EegFun.subset(eps; channel_selection = EegFun.channels([:Ch1, :Ch2, :Ch3]))
                    EegFun.resample!(eps, 128)
                    EegFun.baseline!(eps, (0.0, 0.1))
                    return eps
                end
            end
            @test res1 == (success = 2, skipped = 0, errors = 0)
            @test calls[] == 2
            @test isfile(joinpath(bt_out, "sub01_epochs_good.jld2"))
            @test isfile(joinpath(bt_out, "batch_transform.log"))

            loaded = EegFun.read_data(joinpath(bt_out, "sub01_epochs_good.jld2"))
            @test loaded isa Vector{EegFun.EpochData}
            @test length(loaded) == 2
            @test loaded[1].sample_rate == 128
            @test EegFun.channel_labels(loaded[1]) == [:Ch1, :Ch2, :Ch3]

            # overwrite = false skips existing files without invoking fn
            calls[] = 0
            res_skip = with_logger(NullLogger()) do
                EegFun.batch_transform("epochs_good"; input_dir = bt_in, output_dir = bt_out, overwrite = false) do eps
                    calls[] += 1
                    return eps
                end
            end
            @test res_skip == (success = 0, skipped = 2, errors = 0)
            @test calls[] == 0

            # overwrite = true re-runs fn on existing outputs
            res_ov = with_logger(NullLogger()) do
                EegFun.batch_transform(
                    "epochs_good";
                    input_dir = bt_in,
                    output_dir = bt_out,
                    participant_selection = EegFun.participants([1]),
                    condition_selection = EegFun.conditions([2]),
                    overwrite = true,
                ) do eps
                    calls[] += 1
                    return eps
                end
            end
            @test res_ov == (success = 1, skipped = 0, errors = 0)
            @test calls[] == 1
            @test length(EegFun.read_data(joinpath(bt_out, "sub01_epochs_good.jld2"))) == 1

            # Returning nothing is caught as an error and does not write a corrupt file
            bt_err = joinpath(test_dir, "bt_err")
            res_err = with_logger(NullLogger()) do
                EegFun.batch_transform("epochs_good"; input_dir = bt_in, output_dir = bt_err) do _
                    return nothing
                end
            end
            @test res_err == (success = 0, skipped = 0, errors = 2)
            @test !isfile(joinpath(bt_err, "sub01_epochs_good.jld2"))

            # No matching files returns nothing
            res_none = with_logger(NullLogger()) do
                EegFun.batch_transform("nonexistent_pattern"; input_dir = bt_in, output_dir = bt_out) do eps
                    return eps
                end
            end
            @test isnothing(res_none)
        end
    end

    try
        EegFun.close_global_logging()
    catch
    end
    global_logger(initial_logger)

    rm.(created_log_files, force = true)
    rm(test_dir, recursive = true, force = true)
end
