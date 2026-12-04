# Tests for trigger sequence matching, epoch extraction, and epoch rejection.

using Test
using EegFun
using DataFrames
using Statistics
using JLD2
using Random

@testset "epochs" begin

    @testset "condition_parse_epoch" begin
        cfg = Dict(
            "epochs" => Dict(
                "conditions" => [
                    Dict("name" => "c1", "trigger_sequences" => [[1, 2, 3]], "reference_index" => 2),
                    Dict(
                        "name" => "c2",
                        "trigger_sequences" => [[1, :any, 3]],
                        "reference_index" => 2,
                        "timing_pairs" => [[1, 3]],
                        "min_interval" => 0.001,
                        "max_interval" => 0.010,
                    ),
                ],
            ),
        )
        conds = EegFun.condition_parse_epoch(cfg)
        @test length(conds) == 2
        @test conds[1].name == "c1"
        @test conds[1].reference_index == 2
        @test conds[2].timing_pairs == [(1, 3)]

        # Missing trigger_sequences → throws
        bad_cfg1 = Dict("epochs" => Dict("conditions" => [Dict("name" => "bad1")]))
        @test_throws Exception EegFun.condition_parse_epoch(bad_cfg1)

        # mask_after_trigger and mask_before_trigger both set → throws
        bad_cfg2 = Dict(
            "epochs" => Dict(
                "conditions" => [
                    Dict("name" => "bad2", "trigger_sequences" => [[1, 2, 3]], "mask_before_trigger" => 1, "mask_after_trigger" => 2),
                ],
            ),
        )
        @test_throws Exception EegFun.condition_parse_epoch(bad_cfg2)

        # reference_index out of bounds → throws
        bad_cfg3 =
            Dict("epochs" => Dict("conditions" => [Dict("name" => "bad3", "trigger_sequences" => [[1, 2, 3]], "reference_index" => 5)]))
        @test_throws Exception EegFun.condition_parse_epoch(bad_cfg3)

        # timing_pairs provided but min/max missing → throws
        bad_cfg4 =
            Dict("epochs" => Dict("conditions" => [Dict("name" => "bad4", "trigger_sequences" => [[1, 2, 3]], "timing_pairs" => [[1, 3]])]))
        @test_throws Exception EegFun.condition_parse_epoch(bad_cfg4)

        # timing_pairs with indices out of bounds → throws 
        bad_cfg5 = Dict(
            "epochs" => Dict(
                "conditions" => [
                    Dict(
                        "name" => "bad5",
                        "trigger_sequences" => [[1, 2, 3]],
                        "timing_pairs" => [[1, 5]],  # end_idx > seq_length (3)
                        "min_interval" => 0.001,
                        "max_interval" => 0.010,
                    ),
                ],
            ),
        )
        @test_throws Exception EegFun.condition_parse_epoch(bad_cfg5)

        # timing_pairs with start_idx >= end_idx → throws 
        bad_cfg6 = Dict(
            "epochs" => Dict(
                "conditions" => [
                    Dict(
                        "name" => "bad6",
                        "trigger_sequences" => [[1, 2, 3]],
                        "timing_pairs" => [[2, 2]],  # start_idx == end_idx
                        "min_interval" => 0.001,
                        "max_interval" => 0.010,
                    ),
                ],
            ),
        )
        @test_throws Exception EegFun.condition_parse_epoch(bad_cfg6)

        # min_interval ≥ max_interval → throws
        bad_cfg7 = Dict(
            "epochs" => Dict(
                "conditions" => [
                    Dict(
                        "name" => "bad7",
                        "trigger_sequences" => [[1, 2, 3]],
                        "timing_pairs" => [[1, 3]],
                        "min_interval" => 0.01,
                        "max_interval" => 0.005,
                    ),
                ],
            ),
        )
        @test_throws Exception EegFun.condition_parse_epoch(bad_cfg7)

        # Additional edge cases
        # Empty conditions array
        empty_cfg = Dict("epochs" => Dict("conditions" => []))
        @test EegFun.condition_parse_epoch(empty_cfg) == []

        # Missing epochs key
        no_epochs_cfg = Dict()
        @test EegFun.condition_parse_epoch(no_epochs_cfg) == []

        # String trigger sequences are silently converted to Symbols - so no exception is thrown
        invalid_seq_cfg = Dict("epochs" => Dict("conditions" => [Dict("name" => "invalid", "trigger_sequences" => ["invalid_string"])]))
        @test_nowarn EegFun.condition_parse_epoch(invalid_seq_cfg)
    end

    @testset "search helpers" begin
        arr = [0, 1, 2, 3, 0, 1, 9, 3]
        to_seq(v) = Vector{Union{Int,Symbol,UnitRange{Int}}}(v)
        idxs = EegFun.search_sequence(arr, [to_seq([1, 2, 3])])
        @test first.(idxs) == [2]  # Returns Vector{Vector{Int}}, extract start positions
        idxs2 = EegFun.search_sequence(arr, [to_seq([1, :any, 3])])
        @test Set(first.(idxs2)) == Set([2, 6])  # [1,2,3] and [1,9,3]
        idxr = EegFun.search_sequence(arr, [1:2])
        @test Set(idxr) == Set([2, 3, 6])  # Range search still returns flat indices
        # onset detection for single value
        idxsingle = EegFun.search_sequence([0, 1, 1, 0, 2, 2], 1)
        @test idxsingle == [2]  # Single value search returns flat indices
    end

    @testset "extract_epochs basic and constraints" begin
        dat = EegFun._create_test_continuous_data_with_triggers()
        win = (-0.01, 0.02)  # 10 ms pre, 20 ms post

        # Single sequence [1,2,3], reference=2
        ec1 = EegFun.EpochCondition(name = "seq123", trigger_sequences = [[1, 2, 3]], reference_index = 2)
        ep1 = EegFun.extract_epochs(dat, 1, ec1, win)
        @test EegFun.n_epochs(ep1) == 3  # three [1,2,3] sequences present
        @test ep1.sample_rate == dat.sample_rate
        @test ep1.layout !== dat.layout
        @test all(abs.(ep1.data[1].time) .<= maximum(abs.(ep1.data[1].time)))
        @test 0.0 in ep1.data[1].time
        # condition and condition_name are now in struct, not DataFrame
        @test hasproperty(ep1, :condition)
        @test hasproperty(ep1, :condition_name)
        @test :epoch in propertynames(ep1.data[1])

        # Wildcard sequence [1,:any,3]
        ec2 = EegFun.EpochCondition(name = "wild", trigger_sequences = [[1, :any, 3]], reference_index = 2)
        ep2 = EegFun.extract_epochs(dat, 2, ec2, win)
        @test EegFun.n_epochs(ep2) >= 3  # matches [1,2,3], [1,7,3], and [1,2,3] after 9

        # Single range [1:3]
        ec3 = EegFun.EpochCondition(name = "range", trigger_sequences = [[1:3]], reference_index = 1)
        ep3 = EegFun.extract_epochs(dat, 3, ec3, win)
        @test EegFun.n_epochs(ep3) >= 1

        # Position constraints: after 9, before 8
        ec_after = EegFun.EpochCondition(name = "after9", trigger_sequences = [[1, 2, 3]], reference_index = 2, mask_before_trigger = 9)
        ep_after = EegFun.extract_epochs(dat, 4, ec_after, win)
        @test EegFun.n_epochs(ep_after) >= 1

        ec_before = EegFun.EpochCondition(name = "before8", trigger_sequences = [[1, 2, 3]], reference_index = 2, mask_after_trigger = 8)
        ep_before = EegFun.extract_epochs(dat, 5, ec_before, win)
        @test EegFun.n_epochs(ep_before) >= 1

        # Timing constraint across (1,3) should be ~2 ms with fs=1000
        ec_time = EegFun.EpochCondition(
            name = "timing",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            timing_pairs = [(1, 3)],
            min_interval = 0.001,
            max_interval = 0.005,
        )
        ep_time = EegFun.extract_epochs(dat, 6, ec_time, win)
        @test EegFun.n_epochs(ep_time) >= 1

        # No match → throws
        ec_nomatch = EegFun.EpochCondition(name = "none", trigger_sequences = [[7, 7, 7]], reference_index = 2)
        @test_throws Exception EegFun.extract_epochs(dat, 9, ec_nomatch, win)

        # Constraints eliminate all → throws
        ec_strict = EegFun.EpochCondition(
            name = "strict",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            timing_pairs = [(1, 3)],
            min_interval = 0.1,
            max_interval = 0.2,
        )
        @test_throws Exception EegFun.extract_epochs(dat, 10, ec_strict, win)

        # Boundary windows (too wide) → warnings, returns empty or partial epochs
        ep11 = EegFun.extract_epochs(dat, 11, ec1, (-1.0, 0.02))
        @test EegFun.n_epochs(ep11) == 0  # All epochs out of bounds, returns empty

        ep12 = EegFun.extract_epochs(dat, 12, ec1, (-0.01, 2.0))
        @test EegFun.n_epochs(ep12) == 0  # All epochs out of bounds, returns empty
    end

    @testset "extract_epochs masks" begin
        # Create a custom continuous data with our triggers
        dat = EegFun._create_test_continuous_data(n_channels = 2, n = 500, fs = 1000)

        # Scenario 1: Stray invalid triggers to hide. 
        # Stream: 101, 50, 111, 127
        # We want [101, 111, 127] to match by hiding 50.
        dat.data.trigger[10] = 101
        dat.data.trigger[15] = 50   # Stray trigger
        dat.data.trigger[20] = 111
        dat.data.trigger[30] = 127

        ec_mask_stray =
            EegFun.EpochCondition(name = "mask_stray", trigger_sequences = [[101, 111, 127]], reference_index = 2, mask_triggers = [50])
        eps1 = EegFun.extract_epochs(dat, 1, ec_mask_stray, (-0.01, 0.01))
        @test EegFun.n_epochs(eps1) == 1

        # Without mask, this should fail because of the gap
        ec_nomask = EegFun.EpochCondition(name = "no_mask", trigger_sequences = [[101, 111, 127]], reference_index = 2)
        @test_throws Exception EegFun.extract_epochs(dat, 2, ec_nomask, (-0.01, 0.01))

        # Scenario 2: Hiding triggers between two block endpoints.
        # Stream: 1 (start block 1), 101, 111, 127 (valid), 2 (end block 1), 15 (start block 2 practice), 101, 111, 127 (practice trial), 16 (end block 2)
        dat2 = EegFun._create_test_continuous_data(n_channels = 2, n = 500, fs = 1000)

        # Valid blocks
        dat2.data.trigger[10] = 1
        dat2.data.trigger[20] = 101
        dat2.data.trigger[30] = 111
        dat2.data.trigger[40] = 127
        dat2.data.trigger[50] = 2

        # Invalid blocks that need to be completely swallowed by between mask
        dat2.data.trigger[60] = 15
        dat2.data.trigger[70] = 101
        dat2.data.trigger[80] = 111
        dat2.data.trigger[90] = 127
        dat2.data.trigger[100] = 16

        # Valid block again just to be safe
        dat2.data.trigger[110] = 3
        dat2.data.trigger[120] = 101
        dat2.data.trigger[130] = 111
        dat2.data.trigger[140] = 127
        dat2.data.trigger[150] = 4

        ec_mask_between = EegFun.EpochCondition(
            name = "mask_between",
            trigger_sequences = [[101, 111, 127]],
            reference_index = 1,
            mask_between_triggers = [(15, 16)],
        )
        eps2 = EegFun.extract_epochs(dat2, 3, ec_mask_between, (-0.01, 0.01))
        # Should only find 2 out of the 3 sequences!
        @test EegFun.n_epochs(eps2) == 2
    end

    @testset "average_epochs" begin
        dat = EegFun._create_test_continuous_data_with_triggers()
        win = (-0.01, 0.02)
        ec = EegFun.EpochCondition(name = "seq123", trigger_sequences = [[1, 2, 3]], reference_index = 2)
        eps = EegFun.extract_epochs(dat, 10, ec, win)
        @test EegFun.n_epochs(eps) == 3
        erp = EegFun.average_epochs(eps)
        @test erp isa EegFun.ErpData
        @test erp.n_epochs == 3
        # Check that averaged channel values at t=0 equal mean of contributing epochs
        zero_rows = findall(erp.data.time .== 0.0)
        @test !isempty(zero_rows)

        # Multiple conditions
        ec_other = EegFun.EpochCondition(name = "seq123b", trigger_sequences = [[1, 2, 3]], reference_index = 2)
        eps2 = EegFun.extract_epochs(dat, 11, ec_other, win)
        mixed = EegFun.EpochData(
            eps.file,
            eps.condition,
            eps.condition_name,
            vcat(eps.data, eps2.data),
            eps.layout,
            eps.sample_rate,
            eps.analysis_info,
        )
        erp_mixed = EegFun.average_epochs(mixed)
        # Mixed epochs from different conditions, but averaged into single ERP
        @test erp_mixed isa EegFun.ErpData

        # No EEG channels with layout mismatch → expect error (current implementation)
        only_meta = [DataFrame(time = [0.0, 0.001], trigger = [0, 0], condition = [1, 1], condition_name = ["x", "x"], epoch = [1, 1])]
        em = EegFun.EpochData(eps.file, eps.condition, eps.condition_name, only_meta, eps.layout, eps.sample_rate, eps.analysis_info)
        @test_throws Any EegFun.average_epochs(em)
    end

    @testset "reject_epochs" begin
        dat = EegFun._create_test_continuous_data_with_triggers()
        win = (-0.01, 0.02)
        ec = EegFun.EpochCondition(name = "seq123", trigger_sequences = [[1, 2, 3]], reference_index = 2)
        eps = EegFun.extract_epochs(dat, 20, ec, win)
        @test EegFun.n_epochs(eps) == 3
        # Mark second epoch as bad
        eps.data[1][!, :is_bad] = falses(nrow(eps.data[1]))
        eps.data[2][!, :is_bad] = falses(nrow(eps.data[2]))
        eps.data[3][!, :is_bad] = falses(nrow(eps.data[3]))
        eps.data[2].is_bad[1] = true
        cleaned = EegFun.reject_epochs(eps, :is_bad)
        @test EegFun.n_epochs(cleaned) == 2

        # Multi-column filtering
        eps2 = copy(eps)
        eps2.data[1][!, :is_bad1] = falses(nrow(eps2.data[1]))
        eps2.data[1][!, :is_bad2] = falses(nrow(eps2.data[1]))
        eps2.data[2][!, :is_bad1] = falses(nrow(eps2.data[2]))
        eps2.data[2][!, :is_bad2] = falses(nrow(eps2.data[2]))
        eps2.data[3][!, :is_bad1] = falses(nrow(eps2.data[3]))
        eps2.data[3][!, :is_bad2] = falses(nrow(eps2.data[3]))
        eps2.data[1].is_bad1[5] = true
        eps2.data[2].is_bad2[10] = true
        cleaned2 = EegFun.reject_epochs(eps2, [:is_bad1, :is_bad2])
        @test EegFun.n_epochs(cleaned2) == 1

        # Missing column → throws
        @test_throws Exception EegFun.reject_epochs(eps, :does_not_exist)

        # Empty EpochData → error (current implementation validates first epoch)
        empty_ep =
            EegFun.EpochData(eps.file, eps.condition, eps.condition_name, DataFrame[], eps.layout, eps.sample_rate, eps.analysis_info)
        @test_throws Any EegFun.reject_epochs(empty_ep, :is_bad)
    end

    @testset "mark_epoch_intervals! (simple triggers)" begin
        dat = EegFun._create_test_continuous_data_with_triggers()

        # Basic functionality - mark windows around trigger 1
        EegFun.mark_epoch_intervals!(dat, [1], [-0.005, 0.005])
        @test :epoch_interval in propertynames(dat.data)
        @test any(dat.data.epoch_interval)  # Should mark some samples

        # Test that windows are marked around trigger 1 occurrences
        trigger_1_indices = findall(dat.data.trigger .== 1)
        @test !isempty(trigger_1_indices)

        # Check that some samples near each trigger are marked
        for idx in trigger_1_indices
            # Look for marked samples in a small neighborhood 
            neighborhood = max(1, idx-5):min(length(dat.data.epoch_interval), idx+5)
            @test any(dat.data.epoch_interval[neighborhood])
        end

        # Custom column name
        dat2 = EegFun._create_test_continuous_data_with_triggers()
        EegFun.mark_epoch_intervals!(dat2, [1], [-0.005, 0.005], channel_out = :custom_window)
        @test :custom_window in propertynames(dat2.data)
        @test any(dat2.data.custom_window)

        # Multiple triggers
        dat3 = EegFun._create_test_continuous_data_with_triggers()
        EegFun.mark_epoch_intervals!(dat3, [1, 2], [-0.005, 0.005])
        @test any(dat3.data.epoch_interval)

        # Non-existent trigger should give warning but not error
        dat4 = EegFun._create_test_continuous_data_with_triggers()
        EegFun.mark_epoch_intervals!(dat4, [999], [-0.005, 0.005])
        @test !any(dat4.data.epoch_interval)  # Should be all false

        # Test input validation
        dat5 = EegFun._create_test_continuous_data_with_triggers()
        @test_throws EegFun.EegFunError EegFun.mark_epoch_intervals!(dat5, [1], [-0.005])  # Wrong window length
        @test_throws EegFun.EegFunError EegFun.mark_epoch_intervals!(dat5, [1], [0.005, -0.005])  # Wrong order
    end

    @testset "mark_epoch_intervals! (epoch conditions)" begin
        dat = EegFun._create_test_continuous_data_with_triggers()

        # Create epoch condition for sequence [1,2,3]
        ec = EegFun.EpochCondition(name = "test_condition", trigger_sequences = [[1, 2, 3]], reference_index = 2)

        # Basic functionality
        EegFun.mark_epoch_intervals!(dat, [ec], [-0.005, 0.005])
        @test :epoch_interval in propertynames(dat.data)
        @test any(dat.data.epoch_interval)

        # Wildcard condition
        dat2 = EegFun._create_test_continuous_data_with_triggers()
        ec_wild = EegFun.EpochCondition(name = "wildcard", trigger_sequences = [[1, :any, 3]], reference_index = 2)
        EegFun.mark_epoch_intervals!(dat2, [ec_wild], [-0.005, 0.005])
        @test any(dat2.data.epoch_interval)

        # Multiple conditions
        dat3 = EegFun._create_test_continuous_data_with_triggers()
        ec1 = EegFun.EpochCondition(name = "c1", trigger_sequences = [[1, 2, 3]], reference_index = 2)
        ec2 = EegFun.EpochCondition(name = "c2", trigger_sequences = [[1, :any, 3]], reference_index = 1)
        EegFun.mark_epoch_intervals!(dat3, [ec1, ec2], [-0.005, 0.005])
        @test any(dat3.data.epoch_interval)

        # Condition with constraints
        dat4 = EegFun._create_test_continuous_data_with_triggers()
        ec_constrained =
            EegFun.EpochCondition(name = "constrained", trigger_sequences = [[1, 2, 3]], reference_index = 2, mask_before_trigger = 9)
        EegFun.mark_epoch_intervals!(dat4, [ec_constrained], [-0.005, 0.005])
        @test any(dat4.data.epoch_interval)  # Should find constrained sequences

        # Non-matching condition
        dat5 = EegFun._create_test_continuous_data_with_triggers()
        ec_nomatch = EegFun.EpochCondition(name = "nomatch", trigger_sequences = [[7, 7, 7]], reference_index = 1)
        EegFun.mark_epoch_intervals!(dat5, [ec_nomatch], [-0.005, 0.005])
        @test !any(dat5.data.epoch_interval)  # Should be all false
    end


    @testset "get_selected_epochs" begin
        dat = EegFun._create_test_continuous_data_with_triggers()
        win = (-0.01, 0.02)
        ec = EegFun.EpochCondition(name = "seq123", trigger_sequences = [[1, 2, 3]], reference_index = 2)
        eps = EegFun.extract_epochs(dat, 1, ec, win)

        # Test with simple function that selects all epochs
        all_selector = x -> trues(length(x))
        selected_all = EegFun.get_selected_epochs(eps, all_selector)
        @test selected_all == [1, 2, 3]  # Should have 3 epochs

        # Test with function that selects first epoch only (by supplying a booleans array of the same length)
        first_only = x -> [true, false, false]
        selected_first = EegFun.get_selected_epochs(eps, first_only)
        @test selected_first == [1]

        # Test with function that selects no epochs
        none_selector = x -> falses(length(x))
        selected_none = EegFun.get_selected_epochs(eps, none_selector)
        @test isempty(selected_none)

        # Test with DataFrame predicate: only keep epochs with positive time max
        df_selector = x -> [maximum(df.time) > 0 for df in x]
        selected_specific = EegFun.get_selected_epochs(eps, df_selector)
        @test selected_specific == [1, 2, 3]

        # Test with DataFrame predicate: only keep epochs where time is > 999 (false)
        impossible_selector = x -> [maximum(df.time) > 999 for df in x]
        selected_impossible = EegFun.get_selected_epochs(eps, impossible_selector)
        @test isempty(selected_impossible)
    end

    @testset "_validate_epoch_interval_params" begin
        dat = EegFun._create_test_continuous_data_with_triggers()

        # Valid parameters should not throw
        @test isnothing(EegFun._validate_epoch_interval_params(dat, [-0.1, 0.1]))

        # Invalid time interval length
        @test_throws EegFun.EegFunError EegFun._validate_epoch_interval_params(dat, [-0.1])
        @test_throws EegFun.EegFunError EegFun._validate_epoch_interval_params(dat, [-0.1, 0.0, 0.1])

        # Invalid time interval order
        @test_throws EegFun.EegFunError EegFun._validate_epoch_interval_params(dat, [0.1, -0.1])

        # Missing required columns
        df_no_triggers = DataFrame(time = [0.0, 0.1], A = [1.0, 2.0])
        layout = EegFun.Layout(DataFrame(label = [:A], inc = [0.0], azi = [0.0]), nothing, nothing, nothing)
        dat_no_triggers = EegFun.ContinuousData("test_data", df_no_triggers, layout, 1000, EegFun.AnalysisInfo())
        @test_throws EegFun.EegFunError EegFun._validate_epoch_interval_params(dat_no_triggers, [-0.1, 0.1])

        df_no_time = DataFrame(trigger = [0, 1], A = [1.0, 2.0])
        dat_no_time = EegFun.ContinuousData("test_data", df_no_time, layout, 1000, EegFun.AnalysisInfo())
        @test_throws EegFun.EegFunError EegFun._validate_epoch_interval_params(dat_no_time, [-0.1, 0.1])
    end

    @testset "edge cases and robustness" begin
        # Empty EpochData for get_selected_epochs
        layout = EegFun.Layout(DataFrame(label = [:A], inc = [0.0], azi = [0.0]), nothing, nothing, nothing)
        empty_epochs = EegFun.EpochData("test_data", 1, "condition_1", DataFrame[], layout, 1000, EegFun.AnalysisInfo())
        empty_selector = x -> trues(length(x))
        selected_empty = EegFun.get_selected_epochs(empty_epochs, empty_selector)
        @test isempty(selected_empty)

        # Very short time intervals for mark_epoch_intervals!
        dat = EegFun._create_test_continuous_data_with_triggers()
        EegFun.mark_epoch_intervals!(dat, [1], [-0.001, 0.001])  # 2ms window
        @test any(dat.data.epoch_interval)

        # Zero-width window
        dat2 = EegFun._create_test_continuous_data_with_triggers()
        EegFun.mark_epoch_intervals!(dat2, [1], [0.0, 0.0])
        @test any(dat2.data.epoch_interval)  # Should still mark the exact sample

        # Large time intervals (should not cause issues if within data bounds)
        dat3 = EegFun._create_test_continuous_data_with_triggers(n = 10000)  # Longer data
        EegFun.mark_epoch_intervals!(dat3, [1], [-0.05, 0.05])  # 100ms window
        @test any(dat3.data.epoch_interval)
    end

    @testset "additional edge cases and stress tests" begin
        # Test very large epochs (performance)
        dat_large = EegFun._create_test_continuous_data_with_triggers(n = 50000)  # 50s at 1kHz
        ec = EegFun.EpochCondition(name = "large", trigger_sequences = [[1, 2, 3]], reference_index = 2)
        large_epochs = EegFun.extract_epochs(dat_large, 1, ec, (-0.1, 0.1))
        @test EegFun.n_epochs(large_epochs) >= 1

        # Test averaging with single epoch
        single_epoch = EegFun.EpochData(
            large_epochs.file,
            large_epochs.condition,
            large_epochs.condition_name,
            [large_epochs.data[1]],
            large_epochs.layout,
            large_epochs.sample_rate,
            large_epochs.analysis_info,
        )
        erp_single = EegFun.average_epochs(single_epoch)
        @test erp_single isa EegFun.ErpData
        @test erp_single.n_epochs == 1

        # Test epoch extraction with very short windows
        dat_short = EegFun._create_test_continuous_data_with_triggers()
        short_epochs = EegFun.extract_epochs(dat_short, 1, ec, (-0.001, 0.001))  # 2ms window
        @test EegFun.n_epochs(short_epochs) >= 1
        @test all(epoch -> nrow(epoch) >= 1, short_epochs.data)  # At least one sample per epoch

        # Test with unsorted time vector (should fail validation)
        dat_unsorted = EegFun._create_test_continuous_data_with_triggers()
        dat_unsorted.data.time = reverse(dat_unsorted.data.time)
        @test_throws EegFun.EegFunError EegFun.mark_epoch_intervals!(dat_unsorted, [1], [-0.01, 0.01])

        # Test reject_epochs with non-boolean columns (should work but warn)
        dat_nonbool = EegFun._create_test_continuous_data_with_triggers()
        eps_nonbool = EegFun.extract_epochs(dat_nonbool, 1, ec, (-0.01, 0.02))
        # Add boolean columns (since any() requires boolean context)
        n_samples_1 = nrow(eps_nonbool.data[1])
        n_samples_2 = nrow(eps_nonbool.data[2])
        n_samples_3 = nrow(eps_nonbool.data[3])
        eps_nonbool.data[1][!, :bool_bad] = vcat([true], falses(n_samples_1 - 1))  # Boolean, one bad sample
        eps_nonbool.data[2][!, :bool_bad] = falses(n_samples_2)  # All good samples
        eps_nonbool.data[3][!, :bool_bad] = falses(n_samples_3)  # All good samples
        cleaned_nonbool = EegFun.reject_epochs(eps_nonbool, :bool_bad)
        @test EegFun.n_epochs(cleaned_nonbool) == 2  # One epoch should be removed

        # Test overlapping epoch intervals
        dat_overlap = EegFun._create_test_continuous_data_with_triggers()
        EegFun.mark_epoch_intervals!(dat_overlap, [1], [-0.01, 0.01], channel_out = :window1)
        EegFun.mark_epoch_intervals!(dat_overlap, [2], [-0.01, 0.01], channel_out = :window2)
        @test :window1 in propertynames(dat_overlap.data)
        @test :window2 in propertynames(dat_overlap.data)

        # Test get_selected_epochs with edge cases
        dat_edge = EegFun._create_test_continuous_data_with_triggers()
        eps_edge = EegFun.extract_epochs(dat_edge, 1, ec, (-0.01, 0.02))

        # Function that tries to access beyond the input range (should error)
        bad_selector = x -> x[end+1] > 0  # Tries to access beyond range
        @test_throws BoundsError EegFun.get_selected_epochs(eps_edge, bad_selector)

        # Test extract_epochs with reference_index at sequence boundary
        ec_boundary = EegFun.EpochCondition(name = "boundary", trigger_sequences = [[1, 2, 3]], reference_index = 3)  # Last element
        boundary_epochs = EegFun.extract_epochs(dat_edge, 1, ec_boundary, (-0.01, 0.01))
        @test EegFun.n_epochs(boundary_epochs) >= 1

        # Test timing constraints with very tight windows
        ec_tight = EegFun.EpochCondition(
            name = "tight",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            timing_pairs = [(1, 3)],
            min_interval = 0.0019,  # Very tight: exactly 2ms at 1kHz
            max_interval = 0.0021,
        )
        tight_epochs = EegFun.extract_epochs(dat_edge, 1, ec_tight, (-0.01, 0.01))
        @test EegFun.n_epochs(tight_epochs) >= 1
    end


    @testset "mark_epoch_intervals! edge cases and constraints" begin
        # Create test data with edge cases
        dat = EegFun._create_test_continuous_data(n_channels = 3, n = 1000, fs = 100)

        # Out-of-bounds reference indices - set up triggers near end of data
        # Add trigger sequence at position where reference will be out of bounds
        dat.data.trigger[998] = 1
        dat.data.trigger[999] = 2

        ec_oob = EegFun.EpochCondition(
            name = "out_of_bounds",
            trigger_sequences = [[1, 2]],
            reference_index = 2,  # Will point to index 999
        )
        # The reference index 999 exists, but when we try to mark a window around it,
        # some samples will be out of bounds. This tests the bounds check in _mark_windows_at_indices!
        # We expect Info log for successful marking (with some samples skipped)
        @test_logs match_mode = :any EegFun.mark_epoch_intervals!(dat, [ec_oob], [-0.1, 0.1], channel_out = :test_oob)

        # before constraint filtering - sequence exists but constraint fails
        dat2 = EegFun._create_test_continuous_data(n_channels = 2, n = 500, fs = 100)
        # Set up triggers: 1, 2, 3 (without trigger 99 after it)
        dat2.data.trigger[10] = 1
        dat2.data.trigger[11] = 2
        dat2.data.trigger[12] = 3
        # No trigger 99 anywhere in the data

        ec_before = EegFun.EpochCondition(
            name = "before_constraint",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            mask_after_trigger = 99,  # Require trigger 99 AFTER the sequence - it doesn't exist
        )
        # When mask_after_trigger = 99 is absent from data, no filtering occurs — sequences are kept and marked
        @test_logs (:info,) match_mode = :any EegFun.mark_epoch_intervals!(dat2, [ec_before], [-0.1, 0.1], channel_out = :test_before)
        @test any(dat2.data.test_before)  # Samples are marked because absent trigger = no filtering

        # Timing constraints with various edge cases 
        dat3 = EegFun._create_test_continuous_data(n_channels = 2, n = 500, fs = 1000)
        # Set up triggers with specific timing
        dat3.data.trigger[100] = 1
        dat3.data.trigger[101] = 2  # 1ms apart
        dat3.data.trigger[102] = 3  # 2ms from start

        ec_timing = EegFun.EpochCondition(
            name = "tight_timing",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            timing_pairs = [(1, 3)],
            min_interval = 0.010,  # Require 10ms+ between indices 1 and 3
            max_interval = 0.020,   # But less than 20ms
        )
        # Should filter out sequences that don't meet timing 
        @test_logs (:warn,) match_mode = :any EegFun.mark_epoch_intervals!(dat3, [ec_timing], [-0.01, 0.01], channel_out = :test_timing)

        # Reference index out of bounds warning - sequence exists but reference is beyond length
        dat4 = EegFun._create_test_continuous_data(n_channels = 2, n = 100, fs = 100)
        dat4.data.trigger[10] = 1
        dat4.data.trigger[11] = 2
        dat4.data.trigger[12] = 3

        ec_ref_oob = EegFun.EpochCondition(
            name = "ref_out_of_bounds",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 95,  # seq_start=10, ref_idx = 10 + 94 = 104 > 100 (out of bounds!)
        )
        # Should warn about reference index out of bounds
        @test_logs (:warn,) match_mode = :any EegFun.mark_epoch_intervals!(dat4, [ec_ref_oob], [-0.01, 0.01], channel_out = :test_ref_oob)
    end
    @testset "extract_epochs constraint error messages" begin
        dat = EegFun._create_test_continuous_data_with_triggers()

        # mask_before_trigger = 999: trigger 999 absent means no masking occurs - all sequences match, no exception
        ec_after_only = EegFun.EpochCondition(
            name = "after_only",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            mask_before_trigger = 999,  # Trigger that doesn't exist - no masking applied
        )
        result_after_only = EegFun.extract_epochs(dat, 1, ec_after_only, (-0.1, 0.1))
        @test EegFun.n_epochs(result_after_only) >= 1  # All sequences survive since 999 is never found

        # mask_after_trigger = 999: same behaviour - absent trigger causes no filtering
        ec_before_only = EegFun.EpochCondition(
            name = "before_only",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            mask_after_trigger = 999,  # Trigger that doesn't exist - no masking applied
        )
        result_before_only = EegFun.extract_epochs(dat, 1, ec_before_only, (-0.1, 0.1))
        @test EegFun.n_epochs(result_before_only) >= 1  # All sequences survive since 999 is never found

        # Test with valid sequence but failing timing constraints
        dat_timing = EegFun._create_test_continuous_data(n_channels = 2, n = 500, fs = 1000)
        dat_timing.data.trigger[100] = 1
        dat_timing.data.trigger[101] = 2
        dat_timing.data.trigger[102] = 3

        ec_strict_timing = EegFun.EpochCondition(
            name = "strict_timing",
            trigger_sequences = [[1, 2, 3]],
            reference_index = 2,
            timing_pairs = [(1, 3)],
            min_interval = 1.0,  # Require 1 second (way more than 2ms)
            max_interval = 2.0,
        )
        @test_throws Exception EegFun.extract_epochs(dat_timing, 1, ec_strict_timing, (-0.01, 0.01))
    end
    @testset "Batch Average Epochs" begin
        isdefined(@__MODULE__, :run_batch_jld2_contract_tests!) ||
            Base.include(@__MODULE__, joinpath(pkgdir(EegFun), "test", "tests", "test_helpers.jl"))

        run_batch_jld2_contract_tests!(
            (pat; kwargs...) -> EegFun.average_epochs(pat; kwargs...);
            make_data = _ -> EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 5),
            pattern = "epochs_unrejected",
            out_filename = p -> "$(p)_erps_unrejected.jld2",
            log_file = "average_epochs.log",
            log_snippets = ["Batch epoch averaging started at", "average_epochs", "epochs_unrejected"],
        )

        mktempdir() do test_dir
            orig = EegFun._create_test_epoch_data_vector(conditions = 1:2, n_epochs = 5)
            jldsave(joinpath(test_dir, "1_epochs_unrejected.jld2"); data = orig)
            jldsave(joinpath(test_dir, "2_epochs_uncorrected.jld2"); data = orig)

            # Invalid pattern (missing "epochs") & pattern matching ("epochs" matches both files)
            @test_throws Exception EegFun.average_epochs("erps_unrejected"; input_dir = test_dir)
            pat_out = joinpath(test_dir, "pat_all")
            @test EegFun.average_epochs("epochs"; input_dir = test_dir, output_dir = pat_out).success == 2
            @test isfile(joinpath(pat_out, "1_erps_unrejected.jld2")) && isfile(joinpath(pat_out, "2_erps_uncorrected.jld2"))

            # Metadata, layout, sample_rate, n_epochs & math verification
            erps = load(joinpath(pat_out, "1_erps_unrejected.jld2"), "data")
            @test [e.condition for e in erps] == [1, 2]
            @test [e.n_epochs for e in erps] == [5, 5]
            @test erps[1].layout.data == orig[1].layout.data && erps[1].sample_rate == orig[1].sample_rate
            @test erps[1].data.time ≈ orig[1].data[1].time
            @test erps[1].data.Ch1 ≈ mean([df.Ch1 for df in orig[1].data])

            # Variable epoch counts across conditions & single-epoch identity
            ep_c1 = EegFun._create_test_epoch_data(condition = 1, n_epochs = 3)
            ep_c2 = EegFun._create_test_epoch_data(condition = 2, n_epochs = 7)
            jldsave(joinpath(test_dir, "1_epochs_var.jld2"); data = [ep_c1, ep_c2])
            var_out = joinpath(test_dir, "var_out")
            @test EegFun.average_epochs("epochs_var"; input_dir = test_dir, output_dir = var_out).success == 1
            @test [e.n_epochs for e in load(joinpath(var_out, "1_erps_var.jld2"), "data")] == [3, 7]

            ep_1 = EegFun._create_test_epoch_data(condition = 1, n_epochs = 1)
            jldsave(joinpath(test_dir, "1_epochs_single.jld2"); data = [ep_1])
            s_out = joinpath(test_dir, "s_out")
            @test EegFun.average_epochs("epochs_single"; input_dir = test_dir, output_dir = s_out).success == 1
            @test load(joinpath(s_out, "1_erps_single.jld2"), "data")[1].data.Ch1 ≈ ep_1.data[1].Ch1

            # Empty epochs vector triggers graceful batch error
            empty_ep = EegFun.EpochData("test_data", 1, "condition_1", DataFrame[], orig[1].layout, 256, EegFun.AnalysisInfo())
            jldsave(joinpath(test_dir, "1_epochs_empty.jld2"); data = [empty_ep])
            res_emp = EegFun.average_epochs("epochs_empty"; input_dir = test_dir, output_dir = joinpath(test_dir, "emp_out"))
            @test res_emp.success == 0 && res_emp.errors == 1
        end
    end

    # =============================================================================
    # ARTIFACT DETECTION TESTS
    # =============================================================================

    # Helper function to create test epoched data with varying artifact levels

    @testset "Artifact Detection" begin
        @testset "Basic detection and rejection" begin
            epoch_data, bad_indices = EegFun._create_test_epoch_data_with_artifacts(
                participant = 1,
                condition = 1,
                n_epochs = 3,
                n_timepoints = 100,
                n_channels = 3,
                n_bad_epochs = 3,
            )
            original_n_epochs = length(epoch_data.data)

            # Apply detection and rejection
            rejection_info = EegFun.detect_bad_epochs_automatic(epoch_data, z_criterion = 2.0)
            clean_data = EegFun.reject_epochs(epoch_data, rejection_info)

            # Check that original data is unchanged
            @test length(epoch_data.data) == original_n_epochs

            # Check that some epochs were rejected
            @test length(clean_data.data) < original_n_epochs
            @test length(clean_data.data) == rejection_info.info.n - length(unique([r.epoch for r in rejection_info.rejected]))
            @test length(rejection_info.rejected) > 0
        end

        @testset "In-place rejection" begin
            epoch_data, bad_indices = EegFun._create_test_epoch_data_with_artifacts(
                participant = 1,
                condition = 1,
                n_epochs = 3,
                n_timepoints = 100,
                n_channels = 3,
                n_bad_epochs = 3,
            )
            original_n_epochs = length(epoch_data.data)

            # Apply detection and rejection in-place
            rejection_info = EegFun.detect_bad_epochs_automatic(epoch_data, z_criterion = 2.0)
            EegFun.reject_epochs!(epoch_data, rejection_info)

            # Check that data was modified
            @test length(epoch_data.data) < original_n_epochs
            @test length(epoch_data.data) == rejection_info.info.n - length(unique([r.epoch for r in rejection_info.rejected]))
        end

        @testset "Different z-criteria" begin
            epoch_data, bad_indices = EegFun._create_test_epoch_data_with_artifacts(
                participant = 1,
                condition = 1,
                n_epochs = 3,
                n_timepoints = 100,
                n_channels = 3,
                n_bad_epochs = 3,
            )

            # Test different criteria
            rejection_info_aggressive = EegFun.detect_bad_epochs_automatic(epoch_data, z_criterion = 1.5)
            rejection_info_conservative = EegFun.detect_bad_epochs_automatic(epoch_data, z_criterion = 3.0)

            # More aggressive should reject more epochs
            @test length(rejection_info_aggressive.rejected) >= length(rejection_info_conservative.rejected)
        end

        @testset "EpochRejectionInfo structure" begin
            epoch_data, bad_indices = EegFun._create_test_epoch_data_with_artifacts(
                participant = 1,
                condition = 1,
                n_epochs = 20,
                n_timepoints = 100,
                n_channels = 3,
                n_bad_epochs = 3,
            )
            rejection_info = EegFun.detect_bad_epochs_automatic(epoch_data, z_criterion = 2.0)

            # Check structure
            @test rejection_info isa EegFun.EpochRejectionInfo
            @test rejection_info.info.n == length(epoch_data.data)
            # n_artifacts now counts total artifacts (all channel/epoch combinations), rejected contains unique rejections
            unique_rejected = length(unique([r.epoch for r in rejection_info.rejected]))
            @test rejection_info.n_artifacts >= unique_rejected  # n_artifacts should be >= unique epochs (can be more due to multiple channels)
            @test length(rejection_info.rejected) >= 0
        end

        @testset "Error handling" begin
            # Test with empty data
            empty_epochs = EegFun.EpochData(
                "test_data",
                1,
                "condition_1",
                DataFrame[],
                EegFun.Layout(DataFrame(label = [:ch1], x = [0], y = [0], z = [0]), nothing, nothing, nothing),
                1000,
                EegFun.AnalysisInfo(),
            )
            @test_throws Exception EegFun.detect_bad_epochs_automatic(empty_epochs, z_criterion = 2.0)

            # Test with invalid z-criterion
            epoch_data, _ = EegFun._create_test_epoch_data_with_artifacts(
                participant = 1,
                condition = 1,
                n_epochs = 5,
                n_timepoints = 50,
                n_channels = 2,
            )
            @test_throws Exception EegFun.detect_bad_epochs_automatic(epoch_data, z_criterion = -1.0)
        end
    end

    @testset "allcomb utility" begin
        # Test basic numeric sequences with ranges
        res = EegFun.allcomb([1, 10], [1:10])
        @test res isa Vector{Vector{Union{Int,Symbol,UnitRange{Int},Vector{Int}}}}
        @test length(res) == 20
        @test res[1] == [1, 1]
        @test res[2] == [10, 1]
        @test res[19] == [1, 10]
        @test res[20] == [10, 10]

        # Test with multiple types including symbol
        res2 = EegFun.allcomb(101, :any, 103)
        @test length(res2) == 1
        @test res2[1] == [101, :any, 103]

        # Test with multiple mixed iterables
        res3 = EegFun.allcomb([31, 39], 51:54, 101)
        @test length(res3) == 8
        @test res3[1] == [31, 51, 101]
        @test res3[2] == [39, 51, 101]
        @test res3[7] == [31, 54, 101]
        @test res3[8] == [39, 54, 101]

        # Test with nested array match
        res4 = EegFun.allcomb([[101, 103]], 200)
        @test length(res4) == 1
        @test res4[1] == [[101, 103], 200]
    end

    @testset "Signed offsets, non-zero start time, metadata column order, and reject_epochs!" begin
        # 1. Windows not crossing 0.0: post-only (0.2, 0.8) and pre-only (-0.8, -0.2), plus time[1] != 0.0
        fs = 100
        n_samp = 500
        # Start recording at t = 10.0s instead of 0.0s
        t_vec = 10.0 .+ collect(0:(n_samp-1)) ./ fs
        trig = zeros(Int, n_samp)
        trig[201] = 1 # trigger at t = 12.0s (200 samples after start)
        df_offset = DataFrame(
            time = t_vec,
            sample = 1:n_samp,
            trigger = trig,
            block_id = fill(7, n_samp),
            Ch1 = collect(1.0:n_samp),
            Ch2 = collect(1.0:n_samp) .* 2.0,
        )
        lay_offset = EegFun.Layout(DataFrame(label = [:Ch1, :Ch2], inc = [0.0, 0.0], azi = [0.0, 0.0]), nothing, nothing, nothing)
        # Note: block_id is an extra non-EEG column; test standard 3 meta cols vs fewer/more meta cols
        cont_offset = EegFun.ContinuousData("offset_test", df_offset, lay_offset, fs, EegFun.AnalysisInfo())
        ec_single = EegFun.EpochCondition(name = "stim", trigger_sequences = [[1]], reference_index = 1)

        ep_post = EegFun.extract_epochs(cont_offset, 1, ec_single, (0.2, 0.8))
        @test EegFun.n_epochs(ep_post) == 1
        @test ep_post.data[1].time[1] ≈ 0.2 atol = 1e-9
        @test ep_post.data[1].time[end] ≈ 0.8 atol = 1e-9
        @test nrow(ep_post.data[1]) == 61
        @test ep_post.data[1].Ch1[1] == 221.0 # index 201 + 20

        ep_pre = EegFun.extract_epochs(cont_offset, 1, ec_single, (-0.8, -0.2))
        @test EegFun.n_epochs(ep_pre) == 1
        @test ep_pre.data[1].time[1] ≈ -0.8 atol = 1e-9
        @test ep_pre.data[1].time[end] ≈ -0.2 atol = 1e-9
        @test nrow(ep_pre.data[1]) == 61
        @test ep_pre.data[1].Ch1[1] == 121.0 # index 201 - 80

        # 2. :epoch placement after length(meta_labels(dat)) (not hardcoded col 4 when e.g. only :time and :trigger exist)
        df_2meta = DataFrame(time = t_vec, trigger = trig, Ch1 = collect(1.0:n_samp), Ch2 = collect(1.0:n_samp))
        cont_2meta = EegFun.ContinuousData("meta2", df_2meta, lay_offset, fs, EegFun.AnalysisInfo())
        ep_2meta = EegFun.extract_epochs(cont_2meta, 1, ec_single, (-0.1, 0.1))
        @test propertynames(ep_2meta.data[1])[1:3] == [:time, :trigger, :epoch]

        # 3. reject_epochs! with Symbol / Vector{Symbol} flag columns and Vector{EpochData}
        ep_flag = EegFun._create_test_epoch_data(n = 50, n_epochs = 4, n_channels = 2)
        for (idx, df) in enumerate(ep_flag.data)
            df[!, :bad_a] = fill(idx == 2, nrow(df))
            df[!, :bad_b] = fill(idx == 4, nrow(df))
        end
        ep_flag_single = copy(ep_flag)
        EegFun.reject_epochs!(ep_flag_single, :bad_a)
        @test EegFun.n_epochs(ep_flag_single) == 3

        ep_flag_multi = copy(ep_flag)
        EegFun.reject_epochs!(ep_flag_multi, [:bad_a, :bad_b])
        @test EegFun.n_epochs(ep_flag_multi) == 2

        # Vector{EpochData} with Vector{EpochRejectionInfo} and with Symbol flag
        ep_v1, _ = EegFun._create_test_epoch_data_with_artifacts(condition = 1, n_epochs = 5, n_bad_epochs = 1)
        ep_v2, _ = EegFun._create_test_epoch_data_with_artifacts(condition = 2, n_epochs = 5, n_bad_epochs = 1)
        vec_ep = [ep_v1, ep_v2]
        rejs = EegFun.detect_bad_epochs_automatic(vec_ep, z_criterion = 2.0)
        expected_v = EegFun.reject_epochs(vec_ep, rejs)
        EegFun.reject_epochs!(vec_ep, rejs)
        @test length.(getfield.(vec_ep, :data)) == length.(getfield.(expected_v, :data))

        vec_flag = [copy(ep_flag), copy(ep_flag)]
        EegFun.reject_epochs!(vec_flag, :bad_a)
        @test all(EegFun.n_epochs(d) == 3 for d in vec_flag)

        # 4. log_epochs_table with 1 argument (4 columns) and 2 arguments (6 columns)
        df_log1 = EegFun.log_epochs_table(vec_ep)
        @test ncol(df_log1) == 4
        df_log2 = EegFun.log_epochs_table(vec_ep, vec_ep)
        @test ncol(df_log2) == 6
    end

    @testset "Chronological :trial, attach_metadata(!), and covariate preservation (A2)" begin
        n_s = 200
        fs_a2 = 100
        trig = zeros(Int, n_s)
        # Trial 1 at sample 3 (out of bounds for -0.05s = -5 samples!), Trials 2..5 interleaved across conds 1 & 2
        trig[3] = 10
        trig[30] = 20
        trig[70] = 10
        trig[110] = 20
        trig[150] = 10
        df_c = DataFrame(time = collect(0:(n_s-1)) ./ fs_a2, sample = collect(1:n_s), trigger = trig, Cz = randn(n_s), Pz = randn(n_s))
        lay_c = EegFun.Layout(DataFrame(label = [:Cz, :Pz], inc = [0.0, 30.0], azi = [0.0, 0.0]), nothing, nothing, nothing)
        cont = EegFun.ContinuousData("sub01", df_c, lay_c, fs_a2, EegFun.AnalysisInfo(sample_rate = fs_a2))

        conds =
            [EegFun.EpochCondition(name = "c1", trigger_sequences = [[10]]), EegFun.EpochCondition(name = "c2", trigger_sequences = [[20]])]
        eps = EegFun.extract_epochs(cont, conds, (-0.05, 0.1))

        # Trial 1 (sample 3) was skipped out-of-bounds, yet chronological trial numbers 2..5 stay aligned with 5-row behavioral log!
        @test [df[1, :trial] for df in eps[1].data] == [3, 5]
        @test [df[1, :trial] for df in eps[2].data] == [2, 4]

        # Positional join (no :trial column in behavioral CSV — matched via 1-based :trial index!)
        beh_pos = DataFrame(rt = [0.41, 0.52, 0.63, 0.48, 0.59], item_id = ["w1", "w2", "w3", "w4", "w5"], accuracy = [1, 1, 0, 1, 1])
        eps_with_meta = EegFun.attach_metadata(eps, beh_pos)
        @test !hasproperty(eps[1].data[1], :rt) # non-mutating copy
        @test [df[1, :rt] for df in eps_with_meta[1].data] == [0.63, 0.59]
        @test [df[1, :item_id] for df in eps_with_meta[2].data] == ["w2", "w4"]

        # Keyed join on :trial (even with missing rows)
        beh_keyed = DataFrame(trial = [2, 3, 5], congruency = ["cong", "incong", "cong"], custom_score = [1.5, 2.5, 3.5])
        EegFun.attach_metadata!(eps_with_meta, beh_keyed; on = :trial)
        @test eps_with_meta[1].data[1][1, :congruency] == "incong"
        @test ismissing(eps_with_meta[2].data[2][1, :congruency])

        # Subset (include_extra = false) preserves :trial and all behavioral covariates
        sub_eps = EegFun.subset(eps_with_meta; channel_selection = EegFun.channels([:Cz]))
        @test Set([:trial, :rt, :item_id, :accuracy, :congruency, :custom_score]) ⊆ Set(EegFun.meta_labels(sub_eps[1]))
        @test EegFun.channel_labels(sub_eps[1]) == [:Cz]
        @test hasproperty(sub_eps[1].data[1], :rt) && hasproperty(sub_eps[1].data[1], :item_id)

        # average_epochs excludes behavioral covariates (:rt, :accuracy, :custom_score, :trial) from EEG channels
        erps_avg = EegFun.average_epochs(eps_with_meta)
        @test EegFun.channel_labels(erps_avg[1]) == [:Cz, :Pz]
        @test isempty(intersect(propertynames(erps_avg[1].data), [:rt, :accuracy, :custom_score, :trial]))

        # erp_measurements(epochs) carries :trial and covariates into single-trial output table
        meas_ep = EegFun.erp_measurements(eps_with_meta, "mean_amplitude"; analysis_interval = (0.0, 0.1))
        @test hasproperty(meas_ep.data, :trial) && hasproperty(meas_ep.data, :rt) && hasproperty(meas_ep.data, :item_id)
        @test nrow(meas_ep.data) == 4
    end

end
