# Tests for channel, sample, time-interval, epoch, and condition subsetting.

using Test
using JLD2
using EegFun
using DataFrames

@testset "Subsetting functions" begin

    @testset "subset with interval_selection" begin
        # Create test ERP data
        erp = EegFun._create_test_erp_data()

        # Test interval_selection with tuple
        @testset "Tuple interval" begin
            result = EegFun.subset(erp, interval_selection = (0.1, 0.3))
            @test nrow(result.data) < nrow(erp.data)
            @test all(0.1 .<= result.data.time .<= 0.3)
        end

        # Test interval_selection with nothing (all samples)
        @testset "Nothing interval (all samples)" begin
            result = EegFun.subset(erp, interval_selection = nothing)
            @test nrow(result.data) == nrow(erp.data)
        end

        # Test interval_selection with Tuple
        @testset "Tuple" begin
            interval = (0.2, 0.4)
            result = EegFun.subset(erp, interval_selection = interval)
            @test nrow(result.data) < nrow(erp.data)
            @test all(0.2 .<= result.data.time .<= 0.4)
        end
    end

    @testset "subset with sample_selection" begin
        erp = EegFun._create_test_erp_data()

        # Test sample_selection with predicate function
        @testset "Predicate function" begin
            result = EegFun.subset(erp, sample_selection = x -> x.time .>= 0.2)
            @test nrow(result.data) < nrow(erp.data)
            @test all(result.data.time .>= 0.2)
        end

        # Test sample_selection with samples() helper
        @testset "samples() helper with column" begin
            erp = EegFun._create_test_erp_data()
            # Use column-based filtering (samples() is for boolean predicates, not time)
            result = EegFun.subset(erp, sample_selection = x -> x.time .>= 0.1 .&& x.time .<= 0.3)
            @test nrow(result.data) < nrow(erp.data)
            @test all(0.1 .<= result.data.time .<= 0.3)
        end
    end

    @testset "Combining sample_selection and interval_selection" begin
        erp = EegFun._create_test_erp_data()

        # Both should work together with AND logic
        @testset "Both parameters together" begin
            # interval_selection: 0.1-0.5, sample_selection: >= 0.3
            # Result should be intersection: 0.3-0.5
            result = EegFun.subset(erp, interval_selection = (0.1, 0.5), sample_selection = x -> x.time .>= 0.3)
            @test nrow(result.data) < nrow(erp.data)
            @test all(result.data.time .>= 0.3)
            @test all(result.data.time .<= 0.5)
        end

        # Verify non-overlapping selections return empty
        @testset "Non-overlapping selections" begin
            result = EegFun.subset(erp, interval_selection = (0.1, 0.2), sample_selection = x -> x.time .>= 0.8)
            @test nrow(result.data) == 0
        end
    end

    @testset "subset with different data types" begin
        @testset "ErpData" begin
            erp = EegFun._create_test_erp_data()
            result = EegFun.subset(erp, interval_selection = (0.2, 0.4))
            @test result isa EegFun.ErpData
            @test nrow(result.data) < nrow(erp.data)
            @test all(0.2 .<= result.data.time .<= 0.4)
        end

        @testset "EpochData" begin
            epochs = EegFun._create_test_epoch_data()

            # Test interval_selection
            @testset "Interval selection" begin
                result = EegFun.subset(epochs, interval_selection = (0.1, 0.3))
                @test result isa EegFun.EpochData
                @test all(df -> nrow(df) < nrow(epochs.data[1]), result.data)
                @test all(df -> all(0.1 .<= df.time .<= 0.3), result.data)
            end

            # Test channel selection with epochs
            @testset "Channel and interval selection" begin
                result = EegFun.subset(epochs, channel_selection = EegFun.channels([:Ch1]), interval_selection = (0.0, 0.5))
                @test result isa EegFun.EpochData
                # Check only Ch1 remains in all epochs
                for df in result.data
                    channel_cols = names(df)[occursin.(r"^Ch[0-9]+$", names(df))]
                    @test length(channel_cols) == 1
                    @test "Ch1" in channel_cols
                end
            end

            # Test combining both selections
            @testset "Combined selections" begin
                result = EegFun.subset(epochs, interval_selection = (0.1, 0.8), sample_selection = x -> x.time .< 0.5)
                @test result isa EegFun.EpochData
                @test all(df -> all(df.time .>= 0.1) && all(df.time .< 0.5), result.data)
            end

            @testset "Epoch selection" begin
                # Index-based selection
                result_idx = EegFun.subset(epochs, epoch_selection = EegFun.epochs([1]))
                @test length(result_idx.data) == 1

                # Predicate-based selection over DataFrames
                # Suppose we want to only keep epochs that actually have rows
                result_pred = EegFun.subset(epochs, epoch_selection = EegFun.epochs(df -> nrow(df) > 0))
                @test length(result_pred.data) == length(epochs.data)

                # Predicate that removes all
                result_pred_empty = EegFun.subset(epochs, epoch_selection = EegFun.epochs(df -> nrow(df) > 100000))
                @test length(result_pred_empty.data) == 0
            end
        end

        @testset "ContinuousData" begin
            continuous = EegFun._create_test_continuous_data()

            # Test interval_selection
            @testset "Interval selection" begin
                result = EegFun.subset(continuous, interval_selection = (1.0, 2.0))
                @test result isa EegFun.ContinuousData
                @test nrow(result.data) < nrow(continuous.data)
                @test all(1.0 .<= result.data.time .<= 2.0)
            end

            # Test channel selection
            @testset "Channel selection" begin
                result = EegFun.subset(continuous, channel_selection = EegFun.channels([:Ch1, :Ch2]))
                @test result isa EegFun.ContinuousData
                channel_cols = names(result.data)[occursin.(r"^Ch[0-9]+$", names(result.data))]
                @test length(channel_cols) == 2
                @test "Ch1" in channel_cols
                @test "Ch2" in channel_cols
            end

            # Test combining both selections
            @testset "Combined selections" begin
                result = EegFun.subset(continuous, channel_selection = EegFun.channels([:Ch1]), interval_selection = (2.0, 4.0))
                @test result isa EegFun.ContinuousData
                @test all(2.0 .<= result.data.time .<= 4.0)
                channel_cols = names(result.data)[occursin.(r"^Ch[0-9]+$", names(result.data))]
                @test length(channel_cols) == 1
            end

            # Test sample_selection with continuous data
            @testset "Sample selection predicate" begin
                result = EegFun.subset(continuous, sample_selection = x -> x.time .>= 3.0)
                @test result isa EegFun.ContinuousData
                @test all(result.data.time .>= 3.0)
            end
        end

        @testset "TimeFreqData" begin
            tf = EegFun._create_test_tf_data(n_channels = 3)

            @testset "Channel selection" begin
                result = EegFun.subset(tf, channel_selection = EegFun.channels([:Ch1]))
                @test result isa EegFun.TimeFreqData
                # Both power and phase should be subset
                power_chs = names(result.data_power)[occursin.(r"^Ch[0-9]+$", names(result.data_power))]
                phase_chs = names(result.data_phase)[occursin.(r"^Ch[0-9]+$", names(result.data_phase))]
                @test length(power_chs) == 1
                @test "Ch1" in power_chs
                @test power_chs == phase_chs
            end

            @testset "Power and phase consistency" begin
                result = EegFun.subset(tf, channel_selection = EegFun.channels([:Ch1, :Ch2]))
                # Same number of rows in both
                @test nrow(result.data_power) == nrow(result.data_phase)
                # Same columns in both
                @test names(result.data_power) == names(result.data_phase)
            end

            @testset "Defaults (all data)" begin
                result = EegFun.subset(tf)
                @test nrow(result.data_power) == nrow(tf.data_power)
                @test nrow(result.data_phase) == nrow(tf.data_phase)
            end
        end

        @testset "Vector{TimeFreqData}" begin
            tfs = [
                EegFun._create_test_tf_data(condition = 1),
                EegFun._create_test_tf_data(condition = 2),
                EegFun._create_test_tf_data(condition = 3),
            ]

            @testset "Condition selection" begin
                result = EegFun.subset(tfs, condition_selection = EegFun.conditions([1, 2]))
                @test length(result) == 2
                @test all(r -> r isa EegFun.TimeFreqData, result)
            end

            @testset "Channel selection on vector" begin
                result = EegFun.subset(tfs, channel_selection = EegFun.channels([:Ch1]))
                @test length(result) == 3
                for r in result
                    power_chs = names(r.data_power)[occursin.(r"^Ch[0-9]+$", names(r.data_power))]
                    @test length(power_chs) == 1
                end
            end
        end
    end

    @testset "subset with channel_selection" begin
        erp = EegFun._create_test_erp_data()

        @testset "Channel and interval selection" begin
            result = EegFun.subset(erp, channel_selection = EegFun.channels([:Ch1, :Ch2]), interval_selection = (0.1, 0.3))

            # Check channels
            channel_cols = names(result.data)[occursin.(r"^Ch[0-9]+$", names(result.data))]
            @test length(channel_cols) == 2
            @test "Ch1" in channel_cols
            @test "Ch2" in channel_cols

            # Check time
            @test all(0.1 .<= result.data.time .<= 0.3)
        end
    end

    @testset "Edge cases" begin
        erp = EegFun._create_test_erp_data()

        @testset "Empty interval" begin
            # Interval outside data range
            result = EegFun.subset(erp, interval_selection = (10.0, 20.0))
            @test nrow(result.data) == 0
        end

        @testset "Single sample interval" begin
            time_points = erp.data.time
            single_time = time_points[1]
            result = EegFun.subset(erp, interval_selection = (single_time, single_time))
            @test nrow(result.data) >= 1  # At least the matching point
        end

        @testset "Defaults (all data)" begin
            result = EegFun.subset(erp)
            @test nrow(result.data) == nrow(erp.data)
        end
    end

    @testset "times() helper function" begin
        @testset "times() returns AllSelection" begin
            @test EegFun.times() isa EegFun.AllSelection
        end

        @testset "times(start, stop) returns TimeSelection" begin
            sel = EegFun.times(0.1, 0.5)
            @test sel isa EegFun.TimeSelection
            @test sel.start == 0.1
            @test sel.stop == 0.5
        end

        @testset "times(tuple) returns TimeSelection" begin
            sel = EegFun.times((0.2, 0.6))
            @test sel isa EegFun.TimeSelection
            @test sel.start == 0.2
            @test sel.stop == 0.6
        end

        @testset "times(Tuple) maps to TimeSelection" begin
            interval = (0.3, 0.7)
            sel = EegFun.times(interval)
            @test sel isa EegFun.TimeSelection
            @test sel.start == 0.3
            @test sel.stop == 0.7
        end
    end

    @testset "Ergonomic selectors" begin
        erp = EegFun._create_test_erp_data(n_channels = 4)
        epochs = EegFun._create_test_epoch_data(n_epochs = 4, n_channels = 4)
        erp_vec = [
            EegFun._create_test_erp_data(condition = 1),
            EegFun._create_test_erp_data(condition = 2),
            EegFun._create_test_erp_data(condition = 3),
        ]

        @testset "Single Symbol channel" begin
            res = EegFun.subset(erp, channel_selection = :Ch1)
            chs = names(res.data)[occursin.(r"^Ch[0-9]+$", names(res.data))]
            @test chs == ["Ch1"]
        end

        @testset "Vector{Symbol} channels" begin
            res = EegFun.subset(erp, channel_selection = [:Ch1, :Ch2])
            chs = names(res.data)[occursin.(r"^Ch[0-9]+$", names(res.data))]
            @test chs == ["Ch1", "Ch2"]
        end

        @testset "Vector{String} channels" begin
            res = EegFun.subset(erp, channel_selection = ["Ch1", "Ch2"])
            chs = names(res.data)[occursin.(r"^Ch[0-9]+$", names(res.data))]
            @test chs == ["Ch1", "Ch2"]
        end

        @testset "Single String channel" begin
            res = EegFun.subset(erp, channel_selection = "Ch2")
            chs = names(res.data)[occursin.(r"^Ch[0-9]+$", names(res.data))]
            @test chs == ["Ch2"]
        end

        @testset "Range and Colon channels" begin
            res_range = EegFun.subset(erp, channel_selection = 1:2)
            chs_range = names(res_range.data)[occursin.(r"^Ch[0-9]+$", names(res_range.data))]
            @test chs_range == ["Ch1", "Ch2"]

            res_colon = EegFun.subset(erp, channel_selection = :)
            chs_colon = names(res_colon.data)[occursin.(r"^Ch[0-9]+$", names(res_colon.data))]
            @test length(chs_colon) == 4
        end

        @testset "channels() with Strings" begin
            @test EegFun.channels("Ch1") isa Function
            @test EegFun.channels(["Ch1", "Ch2"]) isa Function
            res = EegFun.subset(erp, channel_selection = EegFun.channels(["Ch1", "Ch3"]))
            chs = names(res.data)[occursin.(r"^Ch[0-9]+$", names(res.data))]
            @test chs == ["Ch1", "Ch3"]
        end

        @testset "channels_not with String and Vectors" begin
            res = EegFun.subset(erp, channel_selection = EegFun.channels_not("Ch1"))
            chs = names(res.data)[occursin.(r"^Ch[0-9]+$", names(res.data))]
            @test "Ch1" ∉ chs
            @test "Ch2" in chs

            res2 = EegFun.subset(erp, channel_selection = EegFun.channels_not(["Ch1", "Ch2"]))
            chs2 = names(res2.data)[occursin.(r"^Ch[0-9]+$", names(res2.data))]
            @test "Ch1" ∉ chs2 && "Ch2" ∉ chs2
            @test "Ch3" in chs2
        end

        @testset "Condition selection ergonomics" begin
            res_single = EegFun.subset(erp_vec, condition_selection = 1)
            @test length(res_single) == 1
            @test res_single[1].condition == 1

            res_vec = EegFun.subset(erp_vec, condition_selection = [1, 3])
            @test length(res_vec) == 2
            @test [r.condition for r in res_vec] == [1, 3]

            res_range = EegFun.subset(erp_vec, condition_selection = 2:3)
            @test length(res_range) == 2
            @test [r.condition for r in res_range] == [2, 3]
        end

        @testset "Epoch selection ergonomics" begin
            res_single = EegFun.subset(epochs, epoch_selection = 2)
            @test length(res_single.data) == 1

            res_vec = EegFun.subset(epochs, epoch_selection = [1, 3])
            @test length(res_vec.data) == 2

            res_range = EegFun.subset(epochs, epoch_selection = 2:4)
            @test length(res_range.data) == 3
        end

        @testset "Interval vector ergonomics" begin
            res_interval = EegFun.subset(erp, interval_selection = [-0.2, 0.2])
            @test minimum(res_interval.data.time) >= -0.2
            @test maximum(res_interval.data.time) <= 0.2
        end

        @testset "Selector function helpers with ranges and variadic arguments" begin
            # channels
            fn_ch_range = EegFun.channels(1:2)
            @test fn_ch_range([10, 20, 30]) == [true, true, false]
            fn_ch_vec_range = EegFun.channels([1:1, 3:3])
            @test fn_ch_vec_range([10, 20, 30]) == [true, false, true]

            # participants
            fn_p_all = EegFun.participants()
            @test fn_p_all([1, 2, 3]) == [true, true, true]
            fn_p_range = EegFun.participants(1:2)
            @test fn_p_range([1, 2, 3]) == [true, true, false]
            fn_p_vec_range = EegFun.participants([1:1, 3:3])
            @test fn_p_vec_range([1, 2, 3]) == [true, false, true]
            fn_p_var = EegFun.participants(1, 3)
            @test fn_p_var([1, 2, 3]) == [true, false, true]

            # conditions
            fn_c_all = EegFun.conditions()
            @test fn_c_all([10, 20, 30]) == [true, true, true]
            fn_c_range = EegFun.conditions(1:2)
            @test fn_c_range([10, 20, 30]) == [1, 2]
            fn_c_vec_range = EegFun.conditions([1:1, 3:3])
            @test fn_c_vec_range([10, 20, 30]) == [1, 3]
            fn_c_var = EegFun.conditions(1, 3)
            @test fn_c_var([10, 20, 30]) == [1, 3]

            # _to_*_func with ranges
            @test EegFun._to_channel_func(1:2)([10, 20, 30]) == [true, true, false]
            @test EegFun._to_epoch_func(1:2)([10, 20, 30]) == [true, true, false]
            @test EegFun._to_condition_func(1:2)([10, 20, 30]) == [1, 2]
            @test EegFun._to_participant_func(1:2)([1, 2, 3]) == [true, true, false]
        end
    end

    @testset "SpectrumData subsetting, epoch_to_continuous copy isolation, and 0-epoch guards" begin
        layout = EegFun._create_test_layout(n_channels = 3)
        spec_df =
            DataFrame(freq = [2.0, 4.0, 8.0, 12.0], Ch1 = [1.0, 2.0, 3.0, 4.0], Ch2 = [5.0, 6.0, 7.0, 8.0], Ch3 = [9.0, 10.0, 11.0, 12.0])
        spec1 = EegFun.SpectrumData("p1", 1, "cond_1", spec_df, copy(layout), 250, :welch, EegFun.AnalysisInfo())
        spec2 = EegFun.SpectrumData("p1", 2, "cond_2", copy(spec_df), copy(layout), 250, :welch, EegFun.AnalysisInfo())

        sub_spec = EegFun.subset(spec1; channel_selection = [:Ch1, :Ch3])
        @test sub_spec isa EegFun.SpectrumData
        @test EegFun.channel_labels(sub_spec) == [:Ch1, :Ch3]
        @test sub_spec.data.freq == [2.0, 4.0, 8.0, 12.0]

        sub_specs = EegFun.subset([spec1, spec2]; condition_selection = 2, channel_selection = :Ch2)
        @test length(sub_specs) == 1
        @test sub_specs[1].condition == 2
        @test EegFun.channel_labels(sub_specs[1]) == [:Ch2]

        # Copy isolation in epoch_to_continuous
        epochs = EegFun._create_test_epoch_data(n_epochs = 2, n_channels = 2)
        orig_val = epochs.data[1][1, :Ch1]
        orig_ref = epochs.analysis_info.reference
        cont = EegFun.epoch_to_continuous(epochs, 1)
        cont.data[1, :Ch1] = orig_val + 1000.0
        cont.layout.data[1, :label] = :Mutated
        cont.analysis_info.reference = :mastoid
        @test epochs.data[1][1, :Ch1] == orig_val
        @test epochs.layout.data[1, :label] == :Ch1
        @test epochs.analysis_info.reference == orig_ref

        # 0-epoch EpochData subsetting and get_selected_samples
        empty_ep = EegFun.EpochData("empty", 1, "cond_1", DataFrame[], copy(layout), 250, EegFun.AnalysisInfo())
        @test EegFun.get_selected_samples(empty_ep, EegFun.samples()) == Int[]
        sub_empty = EegFun.subset(empty_ep; channel_selection = [:Ch1])
        @test sub_empty isa EegFun.EpochData
        @test isempty(sub_empty.data)
        @test EegFun.channel_labels(sub_empty) == [:Ch1]

        # Boolean mask selectors (BitVector / Vector{Bool}) and batch subset on Vector{ErpData}
        erp_b = EegFun._create_test_erp_data(n_channels = 3)
        smask = erp_b.data.time .> 0.0
        sub_b = EegFun.subset(erp_b; sample_selection = smask, channel_selection = [true, false, true])
        @test nrow(sub_b.data) == count(smask)
        @test EegFun.channel_labels(sub_b) == [:Ch1, :Ch3]
        @test_throws EegFun.EegFunError EegFun.subset(erp_b; sample_selection = [true, false])

        ep_b = EegFun._create_test_epoch_data(n = 20, n_epochs = 3, n_channels = 2)
        sub_ep_b = EegFun.subset(ep_b; epoch_selection = [false, true, true])
        @test EegFun.n_epochs(sub_ep_b) == 2

        sub_cond_b = EegFun.subset([spec1, spec2]; condition_selection = [false, true])
        @test length(sub_cond_b) == 1 && sub_cond_b[1].condition == 2
        @test EegFun._to_participant_func([true, false, true])([10, 20, 30]) == [true, false, true]

        mktempdir() do tmp
            JLD2.jldsave(joinpath(tmp, "1_erps.jld2"); data = [erp_b, erp_b])
            redirect_stdio(stdout = devnull, stderr = devnull) do
                EegFun.subset("erps"; input_dir = tmp, channel_selection = [:Ch1])
            end
            loaded_erps = EegFun.read_data(joinpath(tmp, "subset_erps", "1_erps.jld2"))
            @test length(loaded_erps) == 2
            @test EegFun.channel_labels(loaded_erps[1]) == [:Ch1]
        end

        # Channel reordering keeps data columns and layout.data.label synchronized
        erp_ord = EegFun._create_test_erp_data(n_channels = 3)
        sub_ord = EegFun.subset(erp_ord; channel_selection = EegFun.channels([:Ch3, :Ch1]))
        @test sub_ord.layout.data.label == [:Ch3, :Ch1]
        @test [c for c in propertynames(sub_ord.data) if c ∉ EegFun.meta_labels(sub_ord)] == [:Ch3, :Ch1]

        sub_perm = EegFun.subset(erp_ord; channel_selection = EegFun.channels([3, 2, 1]))
        @test sub_perm.layout.data.label == [:Ch3, :Ch2, :Ch1]

        # Multi-participant & non-1-based condition_selection via get_selected_conditions / subset / _condition_select
        mp_p1_c2 = EegFun._create_test_erp_data(participant = 1, condition = 2)
        mp_p1_c2.condition_name = "cars"
        mp_p1_c5 = EegFun._create_test_erp_data(participant = 1, condition = 5)
        mp_p1_c5.condition_name = "faces"
        mp_p2_c2 = EegFun._create_test_erp_data(participant = 2, condition = 2)
        mp_p2_c2.condition_name = "cars"
        mp_p2_c5 = EegFun._create_test_erp_data(participant = 2, condition = 5)
        mp_p2_c5.condition_name = "faces"
        mp_erps = [mp_p1_c2, mp_p1_c5, mp_p2_c2, mp_p2_c5]

        @test EegFun.get_selected_conditions(mp_erps, EegFun.conditions(5)) == [2, 4]
        @test EegFun.get_selected_conditions(mp_erps, EegFun.conditions("faces")) == [2, 4]
        @test EegFun.get_selected_conditions(mp_erps, EegFun.conditions_not("faces")) == [1, 3]
        @test EegFun.get_selected_conditions(mp_erps, EegFun.conditions([5, 2])) == [2, 4, 1, 3]
        @test length(EegFun.subset(mp_erps; condition_selection = EegFun.conditions("faces"))) == 2
        @test length(EegFun._condition_select(mp_erps, EegFun.conditions("faces"))) == 2
        @test length(EegFun._condition_select(mp_erps, EegFun.conditions(5))) == 2

        # Regex selectors, StepRange selectors, extra-channel column order, and TimeFreqData single-time snap
        @test EegFun.channel_labels(EegFun.subset(erp_ord; channel_selection = EegFun.channels(r"Ch[13]"))) == [:Ch1, :Ch3]
        @test EegFun.channel_labels(EegFun.subset(erp_ord; channel_selection = r"Ch[23]")) == [:Ch2, :Ch3]
        @test EegFun.channel_labels(EegFun.subset(erp_ord; channel_selection = EegFun.channels_not(r"Ch2"))) == [:Ch1, :Ch3]
        @test length(EegFun.subset(mp_erps; condition_selection = r"^fac")) == 2

        @test EegFun.subset(erp_ord; channel_selection = EegFun.channels(3:-1:1)).layout.data.label == [:Ch3, :Ch2, :Ch1]
        @test EegFun.epochs(3:-1:1)([10, 20, 30, 40]) == [true, true, true, false]
        @test EegFun.participants(4:-2:2)([1, 2, 3, 4]) == [false, true, false, true]
        @test EegFun.components(3:-1:1)([1, 2, 3, 4]) == [true, true, true, false]
        @test EegFun.conditions(5:-3:2)(mp_erps) == [2, 4, 1, 3]

        # Extra channel specified before EEG channel stays in extra_labels (never becomes metadata)
        erp_ex = copy(erp_ord)
        erp_ex.data[!, :vEOG] = fill(7.0, nrow(erp_ex.data))
        sub_ex = EegFun.subset(erp_ex; channel_selection = EegFun.channels([:vEOG, :Ch2]), include_extra = true)
        @test EegFun.meta_labels(sub_ex) == EegFun.meta_labels(erp_ex)
        @test EegFun.channel_labels(sub_ex) == [:Ch2]
        @test EegFun.extra_labels(sub_ex) == [:vEOG]

        # Single-timepoint times(t) on TimeFreqData snaps and retains ALL frequency rows
        tf_256 = EegFun._create_test_tf_data(fs = 256, n_channels = 2)
        n_f = length(EegFun.frequency_vector(tf_256))
        sub_tf_pt = EegFun.subset(tf_256; interval_selection = EegFun.times(0.1))
        @test nrow(sub_tf_pt.data_power) == n_f
        @test length(unique(sub_tf_pt.data_power.freq)) == n_f

        # Inverted times(start > stop) and mismatched boolean participant masks error cleanly
        @test_throws EegFun.EegFunError EegFun.times(0.5, 0.1)
        @test_throws EegFun.EegFunError EegFun.subset(erp_ord; interval_selection = (0.5, 0.1))
        @test_throws EegFun.EegFunError EegFun._to_participant_func([true, false])([1, 2, 3])
    end
end
