# Tests for single-subject epoch-to-ERP condition averaging.

using Test
using JLD2
using DataFrames
using Statistics
using EegFun

@testset "Batch Average Conditions" begin
    isdefined(@__MODULE__, :run_batch_jld2_contract_tests!) ||
        Base.include(@__MODULE__, joinpath(pkgdir(EegFun), "test", "tests", "test_helpers.jl"))

    run_batch_jld2_contract_tests!(
        (pat; kwargs...) -> EegFun.condition_average(pat, [[1, 2], [3, 4]]; kwargs...);
        make_data = p -> [EegFun._create_test_erp_data(participant = p, condition = c) for c = 1:4],
        pattern = "erps_unrejected",
        n_participants = 3,
        supports_condition_selection = false,
        log_file = "condition_average.log",
        log_snippets = ["Batch condition averaging started", "Batch operation complete"],
        expected_auto_dir = "averages_erps_unrejected_1-2_3-4",
    )

    mktempdir() do test_dir
        jldsave(
            joinpath(test_dir, "1_erps_unrejected.jld2");
            data = [EegFun._create_test_erp_data(participant = 1, condition = c) for c = 1:4],
        )
        jldsave(
            joinpath(test_dir, "99_erps_unrejected.jld2");
            data = [EegFun._create_test_erp_data(participant = 99, condition = c) for c = 1:2],
        )

        out_dir = joinpath(test_dir, "out")
        EegFun.condition_average("erps_unrejected", [[1, 2], [3, 4]]; input_dir = test_dir, output_dir = out_dir)
        avgs1 = load(joinpath(out_dir, "1_erps_unrejected.jld2"), "data")
        @test [a.condition_name for a in avgs1] == ["average_1_2", "average_3_4"]
        @test [a.condition for a in avgs1] == [1, 2]
        @test length(load(joinpath(out_dir, "99_erps_unrejected.jld2"), "data")) == 1
        @test_throws Exception EegFun.condition_average("erps_unrejected", Vector{Int}[]; input_dir = test_dir)
    end
end

@testset "In-Memory Average Conditions" begin

    @testset "Basic average wave" begin
        erps = [EegFun._create_test_erp_data(condition = 1), EegFun._create_test_erp_data(condition = 2)]

        avg = EegFun.condition_average(erps, [[1, 2]])

        @test length(avg) == 1
        @test avg[1].condition == 1  # group index
        @test avg[1].condition_name == "average_1_2"
    end

    @testset "Multiple average groups" begin
        erps = [
            EegFun._create_test_erp_data(condition = 1),
            EegFun._create_test_erp_data(condition = 2),
            EegFun._create_test_erp_data(condition = 3),
            EegFun._create_test_erp_data(condition = 4),
        ]

        avg = EegFun.condition_average(erps, [[1, 2], [3, 4]])

        @test length(avg) == 2
        @test avg[1].condition_name == "average_1_2"
        @test avg[2].condition_name == "average_3_4"
    end

    @testset "Average all conditions" begin
        erps = [
            EegFun._create_test_erp_data(condition = 1),
            EegFun._create_test_erp_data(condition = 2),
            EegFun._create_test_erp_data(condition = 3),
        ]

        avg = EegFun.condition_average(erps, [[1, 2, 3]])

        @test length(avg) == 1
        @test avg[1].condition_name == "average_1_2_3"
    end

    @testset "Data integrity" begin
        erps = [EegFun._create_test_erp_data(condition = 1), EegFun._create_test_erp_data(condition = 2)]

        avg = EegFun.condition_average(erps, [[1, 2]])

        # Verify average is actually (erp1 + erp2) / 2 for EEG channels
        for ch in [:Fz, :Cz, :Pz]
            if hasproperty(erps[1].data, ch) && hasproperty(erps[2].data, ch) && hasproperty(avg[1].data, ch)
                expected = (erps[1].data[!, ch] .+ erps[2].data[!, ch]) ./ 2
                @test all(abs.(avg[1].data[!, ch] .- expected) .< 1e-10)
            end
        end
    end

    @testset "Metadata preservation" begin
        erps = [EegFun._create_test_erp_data(condition = 1), EegFun._create_test_erp_data(condition = 2)]

        avg = EegFun.condition_average(erps, [[1, 2]])

        @test avg[1].sample_rate == erps[1].sample_rate
        @test nrow(avg[1].data) == nrow(erps[1].data)
        @test avg[1].n_epochs == erps[1].n_epochs + erps[2].n_epochs
    end

    @testset "Missing condition skipping" begin
        erps = [EegFun._create_test_erp_data(condition = 1), EegFun._create_test_erp_data(condition = 2)]

        # Group [3, 4] should be skipped, but [1, 2] should succeed
        avg = EegFun.condition_average(erps, [[1, 2], [3, 4]])

        @test length(avg) == 1  # Only [1, 2] succeeded
        @test avg[1].condition_name == "average_1_2"
    end

    @testset "All conditions missing" begin
        erps = [EegFun._create_test_erp_data(condition = 1), EegFun._create_test_erp_data(condition = 2)]

        # No valid groups → should throw
        @test_throws Exception EegFun.condition_average(erps, [[5, 6]])
    end

    @testset "Non-contiguous .condition numbers matched by .condition field" begin
        e2 = EegFun._create_test_erp_data(condition = 2)
        e5 = EegFun._create_test_erp_data(condition = 5)
        e2.data.Ch1 .= 10.0
        e5.data.Ch1 .= 30.0
        avg = EegFun.condition_average([e2, e5], [[2, 5]])
        @test length(avg) == 1
        @test avg[1].data.Ch1[1] ≈ 20.0
    end
end

@testset "TF Condition Average" begin

    @testset "Basic average" begin
        tfs = [
            EegFun._create_test_tf_data(condition = 1, condition_name = "cond_1"),
            EegFun._create_test_tf_data(condition = 2, condition_name = "cond_2"),
        ]

        avg = EegFun.condition_average(tfs, [[1, 2]])

        @test length(avg) == 1
        @test avg[1].condition == 1  # group index
        @test avg[1].condition_name == "average_1_2"
        @test avg[1] isa EegFun.TimeFreqData
    end

    @testset "Multiple average groups" begin
        tfs = [
            EegFun._create_test_tf_data(condition = 1),
            EegFun._create_test_tf_data(condition = 2),
            EegFun._create_test_tf_data(condition = 3),
            EegFun._create_test_tf_data(condition = 4),
        ]

        avg = EegFun.condition_average(tfs, [[1, 2], [3, 4]])

        @test length(avg) == 2
        @test avg[1].condition_name == "average_1_2"
        @test avg[2].condition_name == "average_3_4"
    end

    @testset "Average all conditions" begin
        tfs = [
            EegFun._create_test_tf_data(condition = 1),
            EegFun._create_test_tf_data(condition = 2),
            EegFun._create_test_tf_data(condition = 3),
        ]

        avg = EegFun.condition_average(tfs, [[1, 2, 3]])

        @test length(avg) == 1
        @test avg[1].condition_name == "average_1_2_3"
    end

    @testset "Power data integrity" begin
        tfs = [
            EegFun._create_test_tf_data(condition = 1, power_offset = 4.0, noise = 0.0),
            EegFun._create_test_tf_data(condition = 2, power_offset = 6.0, noise = 0.0),
        ]

        avg = EegFun.condition_average(tfs, [[1, 2]])

        # Average of 4.0 and 6.0 should be 5.0
        for ch in [:Ch1, :Ch2, :Ch3]
            @test all(avg[1].data_power[!, ch] .≈ 5.0)
        end
    end

    @testset "Phase data integrity (circular mean)" begin
        tfs = [EegFun._create_test_tf_data(condition = 1), EegFun._create_test_tf_data(condition = 2)]

        avg = EegFun.condition_average(tfs, [[1, 2]])

        # Phase must be averaged circularly via atan(mean(sin), mean(cos))
        for ch in [:Ch1, :Ch2, :Ch3]
            p1 = tfs[1].data_phase[!, ch]
            p2 = tfs[2].data_phase[!, ch]
            expected_phase = atan.((sin.(p1) .+ sin.(p2)) ./ 2, (cos.(p1) .+ cos.(p2)) ./ 2)
            @test avg[1].data_phase[!, ch] ≈ expected_phase atol = 1e-10
        end

        # Wrap-around test: averaging +0.9π and -0.9π yields ±π (NOT 0.0!)
        tf_pos = EegFun._create_test_tf_data(condition = 1)
        tf_neg = EegFun._create_test_tf_data(condition = 2)
        tf_pos.data_phase.Ch1 .= 0.9 * π
        tf_neg.data_phase.Ch1 .= -0.9 * π
        avg_wrap = EegFun.condition_average([tf_pos, tf_neg], [[1, 2]])
        @test all(x -> isapprox(abs(x), π; atol = 1e-10), avg_wrap[1].data_phase.Ch1)
    end

    @testset "Metadata preservation" begin
        tfs = [EegFun._create_test_tf_data(condition = 1), EegFun._create_test_tf_data(condition = 2)]

        avg = EegFun.condition_average(tfs, [[1, 2]])

        @test avg[1].sample_rate == tfs[1].sample_rate
        @test avg[1].method == tfs[1].method
        @test nrow(avg[1].data_power) == nrow(tfs[1].data_power)
        @test nrow(avg[1].data_phase) == nrow(tfs[1].data_phase)

        # time and freq columns should be preserved
        @test avg[1].data_power.time == tfs[1].data_power.time
        @test avg[1].data_power.freq == tfs[1].data_power.freq
    end

    @testset "Missing condition skipping" begin
        tfs = [EegFun._create_test_tf_data(condition = 1), EegFun._create_test_tf_data(condition = 2)]

        # Group [3, 4] should be skipped, but [1, 2] should succeed
        avg = EegFun.condition_average(tfs, [[1, 2], [3, 4]])

        @test length(avg) == 1
        @test avg[1].condition_name == "average_1_2"
    end

    @testset "All conditions missing" begin
        tfs = [EegFun._create_test_tf_data(condition = 1), EegFun._create_test_tf_data(condition = 2)]

        # No valid groups → should throw
        @test_throws Exception EegFun.condition_average(tfs, [[5, 6]])
    end
end

@testset "Batch TF Condition Average" begin
    test_dir = mktempdir()

    @testset "Basic batch TF average" begin
        # Create test TF files
        for participant = 1:2
            tfs = [
                EegFun._create_test_tf_data(participant = participant, condition = 1),
                EegFun._create_test_tf_data(participant = participant, condition = 2),
                EegFun._create_test_tf_data(participant = participant, condition = 3),
                EegFun._create_test_tf_data(participant = participant, condition = 4),
            ]

            file_path = joinpath(test_dir, "$(participant)_tf_morlet.jld2")
            jldsave(file_path; data = tfs)
        end

        output_dir = joinpath(test_dir, "tf_averages")

        result = EegFun.condition_average("tf_morlet", [[1, 2], [3, 4]], input_dir = test_dir, output_dir = output_dir)

        # Verify output files were created
        @test isdir(output_dir)
        output_files = readdir(output_dir)
        @test "1_tf_morlet.jld2" in output_files
        @test "2_tf_morlet.jld2" in output_files

        # Load and verify output
        averages = load(joinpath(output_dir, "1_tf_morlet.jld2"), "data")
        @test length(averages) == 2

        # Verify data type is TimeFreqData
        @test averages[1] isa EegFun.TimeFreqData
        @test averages[2] isa EegFun.TimeFreqData

        # Verify naming
        @test averages[1].condition_name == "average_1_2"
        @test averages[2].condition_name == "average_3_4"

        # Verify both power and phase data exist
        @test nrow(averages[1].data_power) > 0
        @test nrow(averages[1].data_phase) > 0
    end

    @testset "No matching files" begin
        output_dir = joinpath(test_dir, "tf_avg_none")

        result = EegFun.condition_average("nonexistent_pattern", [[1, 2]], input_dir = test_dir, output_dir = output_dir)
        @test isnothing(result)
    end

    @testset "Multi-participant in-memory Vector{ErpData}" begin
        mp = [
            EegFun._create_test_erp_data(participant = 1, condition = 1),
            EegFun._create_test_erp_data(participant = 1, condition = 2),
            EegFun._create_test_erp_data(participant = 2, condition = 1),
            EegFun._create_test_erp_data(participant = 2, condition = 2),
        ]
        avgs = EegFun.condition_average(mp, [[1, 2]])
        @test length(avgs) == 2
        @test [a.file for a in avgs] == [mp[1].file, mp[3].file]

        # Derived extra float channels (e.g. :vEOG) are averaged & duplicates deduplicated without mutating caller input
        e1 = EegFun._create_test_erp_data(participant = 1, condition = 1)
        e2 = EegFun._create_test_erp_data(participant = 1, condition = 2)
        e1.data[!, :vEOG] = fill(10.0, nrow(e1.data))
        e2.data[!, :vEOG] = fill(30.0, nrow(e2.data))
        in_groups = [[1, 1, 2]]
        avg_dedup = EegFun.condition_average([e1, e2], in_groups)
        @test in_groups == [[1, 1, 2]] # caller's vector not mutated
        @test avg_dedup[1].n_epochs == e1.n_epochs + e2.n_epochs
        @test all(≈(20.0), avg_dedup[1].data.vEOG)
        @test_throws EegFun.EegFunError EegFun.condition_average([e1, e2], [Int[]])
    end

    rm(test_dir, recursive = true)
end
