# Tests for read_data, bundled JLD2 datasets, and synthetic data helpers.

using Test
using JLD2
using Logging
using EegFun


@testset "Data I/O & Synthetic Helpers" begin
    mktempdir() do test_dir
        @testset "read_data" begin
            erps = [EegFun._create_test_erp_data(participant = 1, condition = 1)]

            erps_file = joinpath(test_dir, "test_erps.jld2")
            jldsave(erps_file; data = erps)

            result = EegFun.read_data(erps_file)
            @test !isnothing(result)
            @test length(result) == length(erps)
            @test result[1].data == erps[1].data

            epochs_file = joinpath(test_dir, "test_epochs.jld2")
            jldsave(epochs_file; data = erps)

            result = EegFun.read_data(epochs_file)
            @test !isnothing(result)
            @test length(result) == length(erps)
            @test result[1].data == erps[1].data

            other_file = joinpath(test_dir, "test_other.jld2")
            jldsave(other_file; data = "test")

            result = EegFun.read_data(other_file)
            # read_data only returns EegData, InfoIca, or Nothing - other types return nothing
            @test isnothing(result)

            @test isnothing(EegFun.read_data("/nonexistent/file.jld2"))
        end

        @testset "read_data - edge cases" begin
            empty_file = joinpath(test_dir, "test_empty.jld2")
            jldopen(empty_file, "w") do f
            end
            @test isnothing(EegFun.read_data(empty_file))

            number_file = joinpath(test_dir, "test_number.jld2")
            jldsave(number_file; data = 42)
            @test isnothing(EegFun.read_data(number_file))

            mixed_file = joinpath(test_dir, "test_mixed.jld2")
            jldsave(mixed_file; data = Any[EegFun._create_test_erp_data(), "not_eeg", 123])
            @test isnothing(EegFun.read_data(mixed_file))  # not all elements are EegFunData

            tf_file = joinpath(test_dir, "test_tf.jld2")
            tf_data = [EegFun._create_test_tf_data(condition = 1), EegFun._create_test_tf_data(condition = 2)]
            jldsave(tf_file; data = tf_data)
            result = EegFun.read_data(tf_file)
            @test !isnothing(result)
            @test length(result) == 2
            @test result[1] isa EegFun.TimeFreqData
            @test result[2] isa EegFun.TimeFreqData

            single_file = joinpath(test_dir, "test_single.jld2")
            single_erp = EegFun._create_test_erp_data()
            jldsave(single_file; data = single_erp)
            result = EegFun.read_data(single_file)
            @test !isnothing(result)
            @test result isa EegFun.ErpData

            multi_key_file = joinpath(test_dir, "test_multikey.jld2")
            jldopen(multi_key_file, "w") do f
                f["erps"] = [EegFun._create_test_erp_data()]
                f["metadata"] = "some metadata string"
            end
            result = EegFun.read_data(multi_key_file)
            @test !isnothing(result)  # should extract ERP data from the valid key

            empty_vec_file = joinpath(test_dir, "test_empty_vec.jld2")
            jldsave(empty_vec_file; data = Any[])
            @test isnothing(EegFun.read_data(empty_vec_file))
        end

        @testset "Bundled JLD2 datasets & synthetic data helpers" begin
            erp_path = EegFun.example_path("data/julia/erps/example1_erps.jld2")
            @test isfile(erp_path)
            erps = @test_logs min_level = Logging.Warn EegFun.read_data(erp_path)
            @test erps isa Vector{EegFun.ErpData}
            @test !isempty(erps)
            @test erps[1].layout isa EegFun.Layout
            @test erps[1].layout.neighbors isa Dict{Symbol,EegFun.Neighbors}
            @test length(erps[1].layout.neighbors) == 72

            tf_path = EegFun.example_path("data/julia/tf/tf_data_1.jld2")
            @test isfile(tf_path)
            tf = @test_logs min_level = Logging.Warn EegFun.read_data(tf_path)
            @test tf isa Vector{EegFun.TimeFreqData}
            @test tf[1].layout isa EegFun.Layout

            # signal_to_data sample_rate propagation & EegFunError on length mismatch
            sig = EegFun.signal_to_data(0.0:0.002:0.1, ones(51), :Cz, 500)
            @test sig.sample_rate == 500
            @test sig.analysis_info.sample_rate == 500.0
            @test_throws EegFun.EegFunError EegFun.signal_to_data([0.0, 0.1], [1.0], :Cz, 10)

            # create_synthetic_epochs dynamic channel count & sample rate
            syn = EegFun.create_synthetic_epochs(1, 1, "Cond1", 3; channels = [:Fp1, :Fz, :Cz, :Pz, :Oz], sample_rate = 500)
            @test EegFun.n_channels(syn) == 5
            @test syn.sample_rate == 500
            @test syn.analysis_info.sample_rate == 500.0
        end
    end
end
