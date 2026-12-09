# Tests for path manipulation, example resource resolution, and file utilities.

using Test
using EegFun

@testset "File Utilities" begin
    test_dir = mktempdir()

    test_files = [
        "1_epochs_unrejected.jld2",
        "2_epochs_unrejected.jld2",
        "3_epochs_unrejected.jld2",
        "1_erps_unrejected.jld2",
        "2_erps_unrejected.jld2",
        "Flank_C_3_epochs_unrejected.jld2",
        "Flank_C_4_epochs_unrejected.jld2",
        "Flank_C_5_epochs_unrejected.jld2",
        "test_file.csv",
        "another_file.txt",
    ]

    for file in test_files
        touch(joinpath(test_dir, file))
    end

    subdir1 = joinpath(test_dir, "subdir1")
    subdir2 = joinpath(test_dir, "subdir2", "nested")
    mkpath(subdir1)
    mkpath(subdir2)

    touch(joinpath(subdir1, "biosemi64.csv"))
    touch(joinpath(subdir1, "config.toml"))
    touch(joinpath(subdir2, "biosemi32.csv"))
    touch(joinpath(subdir2, "layout.csv"))

    @testset "check_files_exist with Vector{String}" begin
        existing_files = [joinpath(test_dir, "1_epochs_unrejected.jld2"), joinpath(test_dir, "2_epochs_unrejected.jld2")]
        result = EegFun.check_files_exist(existing_files)
        @test result == true

        missing_files = [joinpath(test_dir, "nonexistent1.jld2"), joinpath(test_dir, "nonexistent2.jld2")]
        result = EegFun.check_files_exist(missing_files)
        @test result == false

        mixed_files = [joinpath(test_dir, "1_epochs_unrejected.jld2"), joinpath(test_dir, "nonexistent.jld2")]
        result = EegFun.check_files_exist(mixed_files)
        @test result == false
    end


    @testset "get_files with String pattern" begin
        files = EegFun.get_files(test_dir, ".*epochs_unrejected.*")
        @test length(files) == 6  # 3 numbered files + 3 Flank files
        @test all(contains.(files, "epochs_unrejected"))

        files = EegFun.get_files(test_dir, "1_.*")
        @test length(files) == 2  # 1_epochs_unrejected.jld2 and 1_erps_unrejected.jld2
        @test all(contains.(files, "1_"))

        files = EegFun.get_files(test_dir, "nonexistent.*")
        @test isempty(files)
    end

    @testset "get_files with Vector{String}" begin
        specific_files = ["1_epochs_unrejected.jld2", "2_epochs_unrejected.jld2"]
        files = EegFun.get_files(test_dir, specific_files)
        @test length(files) == 2
        @test all(isfile.(files))

        missing_files = ["nonexistent1.jld2", "nonexistent2.jld2"]
        files = EegFun.get_files(test_dir, missing_files)
        @test length(files) == 2  # Still returns paths, even if files don't exist
        @test all(contains.(files, "nonexistent"))

        nested_files = EegFun.get_files(test_dir, ["biosemi64.csv", "biosemi32.csv"]; recursive = true)
        @test length(nested_files) == 2
        @test all(isfile.(nested_files))
        @test joinpath(subdir1, "biosemi64.csv") in nested_files
        @test joinpath(subdir2, "biosemi32.csv") in nested_files
    end

    @testset "_get_file_extension" begin
        @test EegFun._get_file_extension("data/recording.bdf") == ".bdf"
        @test EegFun._get_file_extension("data/recording.xdf") == ".xdf"
        @test EegFun._get_file_extension("data/recording.xdf.gz") == ".xdf.gz"
        @test EegFun._get_file_extension("data/RECORDING.XDF.GZ") == ".xdf.gz"
    end

    @testset "find_file" begin
        result = EegFun.find_file("test_file.csv", test_dir)
        @test result == joinpath(test_dir, "test_file.csv")

        result = EegFun.find_file("biosemi64.csv", test_dir)
        @test result == joinpath(subdir1, "biosemi64.csv")

        result = EegFun.find_file("biosemi64", test_dir, extensions = [".csv"])
        @test result == joinpath(subdir1, "biosemi64.csv")

        result = EegFun.find_file("config", test_dir, extensions = [".toml", ".csv"])
        @test result == joinpath(subdir1, "config.toml")

        result = EegFun.find_file("biosemi64.csv", test_dir, recursive = false)
        @test isnothing(result)  # File is in subdirectory

        result = EegFun.find_file("biosemi64.csv", subdir1, recursive = false)
        @test result == joinpath(subdir1, "biosemi64.csv")

        result = EegFun.find_file("nonexistent.csv", test_dir)
        @test isnothing(result)

        result = EegFun.find_file("test.csv", "/nonexistent/directory")
        @test isnothing(result)

        result = EegFun.find_file("test_file.csv", test_dir, extensions = String[])
        @test result == joinpath(test_dir, "test_file.csv")
    end

    @testset "Edge cases and error handling" begin
        result = EegFun.check_files_exist(String[])
        @test result == true  # Empty list should return true

        result = EegFun.find_file("", test_dir)
        @test isnothing(result)

        empty_dir = mktempdir()
        files = EegFun.get_files(empty_dir, ".*")
        @test isempty(files)

        rm(empty_dir)
    end

    rm(test_dir, recursive = true, force = true)
end
