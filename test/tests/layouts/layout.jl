# Tests for electrode layout loading, polar/3D coordinate projection, and spatial neighbor graphs.

using Test
using DataFrames
using OrderedCollections
using EegFun

@testset "Layout Tests" begin
    layout_path = joinpath(pkgdir(EegFun), "resources", "layouts", "biosemi", "biosemi64.csv")
    test_layout = EegFun.read_layout(layout_path)

    @testset "Layout Reading" begin
        @test nrow(test_layout.data) == 64  # Should have 64 channels
        @test all(col -> col in propertynames(test_layout.data), [:label, :inc, :azi])  # Should have required columns
        @test all(test_layout.data.label .!== missing)  # No missing labels
        @test all(test_layout.data.inc .!== missing)    # No missing inclinations
        @test all(test_layout.data.azi .!== missing)    # No missing azimuths

        @test_throws Exception EegFun.read_layout("nonexistent_file.csv")
    end

    @testset "Polar to Cartesian Conversion" begin
        layout_2d = copy(test_layout)
        EegFun.polar_to_cartesian_xy!(layout_2d)

        @test all(col -> col in propertynames(layout_2d.data), [:x2, :y2])
        @test nrow(layout_2d.data) == 64

        # Test specific coordinate calculations for known positions
        # With preserve_radial_distance=true (default)
        # Fp1 (inc=-92, azi=-72)
        fp1_idx = findfirst(test_layout.data.label .== :Fp1)
        @test isapprox(layout_2d.data[fp1_idx, :x2], -0.316, atol = 0.01)  # Fp1 x
        @test isapprox(layout_2d.data[fp1_idx, :y2], 0.972, atol = 0.01)   # Fp1 y

        # Cz (inc=0, azi=0) - at vertex, preserves radial distance means stays at origin
        cz_idx = findfirst(test_layout.data.label .== :Cz)
        @test isapprox(layout_2d.data[cz_idx, :x2], 0.0, atol = 0.01)     # Cz x
        @test isapprox(layout_2d.data[cz_idx, :y2], 0.0, atol = 0.01)   # Cz y

        layout_3d = copy(test_layout)
        EegFun.polar_to_cartesian_xyz!(layout_3d)

        @test all(col -> col in propertynames(layout_3d.data), [:x3, :y3, :z3])
        @test nrow(layout_3d.data) == 64

        # Test specific coordinate calculations for known positions
        # Fp1 (inc=-92, azi=-72) - normalized coordinates
        @test isapprox(layout_3d.data[fp1_idx, :x3], -0.309, atol = 0.01)  # Fp1 x
        @test isapprox(layout_3d.data[fp1_idx, :y3], 0.951, atol = 0.01)   # Fp1 y
        @test isapprox(layout_3d.data[fp1_idx, :z3], -0.324, atol = 0.01)  # Fp1 z

        # Cz (inc=0, azi=0) - normalized coordinates
        @test isapprox(layout_3d.data[cz_idx, :x3], 0.0, atol = 0.01)     # Cz x
        @test isapprox(layout_3d.data[cz_idx, :y3], 0.0, atol = 0.01)     # Cz y
        @test isapprox(layout_3d.data[cz_idx, :z3], 0.712, atol = 0.01)   # Cz z
    end

    @testset "Distance Calculations" begin
        @test isapprox(EegFun._distance_xy(0, 0, 3, 4), 5.0)
        @test isapprox(EegFun._squared_distance_xy(0, 0, 3, 4), 25.0)

        @test isapprox(EegFun._distance_xyz(0, 0, 0, 1, 2, 2), 3.0)
        @test isapprox(EegFun._squared_distance_xyz(0, 0, 0, 1, 2, 2), 9.0)

        @test isapprox(EegFun._distance_xy(-1, -1, 1, 1), 2.8284271247461903)
        @test isapprox(EegFun._distance_xyz(-1, -1, -1, 1, 1, 1), 3.4641016151377544)

        @test isapprox(EegFun._distance_xy(1, 1, 1, 1), 0.0)
        @test isapprox(EegFun._distance_xyz(1, 1, 1, 1, 1, 1), 0.0)
    end

    @testset "Electrode Neighbors" begin
        layout_xy = copy(test_layout)
        EegFun.polar_to_cartesian_xy!(layout_xy)
        EegFun.get_neighbors_xy!(layout_xy, 50.0)

        @test !isnothing(layout_xy.neighbors)
        @test haskey(layout_xy.neighbors, :Fp1)
        @test haskey(layout_xy.neighbors, :Cz)

        @test :AF7 in layout_xy.neighbors[:Fp1].channels
        @test :AF3 in layout_xy.neighbors[:Fp1].channels

        @test length(layout_xy.neighbors[:Fp1].weights) == length(layout_xy.neighbors[:Fp1].channels)
        @test isapprox(sum(layout_xy.neighbors[:Fp1].weights), 1.0, atol = 1e-10)

        layout_xyz = copy(test_layout)
        EegFun.polar_to_cartesian_xyz!(layout_xyz)
        EegFun.get_neighbors_xyz!(layout_xyz, 50.0)

        @test !isnothing(layout_xyz.neighbors)
        @test haskey(layout_xyz.neighbors, :Fp1)
        @test haskey(layout_xyz.neighbors, :Cz)

        @test length(layout_xyz.neighbors[:Fp1].weights) == length(layout_xyz.neighbors[:Fp1].channels)
        @test isapprox(sum(layout_xyz.neighbors[:Fp1].weights), 1.0, atol = 1e-10)

        @test_throws Exception EegFun.get_neighbors_xy!(test_layout, -1.0) # Negative distance
    end

    @testset "Error Handling" begin
        invalid_layout = EegFun.Layout(DataFrame(label = [:Fp1, :Fp2]), nothing, nothing, nothing)
        @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xy!(invalid_layout)
        @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xyz!(invalid_layout)

        invalid_types = EegFun.Layout(
            DataFrame(label = [:Fp1, :Fp2], inc = ["invalid", "invalid"], azi = ["invalid", "invalid"]),
            nothing,
            nothing,
            nothing,
        )
        @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xy!(invalid_types)
        @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xyz!(invalid_types)
    end

    @testset "Layout Functions" begin
        @testset "read_layout" begin
            layout_file = joinpath(pkgdir(EegFun), "resources", "layouts", "biosemi", "biosemi64.csv")
            layout = EegFun.read_layout(layout_file)
            @test size(layout.data, 1) > 0
            @test :label in propertynames(layout.data)
            @test :inc in propertynames(layout.data)
            @test :azi in propertynames(layout.data)

            # Bare name (with and without .csv) and relative bundled subpath
            @test EegFun.read_layout("biosemi64.csv").data == layout.data
            @test EegFun.read_layout("biosemi64").data == layout.data
            @test EegFun.read_layout("biosemi/biosemi64").data == layout.data
            @test EegFun.read_layout("biosemi/biosemi64.csv").data == layout.data

            # Ambiguous bundled filename warns and disambiguated subpath succeeds cleanly
            ambig = @test_logs (:warn, r"Multiple bundled layouts match") match_mode = :any EegFun.read_layout("CACS-64_REF.csv")
            @test nrow(ambig.data) > 0
            cacs_paths = EegFun.list_layouts("CACS-64_REF.csv")
            @test length(cacs_paths) > 1
            disambig = @test_logs (:info, r"Reading layout") EegFun.read_layout(cacs_paths[1])
            @test disambig.data == ambig.data

            @test_throws Exception EegFun.read_layout("nonexistent.csv")
            @test_throws Exception EegFun.read_layout("")
        end

        @testset "list_layouts and standard 10-20/10-10/10-05 templates" begin
            all_lays = EegFun.list_layouts()
            @test !isempty(all_lays)
            @test all(p -> endswith(p, ".csv") && !occursin('\\', p), all_lays)
            @test issorted(all_lays)

            std_lays = EegFun.list_layouts("standard")
            @test "standard/standard_1020.csv" in std_lays
            @test "standard/standard_1010.csv" in std_lays
            @test "standard/standard_1005.csv" in std_lays

            l20 = EegFun.read_layout("standard_1020")
            l10 = EegFun.read_layout("standard_1010")
            l05 = EegFun.read_layout("standard_1005")
            @test nrow(l20.data) == 21
            @test nrow(l10.data) == 76
            @test nrow(l05.data) == 304
            @test issubset(Set(l20.data.label), Set(l10.data.label))
            @test issubset(Set(l10.data.label), Set(l05.data.label))

            EegFun.polar_to_cartesian_xy!(l20)
            EegFun.polar_to_cartesian_xyz!(l20)
            @test all(isfinite, l20.data.x2) && all(isfinite, l20.data.z3)
            cz = findfirst(==(:Cz), l20.data.label)
            fp1 = findfirst(==(:Fp1), l20.data.label)
            fp2 = findfirst(==(:Fp2), l20.data.label)
            @test l20.data.x2[cz] ≈ 0.0 && l20.data.y2[cz] ≈ 0.0
            @test l20.data.x2[fp1] ≈ -l20.data.x2[fp2]
            @test l20.data.y2[fp1] ≈ l20.data.y2[fp2]
        end

        @testset "polar_to_cartesian" begin
            layout = EegFun.Layout(
                DataFrame(label = [:Fp1, :Fp2, :F3, :F4], inc = [90.0, 90.0, 45.0, 45.0], azi = [0.0, 180.0, 45.0, 135.0]),
                nothing,
                nothing,
                nothing,
            )

            EegFun.polar_to_cartesian_xy!(layout)
            @test :x2 in propertynames(layout.data)
            @test :y2 in propertynames(layout.data)
            @test all(isfinite.(layout.data.x2))
            @test all(isfinite.(layout.data.y2))

            EegFun.polar_to_cartesian_xyz!(layout)
            @test :x3 in propertynames(layout.data)
            @test :y3 in propertynames(layout.data)
            @test :z3 in propertynames(layout.data)
            @test all(isfinite.(layout.data.x3))
            @test all(isfinite.(layout.data.y3))
            @test all(isfinite.(layout.data.z3))

            invalid_layout = EegFun.Layout(DataFrame(label = [:Fp1, :Fp2]), nothing, nothing, nothing)
            @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xy!(invalid_layout)
            @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xyz!(invalid_layout)

            invalid_layout =
                EegFun.Layout(DataFrame(label = [:Fp1, :Fp2], inc = ["90", "90"], azi = ["0", "180"]), nothing, nothing, nothing)
            @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xy!(invalid_layout)
            @test_throws EegFun.EegFunError EegFun.polar_to_cartesian_xyz!(invalid_layout)
        end

        @testset "distance_calculations" begin
            @test EegFun._distance_xy(0, 0, 3, 4) ≈ 5.0
            @test EegFun._squared_distance_xy(0, 0, 3, 4) ≈ 25.0

            @test EegFun._distance_xyz(0, 0, 0, 1, 2, 2) ≈ 3.0
            @test EegFun._squared_distance_xyz(0, 0, 0, 1, 2, 2) ≈ 9.0

            @test EegFun._distance_xy(0, 0, 0, 0) ≈ 0.0
            @test EegFun._distance_xyz(0, 0, 0, 0, 0, 0) ≈ 0.0
            @test EegFun._squared_distance_xy(0, 0, 0, 0) ≈ 0.0
            @test EegFun._squared_distance_xyz(0, 0, 0, 0, 0, 0) ≈ 0.0
        end

        @testset "electrode_neighbors" begin
            layout = EegFun.Layout(
                DataFrame(label = [:Fp1, :Fp2, :F3, :F4], inc = [90.0, 90.0, 45.0, 45.0], azi = [0.0, 180.0, 45.0, 135.0]),
                nothing,
                nothing,
                nothing,
            )
            EegFun.polar_to_cartesian_xy!(layout)

            EegFun.get_neighbors_xy!(layout, 100.0)
            @test !isnothing(layout.neighbors)
            @test length(layout.neighbors) == size(layout.data, 1)

            @test_throws Exception EegFun.get_neighbors_xy!(layout, -1.0)

            EegFun.polar_to_cartesian_xyz!(layout)
            EegFun.get_neighbors_xyz!(layout, 100.0)
            @test !isnothing(layout.neighbors)
            @test length(layout.neighbors) == size(layout.data, 1)

            @test_throws Exception EegFun.get_neighbors_xyz!(layout, -1.0)
        end
    end

    @testset "Channel Renaming" begin
        test_layout = EegFun.Layout(
            DataFrame(label = [:Fp1, :Fp2, :F3, :F4, :Cz], inc = [90.0, 90.0, 45.0, 45.0, 0.0], azi = [0.0, 180.0, 45.0, 135.0, 0.0]),
            nothing,
            nothing,
            nothing,
        )

        @testset "rename_channel! - Single channel" begin
            layout = copy(test_layout)
            original_labels = copy(layout.data.label)

            EegFun.rename_channel!(layout, Dict(:Fp1 => :Fpz))

            @test :Fpz in layout.data.label
            @test :Fp1 ∉ layout.data.label
            @test length(layout.data.label) == length(original_labels)

            unchanged_channels = setdiff(original_labels, [:Fp1])
            for ch in unchanged_channels
                @test ch in layout.data.label
            end
        end

        @testset "rename_channel! - Multiple channels" begin
            layout = copy(test_layout)
            original_labels = copy(layout.data.label)

            rename_dict = Dict(:Fp1 => :Fpz, :Fp2 => :Fp2_new, :F3 => :F3_new)
            EegFun.rename_channel!(layout, rename_dict)

            @test :Fpz in layout.data.label
            @test :Fp2_new in layout.data.label
            @test :F3_new in layout.data.label
            @test :Fp1 ∉ layout.data.label
            @test :Fp2 ∉ layout.data.label
            @test :F3 ∉ layout.data.label

            unchanged_channels = setdiff(original_labels, [:Fp1, :Fp2, :F3])
            for ch in unchanged_channels
                @test ch in layout.data.label
            end
        end

        @testset "rename_channel! - Multiple channels to same name (prevented)" begin
            layout = copy(test_layout)

            rename_dict = Dict(:Fp1 => :Fpz, :Fp2 => :Fpz)
            @test_throws Any EegFun.rename_channel!(layout, rename_dict)

            @test layout.data.label == test_layout.data.label
        end

        @testset "rename_channel! - Non-existent channels" begin
            layout = copy(test_layout)
            original_labels = copy(layout.data.label)

            EegFun.rename_channel!(layout, Dict(:NonExistent => :NewName))

            @test layout.data.label == original_labels
        end

        @testset "rename_channel! - Empty rename dict" begin
            layout = copy(test_layout)
            original_labels = copy(layout.data.label)

            EegFun.rename_channel!(layout, Dict{Symbol,Symbol}())

            @test layout.data.label == original_labels
        end

        @testset "rename_channel - Non-mutating version" begin
            layout = copy(test_layout)
            original_layout = copy(test_layout)

            new_layout = EegFun.rename_channel(layout, Dict(:Fp1 => :Fpz))

            @test original_layout.data.label == test_layout.data.label
            @test :Fp1 in original_layout.data.label
            @test :Fpz ∉ original_layout.data.label

            @test :Fpz in new_layout.data.label
            @test :Fp1 ∉ new_layout.data.label
            @test length(new_layout.data.label) == length(original_layout.data.label)
        end

        @testset "rename_channel! - Neighbor cache clearing" begin
            layout = copy(test_layout)

            EegFun.polar_to_cartesian_xy!(layout)
            EegFun.get_neighbors_xy!(layout, 100.0)

            @test !isnothing(layout.neighbors)
            @test haskey(layout.neighbors, :Fp1)

            EegFun.rename_channel!(layout, Dict(:Fp1 => :Fpz))

            @test isnothing(layout.neighbors)
        end

        @testset "rename_channel! - Coordinate preservation" begin
            layout = copy(test_layout)

            EegFun.polar_to_cartesian_xy!(layout)
            EegFun.polar_to_cartesian_xyz!(layout)

            fp1_idx = findfirst(layout.data.label .== :Fp1)
            original_x2 = layout.data[fp1_idx, :x2]
            original_y2 = layout.data[fp1_idx, :y2]
            original_x3 = layout.data[fp1_idx, :x3]
            original_y3 = layout.data[fp1_idx, :y3]
            original_z3 = layout.data[fp1_idx, :z3]

            EegFun.rename_channel!(layout, Dict(:Fp1 => :Fpz))

            fpz_idx = findfirst(layout.data.label .== :Fpz)

            @test layout.data[fpz_idx, :x2] == original_x2
            @test layout.data[fpz_idx, :y2] == original_y2
            @test layout.data[fpz_idx, :x3] == original_x3
            @test layout.data[fpz_idx, :y3] == original_y3
            @test layout.data[fpz_idx, :z3] == original_z3
        end

        @testset "rename_channel! - Edge cases" begin
            layout = copy(test_layout)

            EegFun.rename_channel!(layout, Dict(:Fp1 => :Fp1))
            @test :Fp1 in layout.data.label

            all_channels = copy(layout.data.label)
            rename_dict = Dict(old => Symbol("new_$(old)") for old in all_channels)
            EegFun.rename_channel!(layout, rename_dict)

            for old in all_channels
                @test old ∉ layout.data.label
            end
            for old in all_channels
                @test Symbol("new_$(old)") in layout.data.label
            end
        end

        @testset "rename_channel! - Swap behavior" begin
            layout = copy(test_layout)
            original_labels = copy(layout.data.label)

            swap_dict = Dict(:Fp1 => :Fp2, :Fp2 => :Fp1)
            EegFun.rename_channel!(layout, swap_dict)

            @test layout.data.label[1] == :Fp2  # First position now has Fp2
            @test layout.data.label[2] == :Fp1  # Second position now has Fp1

            @test layout.data.label[3] == :F3
            @test layout.data.label[4] == :F4
            @test layout.data.label[5] == :Cz

            @test length(layout.data.label) == 5

            inverse_swap = Dict(:Fp2 => :Fp1, :Fp1 => :Fp2)
            EegFun.rename_channel!(layout, inverse_swap)

            @test layout.data.label == original_labels

            # Renaming to an existing unrenamed channel throws without corrupting layout or data
            @test_throws EegFun.EegFunError EegFun.rename_channel!(layout, Dict(:Fp1 => :Fp2))
            @test layout.data.label == original_labels

            cdat = EegFun._create_test_continuous_data(n = 20, n_channels = 2)
            @test_throws EegFun.EegFunError EegFun.rename_channel!(cdat, Dict(:Ch1 => :Ch2))
            @test cdat.layout.data.label == [:Ch1, :Ch2]
            @test hasproperty(cdat.data, :Ch1) && hasproperty(cdat.data, :Ch2)
        end
    end

    @testset "Zero-neighbor formatting and concrete Float64 coordinates" begin
        layout_iso = EegFun.Layout(DataFrame(label = [:Fp1, :Oz], inc = [90.0, 90.0], azi = [0.0, 180.0]), nothing, nothing, nothing)
        EegFun.polar_to_cartesian_xy!(layout_iso)
        EegFun.polar_to_cartesian_xyz!(layout_iso)
        @test eltype(layout_iso.data.x2) == Float64
        @test eltype(layout_iso.data.y2) == Float64
        @test eltype(layout_iso.data.x3) == Float64
        @test eltype(layout_iso.data.y3) == Float64
        @test eltype(layout_iso.data.z3) == Float64

        # Small distance criterion so electrodes have 0 neighbors
        EegFun.get_neighbors_xy!(layout_iso, 0.01)
        @test isempty(layout_iso.neighbors[:Fp1].channels)
        buf = IOBuffer()
        EegFun._format_electrode(buf, :Fp1, layout_iso.neighbors[:Fp1])
        formatted = String(take!(buf))
        @test !occursin("NaN", formatted)
        @test occursin("0 neighbors", formatted)
    end
end
