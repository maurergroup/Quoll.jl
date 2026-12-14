using Quoll
using Configurations
using AtomsBase
using Unitful
using UnitfulAtomic
using Logging

using Test
using Main.TestUtils

@testset "parse_radius" begin
    z = ChemicalSpecies(:Si)
    r = 10.0

    s = "Si 10"
    with_nowarn_logger() do
        @test Quoll.Parser.parse_radius(s) == (z, r * u"Å")
    end

    s = "Si 10.0"
    with_nowarn_logger() do
        @test Quoll.Parser.parse_radius(s) == (z, r * u"Å")
    end

    s = "Si 10.0 bohr"
    @test Quoll.Parser.parse_radius(s) == (z, uconvert(u"Å", r * u"bohr"))

    s = "Si 10.0 foo"
    @test_throws ArgumentError Quoll.Parser.parse_radius(s)
end

@testset "InputParams" begin
    @testset "operators" begin
        directories, _ = create_temptree([])

        @testset "Nominal case" begin
            d = Dict(
                "format" => "FHI-aims",
                "directory" => directories,
                "operators" => "H nospin",
            )
            params = from_dict(Quoll.Parser.InputParams, d)

            @test Set(params.operators) == Set([
                Hamiltonian(; source=:ref),
                Hamiltonian(; source=:pred),
            ])

            d = Dict(
                "format" => "FHI-aims",
                "directory" => directories,
                "operators" => ["H nospin"],
            )
            params = from_dict(Quoll.Parser.InputParams, d)

            @test Set(params.operators) == Set([
                Hamiltonian(; source=:ref),
                Hamiltonian(; source=:pred),
            ])
        end

        @testset "Incorrect kind" begin
            d = Dict(
                "format" => "FHI-aims",
                "directory" => directories,
                "operators" => ["foo", "bar"],
            )

            @test_throws ArgumentError params = from_dict(Quoll.Parser.InputParams, d)
        end

        @testset "Spin format" begin
            # The overlap has no spin, and the spin formats read no overlap
            for format in ["DeepH-spin", "FHI-aims-spin"]
                d = Dict("format" => format, "directory" => directories)
                params = from_dict(Quoll.Parser.InputParams, d)

                @test !isempty(params.operators)
                @test all(kind -> kind isa Hamiltonian, params.operators)

                d = Dict(
                    "format" => format,
                    "directory" => directories,
                    "operators" => ["H", "S"],
                )

                @test_throws ArgumentError from_dict(Quoll.Parser.InputParams, d)
            end
        end
    end

    @testset "format" begin
        directories, _ = create_temptree([])

        @testset "Nominal case" begin
            d = Dict("format" => "FHI-aims", "directory" => directories)
            params = from_dict(Quoll.Parser.InputParams, d)

            @test params.format == Quoll.FHIaimsCSCNoSpinRealMetadata
        end

        @testset "Incorrect format" begin
            d = Dict("format" => "foo", "directory" => directories)

            @test_throws ArgumentError from_dict(Quoll.Parser.InputParams, d)
        end
    end

    @testset "directories" begin
        absroot, _ = create_temptree([])

        @testset "Absolute path" begin
            directories = absroot
            reference = [absroot]

            d = Dict("format" => "FHI-aims", "directory" => directories)
            params = from_dict(Quoll.Parser.InputParams, d)

            @test params.directory == reference
        end

        @testset "Relative path" begin
            directories = relpath(absroot)
            reference = [absroot]

            d = Dict("format" => "FHI-aims", "directory" => directories)
            params = from_dict(Quoll.Parser.InputParams, d)

            @test params.directory == reference
        end
    end

    @testset "radii" begin
        directories, _ = create_temptree([])

        @testset "Nominal case" begin
            radii = ["Si 12.0 ang", "C 10.0 ang"]
            d = Dict("format" => "FHI-aims", "directory" => directories, "radii" => radii)
            params = from_dict(Quoll.Parser.InputParams, d)
            @test params.radii == Dict(
                ChemicalSpecies(:Si) => 12.0u"Å",
                ChemicalSpecies(:C) => 10.0u"Å",
            )
        end
    end
end

@testset "OutputParams" begin
    @testset "format" begin
        directory = abspath("bar")

        @testset "Correct format" begin
            d = Dict("format" => "DeepH", "directory" => directory)
            params = from_dict(Quoll.Parser.OutputParams, d)

            @test params.format == Quoll.DeepHBlockNoSpinRealMetadata
        end

        @testset "Incorrect format" begin
            d = Dict("format" => "foo", "directory" => directory)

            @test_throws ArgumentError from_dict(Quoll.Parser.OutputParams, d)
        end
    end

    @testset "hermitian" begin
        @testset "Overwrite default" begin
            directory, format = abspath("bar"), "DeepH"

            d = Dict("format" => format, "directory" => directory, "hermitian" => true)
            params = from_dict(Quoll.Parser.OutputParams, d)

            @test params.hermitian == true
        end
    end

    @testset "directory" begin
        @testset "Absolute directory" begin
            directory, reference = abspath("bar"), abspath("bar")

            d = Dict("format" => "DeepH", "directory" => directory)
            params = from_dict(Quoll.Parser.OutputParams, d)

            @test params.directory == reference
        end

        @testset "Relative directory" begin
            directory, reference = "bar", abspath("bar")

            d = Dict("format" => "DeepH", "directory" => directory)
            params = from_dict(Quoll.Parser.OutputParams, d)

            @test params.directory == reference
        end
    end
end