using Quoll
using AtomsBase
using AxisKeys

using Test
using Main.TestFixtures

# Describes the same basis as `make_test_basisset`, but with the richer metadata a format like
# FHI-aims would preserve: distinct principal quantum numbers and orbital-type extras. The
# subblock l-structure (H: l = 0, 1; Li: l = 0, 1) is deliberately identical.
function make_rich_basisset(atoms)
    H = ChemicalSpecies(:H)
    Li = ChemicalSpecies(:Li)

    basis = Base.ImmutableDict(
        H => [
            Quoll.BasisMetadata(H, 4, 0, 0, Base.ImmutableDict(:type => :atomic)),
            Quoll.BasisMetadata(H, 5, 1, -1, Base.ImmutableDict(:type => :hydro)),
            Quoll.BasisMetadata(H, 5, 1, 0, Base.ImmutableDict(:type => :hydro)),
            Quoll.BasisMetadata(H, 5, 1, 1, Base.ImmutableDict(:type => :hydro)),
        ],
        Li => [
            Quoll.BasisMetadata(Li, 6, 0, 0, Base.ImmutableDict(:type => :ionic)),
            Quoll.BasisMetadata(Li, 7, 1, -1, Base.ImmutableDict(:type => :hydro)),
            Quoll.BasisMetadata(Li, 7, 1, 0, Base.ImmutableDict(:type => :hydro)),
            Quoll.BasisMetadata(Li, 7, 1, 1, Base.ImmutableDict(:type => :hydro)),
        ],
    )

    return Quoll.BasisSetMetadata(basis, species(atoms, :))
end

@testset "cast_basisset(metadata, basisset)" begin
    metadata = make_canonical_block_real_metadata(; hermitian=false)
    rich = make_rich_basisset(Quoll.op_atoms(metadata))

    new_metadata = Quoll.cast_basisset(metadata, rich)

    @testset "Concrete type and untouched fields are preserved" begin
        @test new_metadata isa Quoll.CanonicalBlockNoSpinRealMetadata
        @test Quoll.op_sparsity(new_metadata) === Quoll.op_sparsity(metadata)
        @test Quoll.op_shconv(new_metadata) === Quoll.op_shconv(metadata)
        @test Quoll.op_atoms(new_metadata) === Quoll.op_atoms(metadata)
        @test Quoll.op_source(new_metadata) === Quoll.op_source(metadata)
        @test Quoll.op_kind(new_metadata) == Quoll.op_kind(metadata)
    end

    @testset "Basis set metadata is cast" begin
        new_basisset = Quoll.op_basisset(new_metadata)
        @test Quoll.same_basisset(new_basisset, rich)
        @test getfield.(Quoll.basis_species(new_basisset, ChemicalSpecies(:H)), :n) ==
            [4, 5, 5, 5]
        @test getfield.(Quoll.basis_species(new_basisset, ChemicalSpecies(:Li)), :n) ==
            [6, 7, 7, 7]
    end

    @testset "The original metadata is not modified" begin
        @test getfield.(
            Quoll.basis_species(Quoll.op_basisset(metadata), ChemicalSpecies(:H)), :n
        ) == [1, 2, 2, 2]
    end
end

@testset "cast_basisset(operator, basisset)" begin
    operator = make_canonical_block_real_keyed_operator(; hermitian=false, value=1.5)
    rich = make_rich_basisset(Quoll.op_atoms(operator))

    new_operator = Quoll.cast_basisset(operator, rich)

    @testset "Operator type and basis set" begin
        @test new_operator isa Quoll.KeyedOperator
        @test Quoll.op_metadata(new_operator) isa Quoll.CanonicalBlockNoSpinRealMetadata
        @test Quoll.same_basisset(Quoll.op_basisset(new_operator), rich)
    end

    @testset "Keydata axes are rebuilt from the new basis set" begin
        keydata = Quoll.unwrap_data(Quoll.op_keydata(new_operator))
        # Atom 1 is H, so its orbital axis must carry H's cast basis functions
        orbitals = axiskeys(keydata[(1, 1)], 1).orbital
        @test getfield.(orbitals, :n) == [4, 5, 5, 5]
        @test [ex[:type] for ex in getfield.(orbitals, :extras)] ==
            [:atomic, :hydro, :hydro, :hydro]
    end

    @testset "Data is shared with the original operator" begin
        @test Quoll.op_data(new_operator) === Quoll.op_data(operator)

        # Mutating through the new operator is visible in the original
        body = Quoll.unwrap_data(Quoll.op_data(new_operator))
        key = first(keys(body))
        body[key][1] = 42.0
        @test Quoll.unwrap_data(Quoll.op_data(operator))[key][1] == 42.0
    end
end
