#! format: off
using Quoll
using StaticArrays
using Dictionaries
using AtomsBase
using Unitful

using Test
using Main.TestFixtures

# Give every basis function the radius of its angular momentum, which is how
# `build_sparsity(SubBlockRealSparsity, ...)` is told about basis function cutoffs. Each
# species of the test basis set has a single subblock per l, so keying on l is enough here
function attach_radii(basisset, l2radius)
    basis = Dict(
        z => [
            Quoll.BasisMetadata(
                b.z, b.n, b.l, b.m, Base.ImmutableDict(:radius => Symbol(l2radius[b.l]))
            )
            for b in Quoll.basis_species(basisset, z)
        ]
        for z in keys(basisset.basis)
    )
    return Quoll.BasisSetMetadata(
        Base.ImmutableDict(pairs(basis)...), basisset.atom2species
    )
end

@testset "convert_sparsity (metadata-level)" begin

    @testset "same type, preserve hermicity" begin
        metadata = make_canonical_block_real_metadata(; hermitian=false)
        out = Quoll.convert_sparsity(Quoll.BlockRealSparsity, metadata; hermitian=false)

        @test out isa Quoll.BlockRealSparsity
        @test out.hermitian == false
        @test sort(collect(keys(out.ij2images))) == sort(collect(keys(Quoll.op_sparsity(metadata).ij2images)))
    end

    @testset "nonhermitian to hermitian" begin
        metadata = make_canonical_block_real_metadata(; hermitian=false)
        out = Quoll.convert_sparsity(Quoll.BlockRealSparsity, metadata; hermitian=true)

        @test out isa Quoll.BlockRealSparsity
        @test out.hermitian == true
        # Hermitian keeps only upper triangle: i <= j
        for (i, j) in keys(out.ij2images)
            @test i <= j
        end
    end

    @testset "hermitian to nonhermitian" begin
        metadata = make_canonical_block_real_metadata(; hermitian=true)
        out = Quoll.convert_sparsity(Quoll.BlockRealSparsity, metadata; hermitian=false)

        @test out isa Quoll.BlockRealSparsity
        @test out.hermitian == false
        # Nonhermitian should have mirror pairs for off-diagonal
        has_12 = (1, 2) ∈ keys(out.ij2images)
        has_21 = (2, 1) ∈ keys(out.ij2images)
        @test has_12
        @test has_21
    end

    @testset "hermitian defaults to metadata" begin
        metadata_nh = make_canonical_block_real_metadata(; hermitian=false)
        out_nh = Quoll.convert_sparsity(Quoll.BlockRealSparsity, metadata_nh; hermitian=nothing)
        @test out_nh.hermitian == false

        metadata_h = make_canonical_block_real_metadata(; hermitian=true)
        out_h = Quoll.convert_sparsity(Quoll.BlockRealSparsity, metadata_h; hermitian=nothing)
        @test out_h.hermitian == true
    end

    @testset "with radii" begin
        metadata = make_canonical_block_real_metadata(; hermitian=false)
        # Use a small radius that should produce a different sparsity than input
        radii = Dict(
            ChemicalSpecies(:H)  => 0.5u"Å",
            ChemicalSpecies(:Li) => 0.5u"Å",
        )
        out = Quoll.convert_sparsity(
            Quoll.BlockRealSparsity, metadata; radii=radii, hermitian=false
        )

        @test out isa Quoll.BlockRealSparsity
        @test out.hermitian == false
        # With small radii and atoms far apart, only onsite terms should be present
        for (i, j) in keys(out.ij2images)
            @test i == j
        end
    end

    @testset "with per-subblock radii" begin
        metadata = make_canonical_block_real_metadata(; hermitian=false)
        atoms = Quoll.op_atoms(metadata)

        # Per-subblock radii, one cutoff vector [s, p] per species (the main-flow form, as the
        # app would parse it). s functions reach 2.4 Å and p functions 1.0 Å, so of the subblock
        # pair cutoffs (ss = 4.8, sp = 3.4, pp = 2.0) only ss covers the H-Li distance of
        # 4.33 Å. The nearest periodic image of an atom with itself is 5.0 Å away, i.e. beyond
        # every cutoff, so on-site pairs only carry R = [0, 0, 0]
        H = ChemicalSpecies(:H)
        Li = ChemicalSpecies(:Li)
        subblock_radii = dictionary([H => [2.4, 1.0], Li => [2.4, 1.0]])

        out = Quoll.convert_sparsity(
            Quoll.SubBlockRealSparsity, metadata; radii=subblock_radii, hermitian=false
        )

        @test out isa Quoll.SubBlockRealSparsity
        @test out.hermitian == false

        # Passing radii through convert_sparsity routes to the same builder as a direct call
        ref = Quoll.build_sparsity(
            Quoll.SubBlockRealSparsity, atoms, subblock_radii; hermitian=false
        )
        @test sort(keys(out.ij2images)) == sort(keys(ref.ij2images))
        for ij in keys(ref.ij2images)
            ij ∈ keys(out.ij2images) || continue
            @test sort(out.ij2images[ij]) == sort(ref.ij2images[ij])
            @test sort(keys(out.ij2isbjsb2images[ij])) ==
                sort(keys(ref.ij2isbjsb2images[ij]))
        end

        # On-site pairs are within every subblock cutoff
        for iat in 1:2
            @test out.ij2images[(iat, iat)] == [SA[0, 0, 0]]
            @test sort(collect(keys(out.ij2isbjsb2images[(iat, iat)]))) ==
                [(1, 1), (1, 2), (2, 1), (2, 2)]
        end

        # Off-site pairs are only within the ss cutoff, in all 8 neighbouring cells
        for ij in ((1, 2), (2, 1))
            @test length(out.ij2images[ij]) == 8
            @test collect(keys(out.ij2isbjsb2images[ij])) == [(1, 1)]
            @test sort(out.ij2isbjsb2images[ij][(1, 1)]) == sort(out.ij2images[ij])
        end

        # Passing a basis set carrying the same radii as `:radius` extras is equivalent
        basisset_radii = attach_radii(Quoll.op_basisset(metadata), Dict(0 => 2.4, 1 => 1.0))
        out_bs = Quoll.convert_sparsity(
            Quoll.SubBlockRealSparsity, metadata; radii=basisset_radii, hermitian=false
        )
        @test sort(keys(out_bs.ij2images)) == sort(keys(out.ij2images))
        for ij in keys(out.ij2images)
            ij ∈ keys(out_bs.ij2images) || continue
            @test sort(keys(out_bs.ij2isbjsb2images[ij])) ==
                sort(keys(out.ij2isbjsb2images[ij]))
        end

        # Per-species scalar radii cannot resolve subblocks
        radii = Dict(H => 2.4u"Å", Li => 2.4u"Å")
        @test_throws ArgumentError Quoll.convert_sparsity(
            Quoll.SubBlockRealSparsity, metadata; radii=radii, hermitian=false
        )
    end

    @testset "BlockReal to DenseRecip" begin
        metadata = make_canonical_block_real_metadata(; hermitian=false)
        out = Quoll.convert_sparsity(Quoll.DenseRecipSparsity, metadata; hermitian=false)

        @test out isa Quoll.DenseRecipSparsity
        @test out.hermitian == false
    end

    @testset "BlockReal to DenseRecip hermitian" begin
        metadata = make_canonical_block_real_metadata(; hermitian=false)
        out = Quoll.convert_sparsity(Quoll.DenseRecipSparsity, metadata; hermitian=true)

        @test out isa Quoll.DenseRecipSparsity
        @test out.hermitian == true
    end

end
