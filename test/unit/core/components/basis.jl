using Quoll
using Dictionaries
using AtomsBase

using Test

const basisset = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, -1, nothing)
                Quoll.BasisMetadata(b, 2, 1, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 1, nothing)
            ],
        ]),
        [a, b, b, a],
    )
end

const basisset_degen = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        Base.ImmutableDict(
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 0, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 1, -1, Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 1, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 1, 1,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 1, -1, Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 1, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 1, 1,  Base.ImmutableDict(:type => :atomic))
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(b, 2, 0, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(b, 2, 1, -1, Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(b, 2, 1, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(b, 2, 1, 1,  Base.ImmutableDict(:type => :atomic))
            ],
        ),
        [a, b, b, a],
    )
end

const basisset_soc = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
                Quoll.BasisMetadata(a, 1, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, -1, nothing)
                Quoll.BasisMetadata(b, 2, 1, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 1, nothing)
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, -1, nothing)
                Quoll.BasisMetadata(b, 2, 1, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 1, nothing)
            ],
        ]),
        [a, b, b, a],
    )
end

@testset "get_angular_momenta" begin
    ref_ells_a = [0, 0, 1]
    ref_ells_b = [0, 1]
    @test Quoll.get_angular_momenta(Quoll.basis_species(basisset, ChemicalSpecies(:H1))) ==
        ref_ells_a
    @test Quoll.get_angular_momenta(Quoll.basis_species(basisset, ChemicalSpecies(:H2))) ==
        ref_ells_b
end

@testset "get_unique_species" begin
    ref_unique_species = [ChemicalSpecies(:H1), ChemicalSpecies(:H2)]
    @test ref_unique_species == Quoll.get_unique_species(basisset)
end

@testset "get_atom2nbasis" begin
    ref_atom2nbasis = [5, 4, 4, 5]
    @test ref_atom2nbasis == Quoll.get_atom2nbasis(basisset)
end

@testset "get_atom2basis" begin
    ref_atom2basis = [1:5, 6:9, 10:13, 14:18]
    @test ref_atom2basis == Quoll.get_atom2basis(basisset)
end

@testset "get_basis2atom" begin
    ref_basis2atom = [1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 4]
    @test ref_basis2atom == Quoll.get_basis2atom(basisset)
end

@testset "get_species2nbasis" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)

    ref_species2nbasis = Base.ImmutableDict(a => 5, b => 4)
    species2nbasis = Quoll.get_species2nbasis(basisset)

    @test keys(species2nbasis) == keys(ref_species2nbasis)
    for z in keys(ref_species2nbasis)
        @test species2nbasis[z] == ref_species2nbasis[z]
    end
end

@testset "basis_atom" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)

    basis_atom3 = [
        Quoll.BasisMetadata(b, 2, 0, 0, nothing)
        Quoll.BasisMetadata(b, 2, 1, -1, nothing)
        Quoll.BasisMetadata(b, 2, 1, 0, nothing)
        Quoll.BasisMetadata(b, 2, 1, 1, nothing)
    ]
    @test Quoll.basis_atom(basisset, 3) == basis_atom3

    basis_atom4 = [
        Quoll.BasisMetadata(a, 1, 0, 0, nothing)
        Quoll.BasisMetadata(a, 2, 0, 0, nothing)
        Quoll.BasisMetadata(a, 2, 1, -1, nothing)
        Quoll.BasisMetadata(a, 2, 1, 0, nothing)
        Quoll.BasisMetadata(a, 2, 1, 1, nothing)
    ]
    @test Quoll.basis_atom(basisset, 4) == basis_atom4
end

@testset "basis_species" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)

    basis_species_b = [
        Quoll.BasisMetadata(b, 2, 0, 0, nothing)
        Quoll.BasisMetadata(b, 2, 1, -1, nothing)
        Quoll.BasisMetadata(b, 2, 1, 0, nothing)
        Quoll.BasisMetadata(b, 2, 1, 1, nothing)
    ]
    @test Quoll.basis_species(basisset, b) == basis_species_b

    basis_species_a = [
        Quoll.BasisMetadata(a, 1, 0, 0, nothing)
        Quoll.BasisMetadata(a, 2, 0, 0, nothing)
        Quoll.BasisMetadata(a, 2, 1, -1, nothing)
        Quoll.BasisMetadata(a, 2, 1, 0, nothing)
        Quoll.BasisMetadata(a, 2, 1, 1, nothing)
    ]
    @test Quoll.basis_species(basisset, a) == basis_species_a
end

@testset "get_atom2offset" begin
    ref_atom2offset = [0, 5, 9, 13]
    @test ref_atom2offset == Quoll.get_atom2offset(basisset)
end

@testset "get_subbasis_masks" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)
    subbasis = [
        Quoll.BasisMetadata(a, 2, 0, 0, nothing)
        Quoll.BasisMetadata(b, 2, 0, 0, nothing)
        Quoll.BasisMetadata(b, 2, 1, 1, nothing)
        Quoll.BasisMetadata(a, 1, 0, 0, nothing)
    ]

    @testset "No spin" begin
        subbasis_masks_ref = dictionary([
            a => [1, 1, 0, 0, 0],
            b => [1, 0, 0, 1],
        ])
        @test Quoll.get_subbasis_masks(basisset, subbasis) == subbasis_masks_ref
    end

    # SOC case: for a given basis function in the subbasis, we want both up and down spin
    # basis functions to evaluate to true in the mask
    @testset "SOC" begin
        subbasis_masks_ref = dictionary([
            a => [1, 1, 0, 0, 0, 1, 1, 0, 0, 0],
            b => [1, 0, 0, 1, 1, 0, 0, 1],
        ])
        @test Quoll.get_subbasis_masks(basisset_soc, subbasis) == subbasis_masks_ref
    end
end

@testset "get_dense_subbasis_mask" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)
    subbasis = [
        Quoll.BasisMetadata(a, 2, 0, 0, nothing)
        Quoll.BasisMetadata(b, 2, 0, 0, nothing)
        Quoll.BasisMetadata(b, 2, 1, 1, nothing)
        Quoll.BasisMetadata(a, 1, 0, 0, nothing)
    ]
    dense_subbasis_mask_ref = [
        1, 1, 0, 0, 0,
        1, 0, 0, 1,
        1, 0, 0, 1,
        1, 1, 0, 0, 0,
    ]
    @test Quoll.get_dense_subbasis_mask(basisset, subbasis) == dense_subbasis_mask_ref
end

@testset "share_subblock" begin
    a = ChemicalSpecies(:H1)
    b1 = Quoll.BasisMetadata(a, 2, 0, 0, nothing)
    b2 = Quoll.BasisMetadata(a, 2, 1, -1, nothing)
    b3 = Quoll.BasisMetadata(a, 2, 1, 0, nothing)
    @test !Quoll.share_subblock(b1, b2)
    @test !Quoll.share_subblock(b1, b3)
    @test Quoll.share_subblock(b2, b3)
end

@testset "get_subblock_ranges" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)
    ranges_ref = dictionary([
        a => [1:1, 2:2, 3:5],
        b => [1:1, 2:4]
    ])
    @test Quoll.get_subblock_ranges(basisset) == ranges_ref

    # A subblock holds each m once: neighbours with equal (z, n, l, extras) are separate
    # subblocks where an m comes a second time
    s = Quoll.BasisMetadata(a, 2, 0, 0, nothing)
    p = [Quoll.BasisMetadata(a, 2, 1, m, nothing) for m in (1, -1, 0)]

    # Two shells of equal (n, l), before an arbitrary degeneracy is lifted
    @test Quoll.get_subblock_ranges([s, s, p...]) == [1:1, 2:2, 3:5]

    # A spin-orbit basis lists the functions of a species twice (up, then down)
    @test Quoll.get_subblock_ranges([s, s]) == [1:1, 2:2]
    @test Quoll.get_subblock_ranges([p..., p...]) == [1:3, 4:6]
    @test Quoll.get_subblock_ranges([s, p..., s, p...]) == [1:1, 2:4, 5:5, 6:8]

    # No basis functions, no subblocks
    @test isempty(Quoll.get_subblock_ranges(typeof(s)[]))
end

@testset "get_indices_in_subblock" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)
    indices_ref = dictionary([
        a => [1, 1, 1, 2, 3],
        b => [1, 1, 2, 3],
    ])
    @test Quoll.get_indices_in_subblock(basisset) == indices_ref
end

@testset "is_arbitrary_degeneracy" begin
    @test Quoll.is_arbitrary_degeneracy(basisset_degen.basis)
end

@testset "lift_arbitrary_degeneracy" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)
    basisset_degen_lifted_ref = Quoll.BasisSetMetadata(
        Base.ImmutableDict(
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 0, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 2, 1, -1, Base.ImmutableDict(:type => :atomic, :dgen => Symbol(1)))
                Quoll.BasisMetadata(a, 2, 1, 0,  Base.ImmutableDict(:type => :atomic, :dgen => Symbol(1)))
                Quoll.BasisMetadata(a, 2, 1, 1,  Base.ImmutableDict(:type => :atomic, :dgen => Symbol(1)))
                Quoll.BasisMetadata(a, 2, 1, -1, Base.ImmutableDict(:type => :atomic, :dgen => Symbol(2)))
                Quoll.BasisMetadata(a, 2, 1, 0,  Base.ImmutableDict(:type => :atomic, :dgen => Symbol(2)))
                Quoll.BasisMetadata(a, 2, 1, 1,  Base.ImmutableDict(:type => :atomic, :dgen => Symbol(2)))
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0,  Base.ImmutableDict(:type => :atomic, :dgen => Symbol(1)))
                Quoll.BasisMetadata(b, 2, 0, 0,  Base.ImmutableDict(:type => :atomic, :dgen => Symbol(2)))
                Quoll.BasisMetadata(b, 2, 1, -1, Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(b, 2, 1, 0,  Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(b, 2, 1, 1,  Base.ImmutableDict(:type => :atomic))
            ],
        ),
        [a, b, b, a],
    )
    basis_degen_lifted_ref = basisset_degen_lifted_ref.basis
    basis_degen_lifted = Quoll.lift_arbitrary_degeneracy(basisset_degen.basis)

    @test keys(basis_degen_lifted) == keys(basis_degen_lifted_ref)
    for z in keys(basis_degen_lifted_ref)
        bfuncs = basis_degen_lifted[z]
        bfuncs_ref = basis_degen_lifted_ref[z]
        @test bfuncs == bfuncs_ref
    end
end

@testset "reduce_basisset" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)
    subbasis = [
        Quoll.BasisMetadata(a, 2, 1, -1, nothing),
        Quoll.BasisMetadata(a, 2, 1, 0, nothing),
        Quoll.BasisMetadata(a, 2, 1, 1, nothing),
        Quoll.BasisMetadata(b, 2, 0, 0, nothing)
    ]
    basisset_reduced_ref = Quoll.BasisSetMetadata(
        Base.ImmutableDict(
            a => [
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
            ],
        ),
        [a, b, b, a],
    )
    basisset_reduced = Quoll.reduce_basisset(basisset, subbasis; inverted=false)
    @test keys(basisset_reduced.basis) == keys(basisset_reduced_ref.basis)
    for z in keys(basisset_reduced_ref.basis)
        bfuncs = basisset_reduced.basis[z]
        bfuncs_ref = basisset_reduced_ref.basis[z]
        @test bfuncs == bfuncs_ref
    end

    # Inverted
    basisset_reduced_ref = Quoll.BasisSetMetadata(
        Base.ImmutableDict(
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 1, -1, nothing)
                Quoll.BasisMetadata(b, 2, 1, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 1, nothing)
            ],
        ),
        [a, b, b, a],
    )
    basisset_reduced = Quoll.reduce_basisset(basisset, subbasis; inverted=true)
    @test keys(basisset_reduced.basis) == keys(basisset_reduced_ref.basis)
    for z in keys(basisset_reduced_ref.basis)
        bfuncs = basisset_reduced.basis[z]
        bfuncs_ref = basisset_reduced_ref.basis[z]
        @test bfuncs == bfuncs_ref
    end
end

### FIXTURES FOR same_basisset / cast_basisset ###

# Same basis functions as `basisset`, but with the p (l=1) subblock reordered in m. This is what
# a differing spherical harmonics convention looks like.
const basisset_reordered_m = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 1, nothing)
                Quoll.BasisMetadata(b, 2, 1, -1, nothing)
            ],
        ]),
        [a, b, b, a],
    )
end

# Describes the same basis as `basisset`, but with the richer metadata an FHI-aims basis would
# carry: true principal quantum numbers and orbital-type extras. Same subblock l-structure.
const basisset_rich = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 3, 0, 0, Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(a, 4, 0, 0, Base.ImmutableDict(:type => :ionic))
                Quoll.BasisMetadata(a, 5, 1, -1, Base.ImmutableDict(:type => :hydro))
                Quoll.BasisMetadata(a, 5, 1, 0, Base.ImmutableDict(:type => :hydro))
                Quoll.BasisMetadata(a, 5, 1, 1, Base.ImmutableDict(:type => :hydro))
            ],
            b => [
                Quoll.BasisMetadata(b, 4, 0, 0, Base.ImmutableDict(:type => :atomic))
                Quoll.BasisMetadata(b, 5, 1, -1, Base.ImmutableDict(:type => :hydro))
                Quoll.BasisMetadata(b, 5, 1, 0, Base.ImmutableDict(:type => :hydro))
                Quoll.BasisMetadata(b, 5, 1, 1, Base.ImmutableDict(:type => :hydro))
            ],
        ]),
        [a, b, b, a],
    )
end

# As `basisset_rich`, but without any extras — used to check that a cast with no extras on
# either side yields `nothing` rather than empty dictionaries.
const basisset_diff_n = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 3, 0, 0, nothing)
                Quoll.BasisMetadata(a, 4, 0, 0, nothing)
                Quoll.BasisMetadata(a, 5, 1, -1, nothing)
                Quoll.BasisMetadata(a, 5, 1, 0, nothing)
                Quoll.BasisMetadata(a, 5, 1, 1, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 4, 0, 0, nothing)
                Quoll.BasisMetadata(b, 5, 1, -1, nothing)
                Quoll.BasisMetadata(b, 5, 1, 0, nothing)
                Quoll.BasisMetadata(b, 5, 1, 1, nothing)
            ],
        ]),
        [a, b, b, a],
    )
end

# `basisset` with one uniform extras entry added; the subblock structure is unchanged.
function make_basisset_typed(type::Symbol)
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)
    extras = Base.ImmutableDict(:type => type)
    return Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0, extras)
                Quoll.BasisMetadata(a, 2, 0, 0, extras)
                Quoll.BasisMetadata(a, 2, 1, -1, extras)
                Quoll.BasisMetadata(a, 2, 1, 0, extras)
                Quoll.BasisMetadata(a, 2, 1, 1, extras)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, extras)
                Quoll.BasisMetadata(b, 2, 1, -1, extras)
                Quoll.BasisMetadata(b, 2, 1, 0, extras)
                Quoll.BasisMetadata(b, 2, 1, 1, extras)
            ],
        ]),
        [a, b, b, a],
    )
end

const basisset_atomic = make_basisset_typed(:atomic)
const basisset_ionic = make_basisset_typed(:ionic)

# Same layout but a different angular momentum (l = 1 -> l = 2) in the H2 subblock.
const basisset_diff_l = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
                Quoll.BasisMetadata(b, 2, 2, -1, nothing)
                Quoll.BasisMetadata(b, 2, 2, 0, nothing)
                Quoll.BasisMetadata(b, 2, 2, 1, nothing)
            ],
        ]),
        [a, b, b, a],
    )
end

# Same subblock count and l per subblock, but the H2 p subblock holds a different set of m.
const basisset_diff_m = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 1, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, -1, nothing)
                Quoll.BasisMetadata(b, 2, 1, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 2, nothing)
            ],
        ]),
        [a, b, b, a],
    )
end

# H1 has one s shell fewer than in `basisset`: 2 subblocks instead of `basisset`'s 3.
const basisset_fewer_shells = let a = ChemicalSpecies(:H1), b = ChemicalSpecies(:H2)
    Quoll.BasisSetMetadata(
        dictionary([
            a => [
                Quoll.BasisMetadata(a, 2, 0, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, -1, nothing)
                Quoll.BasisMetadata(a, 2, 1, 0, nothing)
                Quoll.BasisMetadata(a, 2, 1, 1, nothing)
            ],
            b => [
                Quoll.BasisMetadata(b, 2, 0, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, -1, nothing)
                Quoll.BasisMetadata(b, 2, 1, 0, nothing)
                Quoll.BasisMetadata(b, 2, 1, 1, nothing)
            ],
        ]),
        [a, b, b, a],
    )
end

@testset "same_basisset" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)

    # Same basis, but a different atom -> species mapping.
    basisset_diff_atoms = Quoll.BasisSetMetadata(basisset.basis, [a, b, a, b])

    @testset "Equal to itself" begin
        @test Quoll.same_basisset(basisset, basisset)
    end

    @testset "m reordering within a subblock is allowed" begin
        @test Quoll.same_basisset(basisset, basisset_reordered_m)
        @test Quoll.same_basisset(basisset_reordered_m, basisset)
    end

    @testset "Extras present on only one side are allowed" begin
        # `basisset` has no extras at all, `basisset_atomic` has :type on every function
        @test Quoll.same_basisset(basisset, basisset_atomic)
        @test Quoll.same_basisset(basisset_atomic, basisset)
    end

    @testset "A shared extras key with differing values is rejected" begin
        @test !Quoll.same_basisset(basisset_atomic, basisset_ionic)
    end

    @testset "Different quantum numbers" begin
        # basisset_degen differs in n, extras and number of functions.
        @test !Quoll.same_basisset(basisset, basisset_degen)
        @test !Quoll.same_basisset(basisset, basisset_diff_l)
        @test !Quoll.same_basisset(basisset, basisset_diff_n)
    end

    @testset "Different atom2species" begin
        @test !Quoll.same_basisset(basisset, basisset_diff_atoms)
    end
end

@testset "cast_basisset" begin
    a = ChemicalSpecies(:H1)
    b = ChemicalSpecies(:H2)

    @testset "n and extras transferred, ordering preserved" begin
        # Cast onto the reordered basis, so that a wrongly "positional" extras transfer or a
        # disturbed ordering would show up.
        cast = Quoll.cast_basisset(basisset_reordered_m, basisset_rich)
        cast_a = Quoll.basis_species(cast, a)
        ref_a = Quoll.basis_species(basisset_reordered_m, a)

        # out's ordering (and hence its SH convention) is preserved
        @test getfield.(cast_a, :m) == getfield.(ref_a, :m)
        @test getfield.(cast_a, :l) == getfield.(ref_a, :l)
        @test getfield.(cast_a, :z) == getfield.(ref_a, :z)

        # n and extras come from in_basisset, subblock-wise
        @test getfield.(cast_a, :n) == [3, 4, 5, 5, 5]
        @test [ex[:type] for ex in getfield.(cast_a, :extras)] ==
            [:atomic, :ionic, :hydro, :hydro, :hydro]

        # atom2species is kept from out_basisset
        @test cast.atom2species == basisset_reordered_m.atom2species

        # the result is now compatible with the basis set it was cast from
        @test Quoll.same_basisset(cast, basisset_rich)
    end

    @testset "Extras are merged, :dgen replaced" begin
        out_basisset = Quoll.BasisSetMetadata(
            dictionary([
                a => [
                    Quoll.BasisMetadata(
                        a, 1, 0, 0, Base.ImmutableDict(:dgen => Symbol(1), :mine => :x)
                    ),
                ],
            ]),
            [a],
        )
        in_basisset = Quoll.BasisSetMetadata(
            dictionary([
                a => [
                    Quoll.BasisMetadata(
                        a, 7, 0, 0, Base.ImmutableDict(:type => :atomic, :dgen => Symbol(2))
                    ),
                ],
            ]),
            [a],
        )

        cast = Quoll.cast_basisset(out_basisset, in_basisset)
        bfunc = Quoll.basis_species(cast, a)[1]

        @test bfunc.n == 7
        @test bfunc.extras[:mine] == :x         # out-only extra survives
        @test bfunc.extras[:type] == :atomic    # in extra is added
        @test bfunc.extras[:dgen] == Symbol(2)  # out's :dgen dropped, in's transferred
    end

    @testset "A clashing extras key warns and in_basisset wins" begin
        # One warning is emitted per subblock, so match on any rather than the exact sequence
        cast = @test_logs (:warn,) match_mode = :any Quoll.cast_basisset(
            basisset_atomic, basisset_ionic
        )
        @test all(ex -> ex[:type] == :ionic, getfield.(Quoll.basis_species(cast, a), :extras))
    end

    @testset "Extras typing" begin
        # Extras on either side => one concrete ImmutableDict type everywhere
        cast = Quoll.cast_basisset(basisset, basisset_rich)
        E = Quoll.BasisMetadata{Base.ImmutableDict{Symbol,Symbol}}
        @test eltype(Quoll.basis_species(cast, a)) == E
        @test eltype(Quoll.basis_species(cast, b)) == E

        # No extras anywhere => nothing, not empty dictionaries
        cast_bare = Quoll.cast_basisset(basisset, basisset_diff_n)
        @test eltype(Quoll.basis_species(cast_bare, a)) == Quoll.BasisMetadata{Nothing}
        @test getfield.(Quoll.basis_species(cast_bare, a), :n) == [3, 4, 5, 5, 5]
    end

    @testset "Structural mismatches throw" begin
        # Differing number of subblocks
        @test_throws ArgumentError Quoll.cast_basisset(basisset, basisset_fewer_shells)
        # Differing angular momentum for a subblock
        @test_throws ArgumentError Quoll.cast_basisset(basisset, basisset_diff_l)
        # Differing set of m within a subblock
        @test_throws ArgumentError Quoll.cast_basisset(basisset, basisset_diff_m)
        # Differing atom2species
        @test_throws ArgumentError Quoll.cast_basisset(
            basisset, Quoll.BasisSetMetadata(basisset.basis, [a, b, a, b])
        )
    end
end