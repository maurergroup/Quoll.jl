#! format: off
using Quoll
using StaticArrays
using Dictionaries
using AtomsBase
using Unitful

using Test
using Main.TestUtils

@testset "BlockRealSparsity" begin

    @testset "From neighbourlist" begin

        @testset "Inside central unit cell" begin
            # |H₁-H₂-----H₃-|H₁-H₂-----H₃-|H₁-H₂-----H₃-|
            # cutoff: --
            cellvecs = SA[
                SA[1.0,   0.0,   0.0],
                SA[0.0, 100.0,   0.0],
                SA[0.0,   0.0, 100.0],
            ]u"Å"

            atoms = periodic_system(
                [
                    ChemicalSpecies(:H) => SA[0.05, 0.00, 0.00]u"Å",
                    ChemicalSpecies(:H) => SA[0.15, 0.00, 0.00]u"Å",
                    ChemicalSpecies(:H) => SA[0.85, 0.00, 0.00]u"Å",
                ],
                cellvecs,
            )
            radii = Dict(ChemicalSpecies(:H) => 0.11u"Å")

            @testset "Non-hermitian" begin
                ref_images = [SA[0, 0, 0], SA[-1, 0, 0], SA[1, 0, 0]]

                ref_ij2images = dictionary([
                    (1, 1) => [SA[0, 0, 0]                           ],
                    (1, 2) => [SA[0, 0, 0]                           ],
                    (1, 3) => [             SA[-1, 0, 0]             ],
                    (2, 1) => [SA[0, 0, 0]                           ],
                    (2, 2) => [SA[0, 0, 0]                           ],
                #(2, 3) => [                                      ],
                    (3, 1) => [                           SA[1, 0, 0]],
                #(3, 2) => [                                      ],
                    (3, 3) => [SA[0, 0, 0]                           ],
                ])

                block_sparsity = Quoll.build_sparsity(
                    Quoll.BlockRealSparsity, atoms, radii, hermitian=false
                )

                @test sort(block_sparsity.images) == sort(ref_images)
                @test sort(keys(block_sparsity.ij2images)) == sort(keys(ref_ij2images))
                for i = 1:3, j = 1:3
                    (i, j) ∈ keys(ref_ij2images) || continue
                    @test sort(block_sparsity.ij2images[(i, j)]) == sort(ref_ij2images[(i, j)])
                end
            end

            @testset "Hermitian" begin
                ref_images = [SA[0, 0, 0], SA[-1, 0, 0], SA[1, 0, 0]]

                ref_ij2images = dictionary([
                    (1, 1) => [SA[0, 0, 0]                           ],
                    (1, 2) => [SA[0, 0, 0]                           ],
                    (1, 3) => [             SA[-1, 0, 0]             ],
                #(2, 1) => [                                      ],
                    (2, 2) => [SA[0, 0, 0]                           ],
                #(2, 3) => [                                      ],
                #(3, 1) => [                                      ],
                #(3, 2) => [                                      ],
                    (3, 3) => [SA[0, 0, 0]                           ],
                ])

                block_sparsity = Quoll.build_sparsity(
                    Quoll.BlockRealSparsity, atoms, radii, hermitian=true
                )

                @test sort(block_sparsity.images) == sort(ref_images)
                @test sort(keys(block_sparsity.ij2images)) == sort(keys(ref_ij2images))
                for i = 1:3, j = 1:3
                    (i, j) ∈ keys(ref_ij2images) || continue
                    @test sort(block_sparsity.ij2images[(i, j)]) == sort(ref_ij2images[(i, j)])
                end
            end
        end

        @testset "Outside central unit cell" begin
            cellvecs = SA[
                SA[1.0, 0.0,   0.0],
                SA[0.0, 1.0,   0.0],
                SA[0.0, 0.0, 100.0],
            ]u"Å"

            atoms = periodic_system(
                [
                    ChemicalSpecies(:H) => SA[1.05, 0.50, 1.00]u"Å",
                    ChemicalSpecies(:H) => SA[1.50, 1.05, 1.00]u"Å",
                ],
                cellvecs,
            )
            radii = Dict(ChemicalSpecies(:H) => 0.4u"Å")

            @testset "Hermitian" begin
                ref_images = [
                    SA[ 0,  0,  0],
                    SA[ 1,  0,  0],
                    SA[-1,  0,  0],
                    SA[ 0,  1,  0],
                    SA[ 0, -1,  0],
                    SA[ 1,  1,  0],
                    SA[-1, -1,  0],
                ]

                ref_ij2images = dictionary([
                    (1, 2) => [
                        SA[ 0,  0,  0],
                        SA[-1,  0,  0],
                        SA[ 0, -1,  0],
                        SA[-1, -1,  0],
                    ]
                    (1, 1) => [SA[0, 0, 0]]
                    (2, 2) => [SA[0, 0, 0]]
                ])

                block_sparsity = Quoll.build_sparsity(
                    Quoll.BlockRealSparsity, atoms, radii, hermitian=true
                )

                @test sort(block_sparsity.images) == sort(ref_images)
                @test sort(keys(block_sparsity.ij2images)) == sort(keys(ref_ij2images))
                for i = 1:2, j = 1:2
                    (i, j) ∈ keys(ref_ij2images) || continue
                    @test sort(block_sparsity.ij2images[(i, j)]) == sort(ref_ij2images[(i, j)])
                end
            end
        end

        @testset "Pair at the cutoff" begin
            # H₁--H₂ and, far from them, Li₃----Li₄ at a distance d. The coordinates are
            # integers, so that the distances are exact:
            #     d(1, 2) = 2, d(3, 4) = d
            # while the cutoffs are
            #     H-H = 2, H-Li = 3, Li-Li = 4 (the largest)
            cellvecs = SA[
                SA[64.0,  0.0,  0.0],
                SA[ 0.0, 64.0,  0.0],
                SA[ 0.0,  0.0, 64.0],
            ]u"Å"

            function make_atoms(d)
                return periodic_system(
                    [
                        ChemicalSpecies(:H)  => SA[1.0,      1.0, 1.0]u"Å",
                        ChemicalSpecies(:H)  => SA[3.0,      1.0, 1.0]u"Å",
                        ChemicalSpecies(:Li) => SA[1.0,     33.0, 1.0]u"Å",
                        ChemicalSpecies(:Li) => SA[1.0 + d, 33.0, 1.0]u"Å",
                    ],
                    cellvecs,
                )
            end
            radii = Dict(ChemicalSpecies(:H) => 1.0u"Å", ChemicalSpecies(:Li) => 2.0u"Å")

            # A pair at a distance equal to the sum of its radii is retained, whether that
            # sum is the largest cutoff (Li-Li) or not (H-H)
            ref_ij2images = dictionary([
                (1, 1) => [SA[0, 0, 0]],
                (1, 2) => [SA[0, 0, 0]],
                (2, 2) => [SA[0, 0, 0]],
                (3, 3) => [SA[0, 0, 0]],
                (3, 4) => [SA[0, 0, 0]],
                (4, 4) => [SA[0, 0, 0]],
            ])

            block_sparsity = Quoll.build_sparsity(
                Quoll.BlockRealSparsity, make_atoms(4.0), radii, hermitian=true
            )

            @test sort(keys(block_sparsity.ij2images)) == sort(keys(ref_ij2images))
            for ij in keys(ref_ij2images)
                ij ∈ keys(block_sparsity.ij2images) || continue
                @test sort(block_sparsity.ij2images[ij]) == sort(ref_ij2images[ij])
            end

            # A pair beyond the sum of its radii is not retained, even if it is still
            # within the cutoff of the neighbour list (see `Quoll.NLIST_MARGIN`)
            d = 4.0 * (1 + Quoll.NLIST_MARGIN / 2)
            block_sparsity = Quoll.build_sparsity(
                Quoll.BlockRealSparsity, make_atoms(d), radii, hermitian=true
            )
            @test (3, 4) ∉ keys(block_sparsity.ij2images)
        end
    end

    @testset "From CSCRealSparsity" begin
        rowval = [1, 1, 2, 1, 1, 1]
        colcellptr = zeros(Int, 2, 3, 2)
        colcellptr[1, :, :] = [1 2; 4 0; 5 6]
        colcellptr[2, :, :] = [1 3; 4 -1; 5 6]
        images = [SA[0, 0, 0], SA[0, 0, 1], SA[0, 0, -1]]
        basis2atom = [1, 2]

        ref_images = [SA[0, 0, 0], SA[0, 0, 1], SA[0, 0, -1]]

        ref_ij2images = dictionary([
            (1, 1) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 0, -1]],
            (1, 2) => [SA[0, 0, 0],              SA[0, 0, -1]],
           #(2, 1) => [                                      ],
            (2, 2) => [SA[0, 0, 0]                           ],
        ])

        block_sparsity = Quoll.BlockRealSparsity(colcellptr, rowval, images, basis2atom)

        @test block_sparsity.hermitian == true
        @test sort(block_sparsity.images) == sort(ref_images)
        @test sort(keys(block_sparsity.ij2images)) == sort(keys(ref_ij2images))

        for i in 1:2, j in 1:2
            (i, j) ∈ keys(ref_ij2images) || continue
            @test sort(block_sparsity.ij2images[(i, j)]) == sort(ref_ij2images[(i, j)])
        end

    end

end

# Compare two dictionaries of image lists, ignoring the order of both
function test_isbjsb2images(isbjsb2images, ref_isbjsb2images)
    @test sort(keys(isbjsb2images)) == sort(keys(ref_isbjsb2images))
    for isbjsb in keys(ref_isbjsb2images)
        isbjsb ∈ keys(isbjsb2images) || continue
        @test sort(isbjsb2images[isbjsb]) == sort(ref_isbjsb2images[isbjsb])
    end
end

# Assert two SubBlockRealSparsity objects are equal (ignoring image ordering)
function test_same_subblock_sparsity(a, b)
    @test a.hermitian == b.hermitian
    @test sort(a.images) == sort(b.images)
    @test sort(keys(a.ij2images)) == sort(keys(b.ij2images))
    for ij in keys(b.ij2images)
        ij ∈ keys(a.ij2images) || continue
        @test sort(a.ij2images[ij]) == sort(b.ij2images[ij])
    end
    @test sort(keys(a.ij2isbjsb2images)) == sort(keys(b.ij2isbjsb2images))
    for ij in keys(b.ij2isbjsb2images)
        ij ∈ keys(a.ij2isbjsb2images) || continue
        test_isbjsb2images(a.ij2isbjsb2images[ij], b.ij2isbjsb2images[ij])
    end
end

@testset "SubBlockRealSparsity" begin

    @testset "From neighbourlist" begin

        # |H₁-H₂-----H₃-|H₁-H₂-----H₃-|H₁-H₂-----H₃-|
        # s cutoff: --
        # p cutoff: -
        cellvecs = SA[
            SA[1.0,   0.0,   0.0],
            SA[0.0, 100.0,   0.0],
            SA[0.0,   0.0, 100.0],
        ]u"Å"

        atoms = periodic_system(
            [
                ChemicalSpecies(:H) => SA[0.05, 0.00, 0.00]u"Å",
                ChemicalSpecies(:H) => SA[0.15, 0.00, 0.00]u"Å",
                ChemicalSpecies(:H) => SA[0.85, 0.00, 0.00]u"Å",
            ],
            cellvecs,
        )

        # Two subblocks per atom: 1s with a radius of 0.11 Å (isb = 1) and 2p with a radius
        # of 0.045 Å (isb = 2), passed as a per-subblock radii vector [s, p] per species. The
        # subblock pair cutoffs are therefore
        #     ss = 0.22, sp = ps = 0.155, pp = 0.09
        # while the interatomic distances are
        #     d(i, i) = 0.00, d(1, 2) = 0.10, d(1, 3) = 0.20 (across the cell boundary)
        # Since the largest radius matches the radius used for BlockRealSparsity above, the
        # atom pair level of the two sparsities is expected to agree
        H = ChemicalSpecies(:H)
        radii = dictionary([H => [0.11, 0.045]])

        # A basis set carrying the same radii in :radius extras: the convenience form should
        # build the identical sparsity via get_subblock_radii
        extras_s = Base.ImmutableDict(:radius => Symbol(0.11))
        extras_p = Base.ImmutableDict(:radius => Symbol(0.045))
        basisset = Quoll.BasisSetMetadata(
            Base.ImmutableDict(
                H => [
                    Quoll.BasisMetadata(H, 1, 0,  0, extras_s),
                    Quoll.BasisMetadata(H, 2, 1, -1, extras_p),
                    Quoll.BasisMetadata(H, 2, 1,  0, extras_p),
                    Quoll.BasisMetadata(H, 2, 1,  1, extras_p),
                ],
            ),
            species(atoms, :),
        )

        ref_images = [SA[0, 0, 0], SA[-1, 0, 0], SA[1, 0, 0]]

        @testset "Non-hermitian" begin
            ref_ij2images = dictionary([
                (1, 1) => [SA[0, 0, 0]                           ],
                (1, 2) => [SA[0, 0, 0]                           ],
                (1, 3) => [             SA[-1, 0, 0]             ],
                (2, 1) => [SA[0, 0, 0]                           ],
                (2, 2) => [SA[0, 0, 0]                           ],
               #(2, 3) => [                                      ],
                (3, 1) => [                           SA[1, 0, 0]],
               #(3, 2) => [                                      ],
                (3, 3) => [SA[0, 0, 0]                           ],
            ])

            # On-site: every subblock pair is within its cutoff (d = 0)
            ref_onsite = dictionary([
                (1, 1) => [SA[0, 0, 0]],
                (1, 2) => [SA[0, 0, 0]],
                (2, 1) => [SA[0, 0, 0]],
                (2, 2) => [SA[0, 0, 0]],
            ])

            ref_ij2isbjsb2images = dictionary([
                (1, 1) => ref_onsite,
                # d = 0.10: within ss and sp, but beyond pp
                (1, 2) => dictionary([
                    (1, 1) => [SA[0, 0, 0]],
                    (1, 2) => [SA[0, 0, 0]],
                    (2, 1) => [SA[0, 0, 0]],
                ]),
                # d = 0.20: within ss only
                (1, 3) => dictionary([
                    (1, 1) => [SA[-1, 0, 0]],
                ]),
                (2, 1) => dictionary([
                    (1, 1) => [SA[0, 0, 0]],
                    (1, 2) => [SA[0, 0, 0]],
                    (2, 1) => [SA[0, 0, 0]],
                ]),
                (2, 2) => ref_onsite,
                (3, 1) => dictionary([
                    (1, 1) => [SA[1, 0, 0]],
                ]),
                (3, 3) => ref_onsite,
            ])

            subblock_sparsity = Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, atoms, radii, hermitian=false
            )

            @test subblock_sparsity.hermitian == false
            @test sort(subblock_sparsity.images) == sort(ref_images)
            @test sort(keys(subblock_sparsity.ij2images)) == sort(keys(ref_ij2images))
            for i = 1:3, j = 1:3
                (i, j) ∈ keys(ref_ij2images) || continue
                @test sort(subblock_sparsity.ij2images[(i, j)]) == sort(ref_ij2images[(i, j)])
            end

            @test sort(keys(subblock_sparsity.ij2isbjsb2images)) ==
                sort(keys(ref_ij2isbjsb2images))
            for ij in keys(ref_ij2isbjsb2images)
                ij ∈ keys(subblock_sparsity.ij2isbjsb2images) || continue
                test_isbjsb2images(
                    subblock_sparsity.ij2isbjsb2images[ij], ref_ij2isbjsb2images[ij]
                )
            end

            # The basis set convenience form builds the identical sparsity
            subblock_sparsity_bs = Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, atoms, basisset, hermitian=false
            )
            test_same_subblock_sparsity(subblock_sparsity_bs, subblock_sparsity)
        end

        @testset "Hermitian" begin
            ref_ij2images = dictionary([
                (1, 1) => [SA[0, 0, 0]                           ],
                (1, 2) => [SA[0, 0, 0]                           ],
                (1, 3) => [             SA[-1, 0, 0]             ],
               #(2, 1) => [                                      ],
                (2, 2) => [SA[0, 0, 0]                           ],
               #(2, 3) => [                                      ],
               #(3, 1) => [                                      ],
               #(3, 2) => [                                      ],
                (3, 3) => [SA[0, 0, 0]                           ],
            ])

            # On-site: only the upper subblock triangle is stored when hermitian
            ref_onsite = dictionary([
                (1, 1) => [SA[0, 0, 0]],
                (1, 2) => [SA[0, 0, 0]],
               #(2, 1) => [             ],
                (2, 2) => [SA[0, 0, 0]],
            ])

            ref_ij2isbjsb2images = dictionary([
                (1, 1) => ref_onsite,
                # Off-site subblock pairs are stored in full
                (1, 2) => dictionary([
                    (1, 1) => [SA[0, 0, 0]],
                    (1, 2) => [SA[0, 0, 0]],
                    (2, 1) => [SA[0, 0, 0]],
                ]),
                (1, 3) => dictionary([
                    (1, 1) => [SA[-1, 0, 0]],
                ]),
                (2, 2) => ref_onsite,
                (3, 3) => ref_onsite,
            ])

            subblock_sparsity = Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, atoms, radii, hermitian=true
            )

            @test subblock_sparsity.hermitian == true
            @test sort(subblock_sparsity.images) == sort(ref_images)
            @test sort(keys(subblock_sparsity.ij2images)) == sort(keys(ref_ij2images))
            for i = 1:3, j = 1:3
                (i, j) ∈ keys(ref_ij2images) || continue
                @test sort(subblock_sparsity.ij2images[(i, j)]) == sort(ref_ij2images[(i, j)])
            end

            @test sort(keys(subblock_sparsity.ij2isbjsb2images)) ==
                sort(keys(ref_ij2isbjsb2images))
            for ij in keys(ref_ij2isbjsb2images)
                ij ∈ keys(subblock_sparsity.ij2isbjsb2images) || continue
                test_isbjsb2images(
                    subblock_sparsity.ij2isbjsb2images[ij], ref_ij2isbjsb2images[ij]
                )
            end

            # The basis set convenience form builds the identical sparsity
            subblock_sparsity_bs = Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, atoms, basisset, hermitian=true
            )
            test_same_subblock_sparsity(subblock_sparsity_bs, subblock_sparsity)
        end

        @testset "Invalid radii" begin
            # Per-species scalar radii cannot resolve subblocks (no subblock count)
            @test_throws ArgumentError Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, atoms, Dict(H => 0.11u"Å")
            )
            @test_throws ArgumentError Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, atoms, Dict(H => 0.11)
            )

            # Basis functions without a :radius entry cannot resolve subblock cutoffs either,
            # whether or not they carry any other extras
            extras_noradius = Base.ImmutableDict(:type => :atomic)
            for extras in (extras_noradius, nothing)
                basisset_noradius = Quoll.BasisSetMetadata(
                    Base.ImmutableDict(
                        H => [
                            Quoll.BasisMetadata(H, 1, 0,  0, extras),
                            Quoll.BasisMetadata(H, 2, 1, -1, extras),
                            Quoll.BasisMetadata(H, 2, 1,  0, extras),
                            Quoll.BasisMetadata(H, 2, 1,  1, extras),
                        ],
                    ),
                    species(atoms, :),
                )

                @test_throws ArgumentError Quoll.build_sparsity(
                    Quoll.SubBlockRealSparsity, atoms, basisset_noradius
                )
            end
        end

        @testset "Pair at the cutoff" begin
            # H₁--H₂ and, far from them, Li₃----Li₄ at a distance d. The coordinates are
            # integers, so that the distances are exact:
            #     d(1, 2) = 2, d(3, 4) = d
            cellvecs = SA[
                SA[64.0,  0.0,  0.0],
                SA[ 0.0, 64.0,  0.0],
                SA[ 0.0,  0.0, 64.0],
            ]u"Å"
            Li = ChemicalSpecies(:Li)

            function make_atoms(d)
                return periodic_system(
                    [
                        H  => SA[1.0,      1.0, 1.0]u"Å",
                        H  => SA[3.0,      1.0, 1.0]u"Å",
                        Li => SA[1.0,     33.0, 1.0]u"Å",
                        Li => SA[1.0 + d, 33.0, 1.0]u"Å",
                    ],
                    cellvecs,
                )
            end

            # One subblock for H with a radius of 1 Å, and two for Li: s with a radius of
            # 2 Å (isb = 1) and p with a radius of 1 Å (isb = 2). The subblock pair cutoffs
            # are therefore
            #     H-H: ss = 2
            #     Li-Li: ss = 4 (the largest), sp = ps = 3, pp = 2
            radii = dictionary([H => [1.0], Li => [2.0, 1.0]])

            ref_onsite_H = dictionary([
                (1, 1) => [SA[0, 0, 0]],
            ])
            ref_onsite_Li = dictionary([
                (1, 1) => [SA[0, 0, 0]],
                (1, 2) => [SA[0, 0, 0]],
                (2, 2) => [SA[0, 0, 0]],
            ])

            # d = 4: H-H and Li-Li are both at their ss cutoff, and are retained
            ref_ij2isbjsb2images = dictionary([
                (1, 1) => ref_onsite_H,
                (1, 2) => dictionary([
                    (1, 1) => [SA[0, 0, 0]],
                ]),
                (2, 2) => ref_onsite_H,
                (3, 3) => ref_onsite_Li,
                (3, 4) => dictionary([
                    (1, 1) => [SA[0, 0, 0]],
                ]),
                (4, 4) => ref_onsite_Li,
            ])

            subblock_sparsity = Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, make_atoms(4.0), radii, hermitian=true
            )

            @test sort(keys(subblock_sparsity.ij2isbjsb2images)) ==
                sort(keys(ref_ij2isbjsb2images))
            for ij in keys(ref_ij2isbjsb2images)
                ij ∈ keys(subblock_sparsity.ij2isbjsb2images) || continue
                test_isbjsb2images(
                    subblock_sparsity.ij2isbjsb2images[ij], ref_ij2isbjsb2images[ij]
                )
            end

            # d = 3: Li-Li is at its sp cutoff, so sp and ps are retained besides ss
            ref_ij2isbjsb2images = dictionary([
                (1, 1) => ref_onsite_H,
                (1, 2) => dictionary([
                    (1, 1) => [SA[0, 0, 0]],
                ]),
                (2, 2) => ref_onsite_H,
                (3, 3) => ref_onsite_Li,
                (3, 4) => dictionary([
                    (1, 1) => [SA[0, 0, 0]],
                    (1, 2) => [SA[0, 0, 0]],
                    (2, 1) => [SA[0, 0, 0]],
                ]),
                (4, 4) => ref_onsite_Li,
            ])

            subblock_sparsity = Quoll.build_sparsity(
                Quoll.SubBlockRealSparsity, make_atoms(3.0), radii, hermitian=true
            )

            @test sort(keys(subblock_sparsity.ij2isbjsb2images)) ==
                sort(keys(ref_ij2isbjsb2images))
            for ij in keys(ref_ij2isbjsb2images)
                ij ∈ keys(subblock_sparsity.ij2isbjsb2images) || continue
                test_isbjsb2images(
                    subblock_sparsity.ij2isbjsb2images[ij], ref_ij2isbjsb2images[ij]
                )
            end
        end
    end

end

@testset "get_iexternal2ilocal" begin
    ij2images = dictionary([
        (1, 1) => [SA[0, 0, 1], SA[0, 0, -1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0]],
        (1, 2) => [SA[0, 0, 1], SA[0, 0, 0]],
        (2, 1) => [SA[0, 0, 0], SA[0, 0, -1]],
        (2, 2) => [SA[0, 0, 1], SA[0, 0, -1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0]],
    ])
    images = [
        SA[ 0,  0,  0],
        SA[ 0,  0,  1],
        SA[ 0,  0, -1],
        SA[-1,  1,  0],
        SA[ 1, -1,  0],
    ]
    hermitian = false

    sparsity = Quoll.BlockRealSparsity(ij2images, images, hermitian)
    n = nothing

    ref_iexternal2ilocal = dictionary([
        (1, 1) => [3, 1, 2, 4, 5],
        (1, 2) => [2, 1, n, n, n],
        (2, 1) => [1, n, 2, n, n],
        (2, 2) => [3, 1, 2, 4, 5],
    ])

    iexternal2ilocal = Quoll.get_iexternal2ilocal(images, sparsity)
    @test sort(keys(iexternal2ilocal)) == sort(keys(ref_iexternal2ilocal))
    for i in 1:2, j in 1:2
        (i, j) ∈ keys(ref_iexternal2ilocal) || continue
        @test iexternal2ilocal[(i, j)] == ref_iexternal2ilocal[(i, j)]
    end

    # ij2images = dictionary([
    #     (1, 1) => [SA[0, 0, 1], SA[0, 0, -1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0]],
    #     (1, 2) => [SA[0, 0, 1], SA[0, 0, 0]],
    #     (2, 1) => [SA[0, 0, 0], SA[0, 0, -1]],
    #     (2, 2) => [SA[0, 0, 1], SA[0, 0, -1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0]],
    # ])
    # images = [
    #     SA[ 0,  0,  0],
    #     SA[ 0,  0,  1],
    #     SA[ 0,  0, -1],
    #     SA[-1,  1,  0],
    #     SA[ 1, -1,  0],
    # ]
    ref_iexternal2imlocal = dictionary([
        (1, 1) => [3, 2, 1, 5, 4],
        (1, 2) => [2, n, 1, n, n],
        (2, 1) => [1, 2, n, n ,n],
        (2, 2) => [3, 2, 1, 5, 4],
    ])

    iexternal2imlocal = Quoll.get_iexternal2imlocal(images, sparsity)
    @test sort(keys(iexternal2imlocal)) == sort(keys(ref_iexternal2imlocal))
    for i in 1:2, j in 1:2
        (i, j) ∈ keys(ref_iexternal2imlocal) || continue
        @test iexternal2imlocal[(i, j)] == ref_iexternal2imlocal[(i, j)]
    end
end

@testset "get_ilocal2iexternal" begin
    ij2images = dictionary([
        (1, 1) => [SA[0, 0, 1], SA[0, 0, -1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0]],
        (1, 2) => [SA[0, 0, 1], SA[0, 0, 0]],
        (2, 1) => [SA[0, 0, 0], SA[0, 0, -1]],
        (2, 2) => [SA[0, 0, 1], SA[0, 0, -1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0]],
    ])
    images = [
        SA[ 0,  0,  0],
        SA[ 0,  0,  1],
        SA[ 0,  0, -1],
        SA[-1,  1,  0],
        SA[ 1, -1,  0],
    ]
    hermitian = false

    sparsity = Quoll.BlockRealSparsity(ij2images, images, hermitian)
    n = nothing

    ref_ilocal2iexternal = dictionary([
        (1, 1) => [2, 3, 1, 4, 5],
        (1, 2) => [2, 1],
        (2, 1) => [1, 3],
        (2, 2) => [2, 3, 1, 4, 5],
    ])

    ilocal2iexternal = Quoll.get_ilocal2iexternal(images, sparsity)
    @test sort(keys(ilocal2iexternal)) == sort(keys(ref_ilocal2iexternal))
    for i in 1:2, j in 1:2
        (i, j) ∈ keys(ref_ilocal2iexternal) || continue
        @test ilocal2iexternal[(i, j)] == ref_ilocal2iexternal[(i, j)]
    end

    ref_imlocal2iexternal = dictionary([
        (1, 1) => [3, 2, 1, 5, 4],
        (1, 2) => [3, 1],
        (2, 1) => [1, 2],
        (2, 2) => [3, 2, 1, 5, 4],
    ])

    imlocal2iexternal = Quoll.get_imlocal2iexternal(images, sparsity)
    @test sort(keys(imlocal2iexternal)) == sort(keys(ref_imlocal2iexternal))
    for i in 1:2, j in 1:2
        (i, j) ∈ keys(ref_imlocal2iexternal) || continue
        @test imlocal2iexternal[(i, j)] == ref_imlocal2iexternal[(i, j)]
    end
end

@testset "get_ilocal2imlocal" begin
    nhij2images = dictionary([
        (1, 1) => [SA[0, 0, 1], SA[0, 0, -1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0]],
        (1, 2) => [SA[0, 0, 1], SA[0, 0, 0]],
        (2, 1) => [SA[0, 0, 0], SA[0, 0, -1]],
        (2, 2) => [SA[0, 0, 1], SA[0, 0, 0], SA[-1, 1, 0], SA[1, -1, 0], SA[0, 0, -1]],
    ])
    images = [
        SA[ 0,  0,  0],
        SA[ 0,  0,  1],
        SA[ 0,  0, -1],
        SA[-1,  1,  0],
        SA[ 1, -1,  0],
    ]

    nhsparsity = Quoll.BlockRealSparsity(nhij2images, images, false)
    n = nothing

    @testset "Onsite" begin
        ref_onsite_ilocal2imlocal = dictionary([
            1 => [2, 1, 3, 5, 4],
            2 => [5, 2, 4, 3, 1],
        ])

        onsite_ilocal2imlocal = Quoll.get_onsite_ilocal2imlocal(nhsparsity)
        @test sort(keys(onsite_ilocal2imlocal)) == sort(keys(ref_onsite_ilocal2imlocal))
        for i in keys(ref_onsite_ilocal2imlocal)
            @test onsite_ilocal2imlocal[i] == ref_onsite_ilocal2imlocal[i]
        end
    end

    @testset "Non-hermitian" begin
        ref_ilocal2imlocal = dictionary([
            (1, 1) => [2, 1, 3, 5, 4],
            (1, 2) => [2, 1],
            (2, 1) => [2, 1],
            (2, 2) => [5, 2, 4, 3, 1],
        ])

        ilocal2imlocal = Quoll.get_ilocal2imlocal(nhsparsity)
        @test sort(keys(ilocal2imlocal)) == sort(keys(ref_ilocal2imlocal))
        for ij in keys(ref_ilocal2imlocal)
            @test ilocal2imlocal[ij] == ref_ilocal2imlocal[ij]
        end
    end

end

@testset "convert_to_hermitian" begin
    ij2images = dictionary([
        (1, 1) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
        (1, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0]],
        (2, 1) => [SA[0, 0, 0], SA[0, 0, -1], SA[0, -1, 0]],
        (2, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    ])
    images = [
        SA[0,  0,  0],
        SA[0,  0,  1],
        SA[0,  1,  0],
        SA[0,  0, -1],
        SA[0, -1,  0],
    ]
    hermitian = false

    nhsparsity = Quoll.BlockRealSparsity(ij2images, images, hermitian)
    hsparsity = Quoll.convert_to_hermitian(nhsparsity)

    ref_ij2images = dictionary([
        (1, 1) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
        (1, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0]],
       #(2, 1) => [],
        (2, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    ])

    @test sort(hsparsity.images) == sort(images)
    @test sort(keys(hsparsity.ij2images)) == sort(keys(ref_ij2images))
    for ij in keys(ref_ij2images)
        @test sort(hsparsity.ij2images[ij]) == sort(ref_ij2images[ij])
    end
end

@testset "convert_to_nonhermitian" begin

    ij2images = dictionary([
        (1, 1) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
        (1, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0]],
       #(2, 1) => [],
        (2, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    ])
    images = [
        SA[0,  0,  0],
        SA[0,  0,  1],
        SA[0,  1,  0],
        SA[0,  0, -1],
        SA[0, -1,  0],
    ]
    hermitian = true

    hsparsity = Quoll.BlockRealSparsity(ij2images, images, hermitian)
    nhsparsity = Quoll.convert_to_nonhermitian(hsparsity)

    ref_ij2images = dictionary([
        (1, 1) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
        (1, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0]],
        (2, 1) => [SA[0, 0, 0], SA[0, 0, -1], SA[0, -1, 0]],
        (2, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    ])

    @test sort(keys(nhsparsity.ij2images)) == sort(keys(ref_ij2images))
    for ij in keys(ref_ij2images)
        @test sort(nhsparsity.ij2images[ij]) == sort(ref_ij2images[ij])
    end

    # Tests for other hermicity types. Now we just assume that the hermicity
    # implies i ≤ j
    # @testset "Mixed" begin
    #     ij2images = dictionary([
    #         (1, 1) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    #         (1, 2) => [SA[0, 0, 0], SA[0, 0, 1]],
    #         (2, 1) => [SA[0, 0, 0], SA[0, -1, 0]],
    #         (2, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    #     ])
    #     images = [
    #         SA[0,  0,  0],
    #         SA[0,  0,  1],
    #         SA[0,  1,  0],
    #         SA[0,  0, -1],
    #         SA[0, -1,  0],
    #     ]
    #     hermitian = true
    #     hsparsity = Quoll.BlockRealSparsity(ij2images, images, hermitian)
    #     nhsparsity = Quoll.convert_to_nonhermitian(hsparsity)

    #     # On-site still contain redundant images
    #     ref_ij2images = dictionary([
    #         (1, 1) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    #         (1, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0]],
    #         (2, 1) => [SA[0, 0, 0], SA[0, 0, -1], SA[0, -1, 0]],
    #         (2, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 1, 0], SA[0, 0, -1], SA[0, -1, 0]],
    #     ])
    #     @test sort(keys(nhsparsity.ij2images)) == sort(keys(ref_ij2images))
    #     @test sort(nhsparsity.images) == sort(images)
    #     for ij in keys(ref_ij2images)
    #         @test sort(nhsparsity.ij2images[ij]) == sort(ref_ij2images[ij])
    #     end
    # end

end

@testset "make_onsite_nonhermitian!" begin
    ij2images = dictionary([
        (1, 1) => [SA[0, 0, 0], SA[1, 0, 0]],
        (1, 2) => [SA[0, 0, 0], SA[1, 0, 0]],
       #(2, 1) => [],
        (2, 2) => [SA[0, 0, 0], SA[0, 0, 1]],
    ])

    ref_ij2images = dictionary([
        (1, 1) => [SA[0, 0, 0], SA[1, 0, 0], SA[-1, 0, 0]],
        (1, 2) => [SA[0, 0, 0], SA[1, 0, 0]],
       #(2, 1) => [],
        (2, 2) => [SA[0, 0, 0], SA[0, 0, 1], SA[0, 0, -1]],
    ])

    Quoll.make_onsite_nonhermitian!(ij2images)
    for i in 1:2
        @test sort(ij2images[(i, i)]) == sort(ref_ij2images[(i, i)])
    end
end
