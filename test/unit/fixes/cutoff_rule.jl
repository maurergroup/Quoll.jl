# The cutoff rule at ties.
#
# Quoll keeps a pair when d ≤ r_i + r_j (`build_ij2images` in
# src/core/components/sparsity.jl). Its candidates come from a NeighbourLists.jl list, which
# keeps d² < cut² (its src/cell_list.jl). The list is therefore built a little beyond the
# largest pair cutoff (`get_nlist_cut`), so that the first rule alone decides: a pair
# exactly at its cutoff is kept, at the largest cutoff as at a smaller one.
#
# The list was once built at the largest cutoff itself, and a pair exactly at that cutoff
# was dropped.
#
# The positions are integers in a 64 Å cell, so the distances at the cutoffs are exact.

@testset "cutoff rule at ties" begin
    H = ChemicalSpecies(:H)
    Li = ChemicalSpecies(:Li)

    # Two H atoms 2 Å apart, and two Li atoms `d` Å apart, far from the H atoms.
    function system(d)
        return periodic_system(
            [
                H => SA[1.0, 1.0, 1.0]u"Å",
                H => SA[3.0, 1.0, 1.0]u"Å",
                Li => SA[1.0, 33.0, 1.0]u"Å",
                Li => SA[1.0 + d, 33.0, 1.0]u"Å",
            ],
            [SA[64.0, 0.0, 0.0], SA[0.0, 64.0, 0.0], SA[0.0, 0.0, 64.0]]u"Å",
        )
    end
    in_cell(images, ij) = haskey(images, ij) && R0 in images[ij]

    @testset "radii per species" begin
        # The H-H cutoff is 2 Å, and the Li-Li cutoff is 4 Å, the largest.
        radii = Dict(H => 1.0u"Å", Li => 2.0u"Å")
        function kept(d, i, j)
            sparsity = Quoll.build_sparsity(Quoll.BlockRealSparsity, system(d), radii)
            return in_cell(sparsity.ij2images, (i, j))
        end

        # A pair exactly at its cutoff is kept, whichever cutoff it is.
        @test kept(4.0, 1, 2)
        @test kept(4.0, 3, 4)

        # The margin of the list does not widen the rule: a pair beyond the largest cutoff
        # by half the margin is in the list and is not kept.
        @test !kept(4.0 * (1 + Quoll.NLIST_MARGIN / 2), 3, 4)
    end

    @testset "radii per subblock" begin
        # Li has two subblocks, with radii of 2 Å and 1 Å: the cutoffs of the Li-Li
        # subblock pairs are 4 Å, 3 Å and 2 Å.
        radii = Dict(H => [1.0u"Å"], Li => [2.0u"Å", 1.0u"Å"])
        function kept(d, i, j, isb, jsb)
            sparsity = Quoll.build_sparsity(Quoll.SubBlockRealSparsity, system(d), radii)
            haskey(sparsity.ij2isbjsb2images, (i, j)) || return false
            return in_cell(sparsity.ij2isbjsb2images[(i, j)], (isb, jsb))
        end

        @test kept(4.0, 1, 2, 1, 1)
        @test kept(4.0, 3, 4, 1, 1)
        @test !kept(4.0, 3, 4, 1, 2)
        @test kept(3.0, 3, 4, 1, 2)
        @test !kept(4.0 * (1 + Quoll.NLIST_MARGIN / 2), 3, 4, 1, 1)
    end
end
