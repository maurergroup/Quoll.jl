# Two cutoff rules in one sparsity.
#
# Quoll keeps a pair when d ≤ r_i + r_j (`build_ij2images` in
# src/core/components/sparsity.jl). Its candidates come from a NeighbourLists.jl list built
# at the largest pair cutoff, which keeps d² < cut² (its src/cell_list.jl). A pair exactly
# at the largest cutoff is therefore dropped, and a pair exactly at a smaller cutoff is
# kept.
#
# The positions are integers in a 64 Å cell, so the bins of the neighbour list are 4 Å wide
# and every distance is exact.

@testset "cutoff rule at ties" begin
    H = ChemicalSpecies(:H)
    Li = ChemicalSpecies(:Li)
    atoms = periodic_system(
        [
            H => SA[1.0, 1.0, 1.0]u"Å",
            H => SA[3.0, 1.0, 1.0]u"Å",    # 2 Å from atom 1: the H-H cutoff
            Li => SA[1.0, 33.0, 1.0]u"Å",
            Li => SA[5.0, 33.0, 1.0]u"Å",  # 4 Å from atom 3: the Li-Li cutoff, the largest
        ],
        [SA[64.0, 0.0, 0.0], SA[0.0, 64.0, 0.0], SA[0.0, 0.0, 64.0]]u"Å",
    )
    radii = Dict(H => 1.0u"Å", Li => 2.0u"Å")
    sparsity = Quoll.build_sparsity(Quoll.BlockRealSparsity, atoms, radii)
    kept(i, j) = haskey(sparsity.ij2images, (i, j)) && R0 in sparsity.ij2images[(i, j)]

    @test kept(1, 2)
    @test !kept(3, 4)
    @test_broken kept(3, 4) == kept(1, 2)
end
