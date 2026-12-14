# Regression test for the symmetry reduction of a k-point grid on a hexagonal cell.
#
# Silicon carbide has hexagonal axes and a point group without inversion. For such a cell
# the operations that act on k-points (the transposes of the rotations of the crystal, and
# minus each of them under time reversal) differ from the rotations themselves. The grid of
# density 10 reduces to 2,119 k-points with time reversal and crystal symmetry. If the
# check of the reduction rejects it, `construct_kgrid` warns and falls back to the full
# grid of 8,125 k-points.

using Quoll
using LazyArtifacts

using Test
using Main.TestUtils

test_data = artifact"test_data"
tarballs = [
    joinpath(test_data, "siliconcarbide_fhi.tar.gz")
]

setupteardown_tmp(; tarballs=tarballs) do
    dir = joinpath("siliconcarbide_fhi", "siliconcarbide_fhi")
    atoms = Quoll.load_atoms(Quoll.FHIaimsSource(), dir)

    @testset "reduced k-grid" begin
        kgrid = @test_nowarn construct_kgrid(
            atoms; density=10, time_reversal=true, crystal_symmetry=true
        )
        @test kgrid.time_reversal && kgrid.crystal_symmetry
        @test Quoll.get_nkpoints(kgrid) == 2119
        @test sum(kgrid.weights) ≈ 1
    end
end
