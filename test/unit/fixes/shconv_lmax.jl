# A basis with l above the lmax of a spherical harmonics convention.
#
# The DeepH convention is defined up to l = 3 (`default_shconv` in src/operators/deeph.jl).
# Converting a basis with a g shell to DeepH indexes the tables at l = 4 and throws a
# BoundsError, where an error that names the limit is wanted.

@testset "l above the lmax of a convention" begin
    mktempdir() do dir
        write_fhiaims_dir(dir, [[(1, 0), (5, 4)], [(1, 0)]])
        S = canonical(
            load_operator(Quoll.Operator, M_FHI, dir, Quoll.Overlap(; source=:ref))
        )
        to_deeph() = convert_operator(Quoll.Operator, M_DEEPH, S)
        @test outcome(to_deeph) == BoundsError
        @test_broken outcome(to_deeph) == ArgumentError
    end
end
