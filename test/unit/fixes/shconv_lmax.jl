# A basis with l above the lmax of a spherical harmonics convention.
#
# The DeepH convention is defined up to l = 3 (`default_shconv` in src/operators/deeph.jl).
# Converting a basis with a g shell to DeepH asks the tables of the convention for l = 4.
# The accessors of the tables (`get_order`, `get_shift` and `get_phase` in
# src/core/components/shconvention.jl) refuse with an error that names the limit. They
# once indexed past the end of the tables (`BoundsError`).

@testset "l above the lmax of a convention" begin
    # A canonical overlap of which atom 1 has an s shell and a shell with l = `l`.
    function to_deeph(l)
        mktempdir() do dir
            write_fhiaims_dir(dir, [[(1, 0), (l + 1, l)], [(1, 0)]])
            S = canonical(
                load_operator(Quoll.Operator, M_FHI, dir, Quoll.Overlap(; source=:ref))
            )
            return convert_operator(Quoll.Operator, M_DEEPH, S)
        end
    end

    # Control: an f shell is within the convention.
    @test outcome(() -> to_deeph(3)) == :ok

    # A g shell is not, and the error says so.
    @test outcome(() -> to_deeph(4)) == ArgumentError
    @test_throws "l = 4" to_deeph(4)
    @test_throws "defined up to l = 3" to_deeph(4)

    # The three accessors, directly.
    deeph = Quoll.default_shconv(Quoll.DeepHSource())
    for accessor in (Quoll.get_order, Quoll.get_shift, Quoll.get_phase)
        @test outcome(() -> accessor(3, 1, deeph)) == :ok
        @test_throws ArgumentError accessor(4, 1, deeph)
    end
end
