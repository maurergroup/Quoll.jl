# A spin-orbit species with a single shell.
#
# A spin-orbit basis holds the functions of a species twice (up, then down) with equal
# labels, and `share_subblock` compares only (z, n, l, extras)
# (src/core/components/basis.jl). For a species with one shell, the up and the down
# copy are neighbours and merge into one "subblock" of 2(2l + 1) functions, which the
# spherical-harmonics tables cannot index.

@testset "spin-orbit species with a single shell" begin
    kind = Quoll.Hamiltonian(; source=:ref, spin=:soc)
    load(dir) = load_operator(Quoll.Operator, M_DEEPH_SPIN, dir, kind)

    # Control: two shells per species load.
    mktempdir() do dir
        write_deeph_dir(dir, [[0, 1], [0, 1]]; spinful=true)
        @test outcome(() -> load(dir)) == :ok
    end

    # Atom 1 has a single s shell.
    mktempdir() do dir
        write_deeph_dir(dir, [[0], [0, 1]]; spinful=true)
        @test outcome(() -> load(dir)) == BoundsError
        @test_broken outcome(() -> load(dir)) == :ok
    end
end
