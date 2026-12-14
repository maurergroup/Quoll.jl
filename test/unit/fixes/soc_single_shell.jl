# A spin-orbit species with a single shell.
#
# A spin-orbit basis holds the functions of a species twice (up, then down) with equal
# labels, and `share_subblock` compares only (z, n, l, extras)
# (src/core/components/basis.jl). For a species with one shell the up and the down copy
# are neighbours. They are two subblocks all the same, because a subblock holds each m
# once (`get_subblock_ranges`).
#
# Labels alone once decided: the two copies merged into one "subblock" of 2(2l + 1)
# functions, which the spherical-harmonics tables cannot index, and the directory could
# not be loaded.

@testset "spin-orbit species with a single shell" begin
    kind = Quoll.Hamiltonian(; source=:ref, spin=:soc)
    load(dir) = load_operator(Quoll.Operator, M_DEEPH_SPIN, dir, kind)
    deeph = Quoll.default_shconv(Quoll.DeepHSource())

    # Control: two shells per species load.
    mktempdir() do dir
        write_deeph_dir(dir, [[0, 1], [0, 1]]; spinful=true)
        @test outcome(() -> load(dir)) == :ok
    end

    # Atom 1 has a single shell: s, and then p, which the DeepH convention reorders.
    @testset "single shell with l = $l" for l in (0, 1)
        mktempdir() do dir
            blocks = write_deeph_dir(dir, [[l], [0, 1]]; spinful=true)
            @test outcome(() -> load(dir)) == :ok
            H = load(dir)

            # The canonical operator in the convention of the file holds the blocks of
            # the file.
            unmoved = canonical(H; out_shconv=deeph)
            @test all(block(unmoved, i, j) == blocks[(i, j)] for i in 1:2, j in 1:2)

            # In the wiki convention the blocks are the same, with rows and columns moved
            # (the DeepH convention has no phases).
            wiki = canonical(H)
            orders = atom_orders(wiki, deeph)
            @test all(
                block(wiki, i, j)[orders[i], orders[j]] == blocks[(i, j)] for
                i in 1:2, j in 1:2
            )
        end
    end
end
