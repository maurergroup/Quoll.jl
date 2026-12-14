# orbital_types.dat of a spin-orbit DeepH output.
#
# A spin-orbit basis holds the functions of a species twice, up and then down, and the
# blocks in hamiltonians.h5 have twice the size. orbital_types.dat lists every shell once:
# the shells of the first half of the functions (`write_orbital_types` in
# src/operators/deeph.jl).
#
# The writer once took the list of shells, which is not doubled, and kept its first half.
# Half of the shells were lost, the file no longer described the blocks, and Quoll could
# not read its own output back.

@testset "orbital_types.dat of a spin-orbit output" begin
    mktempdir() do dir
        mktempdir() do out
            write_deeph_dir(dir, [[0, 1], [0, 1, 2, 3]]; spinful=true)
            kind = Quoll.Hamiltonian(; source=:ref, spin=:soc)
            H = load_operator(Quoll.Operator, M_DEEPH_SPIN, dir, kind)
            write_operators(M_DEEPH_SPIN, out, [H])

            # The written file is the file of the input, token by token.
            written = readlines(joinpath(out, "orbital_types.dat"))
            @test split.(written) == split.(readlines(joinpath(dir, "orbital_types.dat")))

            # The directory describes its blocks: Quoll reads its own output back, and the
            # blocks are those of the input.
            reread() = canonical(load_operator(Quoll.Operator, M_DEEPH_SPIN, out, kind))
            @test outcome(reread) == :ok
            @test all(
                block(reread(), i, j) == block(canonical(H), i, j) for i in 1:2, j in 1:2
            )
        end
    end
end
