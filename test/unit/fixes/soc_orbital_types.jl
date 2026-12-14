# The DeepH writer truncates orbital_types.dat for spin-orbit data.
#
# The writer takes the l of each subblock and, for a spin-orbit kind, keeps the first half
# of the list, "because basisset.basis contains both up and down spin basis functions"
# (`write_orbital_types` in src/operators/deeph.jl). But `get_angular_momenta` already
# returns one entry per distinct subblock (src/core/components/basis.jl), and the up and
# down copies are equal, so the list is not doubled. Half of the shells are lost. The
# Bi2Te3 regression test compares only hamiltonians.h5.

@testset "orbital_types.dat of a spin-orbit output" begin
    mktempdir() do dir
        mktempdir() do out
            write_deeph_dir(dir, [[0, 1], [0, 1, 2, 3]]; spinful=true)
            kind = Quoll.Hamiltonian(; source=:ref, spin=:soc)
            H = load_operator(Quoll.Operator, M_DEEPH_SPIN, dir, kind)
            write_operators(M_DEEPH_SPIN, out, [H])

            written = readlines(joinpath(out, "orbital_types.dat"))
            @test written == ["0", "0\t1"]
            @test_broken split.(written) ==
                split.(readlines(joinpath(dir, "orbital_types.dat")))

            # The blocks are written in full, so the directory no longer describes them.
            reread = outcome(
                () -> canonical(load_operator(Quoll.Operator, M_DEEPH_SPIN, out, kind))
            )
            @test reread != :ok
            @info "Reading Quoll's own spin-orbit output back gives" reread
        end
    end
end
