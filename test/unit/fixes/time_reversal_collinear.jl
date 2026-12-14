# Time reversal for collinear spin.
#
# A channel of a collinear calculation is a real matrix in real space, so
# H(-k) = conj(H(k)) holds for it as it does without spin; spin-orbit coupling alone breaks
# this. So time reversal is allowed for the spin tags `:up` and `:down` and refused for
# `:soc` (`allows_time_reversal` in src/parser/methods.jl).
#
# Crystal symmetry stays off for every spin tag: the cell that Spglib gets knows nothing
# of the magnetic moments (`allows_symmetry` in src/core/components/operatorkind.jl).
#
# Time reversal was once refused for every kind with a spin tag.

@testset "time reversal for collinear spin" begin
    nospin = Quoll.Hamiltonian(; source=:ref)
    up = Quoll.Hamiltonian(; source=:ref, spin=:up)
    down = Quoll.Hamiltonian(; source=:ref, spin=:down)
    soc = Quoll.Hamiltonian(; source=:ref, spin=:soc)

    @test Quoll.Parser.allows_time_reversal([nospin])
    @test Quoll.Parser.allows_time_reversal([up])
    @test Quoll.Parser.allows_time_reversal([up, down])
    @test !Quoll.Parser.allows_time_reversal([soc])
    @test !Quoll.Parser.allows_time_reversal([up, soc])

    # Crystal symmetry: off for every spin tag (here without a projection).
    @test Quoll.Parser.allows_crystal_symmetry([nospin], nothing)
    @test !Quoll.Parser.allows_crystal_symmetry([up], nothing)
    @test !Quoll.Parser.allows_crystal_symmetry([soc], nothing)

    # The symmetry itself, on a Hamiltonian with five matrix cells. A collinear channel
    # loads, but Quoll cannot convert it to the canonical format, and says so:
    # `convert_spins_source` has methods for DeepH only (src/conversions/deeph.jl). So the
    # same numbers are read without a spin tag; the identity needs only a real matrix.
    mktempdir() do dir
        cells = [SA[0, 0, 0], SA[1, 0, 0], SA[-1, 0, 0], SA[0, 1, 1], SA[0, -1, -1]]
        write_fhiaims_dir(
            dir, SHELLS; cells=cells, files=("rs_hamiltonian.out", "rs_hamiltonian_up.out")
        )
        H_up = load_operator(Quoll.Operator, M_FHI_SPIN, dir, up)
        H_nospin = load_operator(
            Quoll.Operator, M_FHI, dir, Quoll.Hamiltonian(; source=:ref)
        )
        @test Quoll.unwrap_data(Quoll.op_data(H_up)) ==
            Quoll.unwrap_data(Quoll.op_data(H_nospin))
        @test outcome(() -> canonical(H_up)) == ArgumentError
        @test_throws "collinear" canonical(H_up)

        H = canonical(H_nospin)
        dense(k) = Quoll.unwrap_data(
            Quoll.op_data(
                only(
                    fourier_transform(
                        Quoll.Operator, Quoll.CanonicalDenseRecipMetadata, H, k
                    ),
                ),
            ),
        )
        k = SA[0.1, 0.2, 0.3]
        @test dense(-k) ≈ conj(dense(k))
        @test !(dense(k) ≈ conj(dense(k)))
    end
end
