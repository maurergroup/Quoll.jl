# Time reversal is refused for collinear spin.
#
# `allows_symmetry` is false for every kind with a spin tag
# (src/core/components/operatorkind.jl). A collinear channel is a real matrix in real
# space, so H(-k) = conj(H(k)) holds for it as it does without spin; only spin-orbit
# coupling breaks this.

@testset "time reversal for collinear spin" begin
    up = Quoll.Hamiltonian(; source=:ref, spin=:up)
    @test Quoll.Parser.allows_time_reversal([Quoll.Hamiltonian(; source=:ref)])
    @test !Quoll.Parser.allows_time_reversal([up])
    @test_broken Quoll.Parser.allows_time_reversal([up])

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
