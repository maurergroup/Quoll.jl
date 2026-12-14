# An overlap with a spin tag cannot be loaded.
#
# `SpinsMetadata(source, kind, basis)` has a method for `Hamiltonian` only
# (src/core/components/spin.jl). Quoll lists the spin overlap kinds as available for
# DeepH (spin-orbit) and FHI-aims (collinear), and loading any of them throws.

@testset "overlap with a spin tag" begin
    # DeepH, spin-orbit: overlaps.h5 holds the spinless overlap.
    mktempdir() do dir
        write_deeph_dir(dir, [[0, 1], [0, 1]]; spinful=true, overlap=true)
        kind = Quoll.Overlap(; source=:ref, spin=:soc)
        load() = load_operator(Quoll.Operator, M_DEEPH_SPIN, dir, kind)
        @test kind in find_operatorkinds(M_DEEPH_SPIN, dir)
        @test outcome(load) == MethodError
        @test_broken outcome(load) == :ok
    end

    # FHI-aims, collinear: the Hamiltonian of a channel loads (control), the overlap does not.
    mktempdir() do dir
        write_fhiaims_dir(dir, SHELLS; files=("rs_overlap.out", "rs_hamiltonian_up.out"))
        H_kind = Quoll.Hamiltonian(; source=:ref, spin=:up)
        S_kind = Quoll.Overlap(; source=:ref, spin=:up)
        load(kind) = () -> load_operator(Quoll.Operator, M_FHI_SPIN, dir, kind)
        @test S_kind in find_operatorkinds(M_FHI_SPIN, dir)
        @test outcome(load(H_kind)) == :ok
        @test outcome(load(S_kind)) == MethodError
        @test_broken outcome(load(S_kind)) == :ok
    end
end
