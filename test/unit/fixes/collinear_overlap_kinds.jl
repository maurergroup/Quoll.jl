# One overlap file, two overlap kinds.
#
# For collinear FHI-aims data, the kinds Overlap(spin=:up) and Overlap(spin=:down) both
# map to `rs_overlap.*` (src/operators/fhiaims.jl), so one file is found as two
# operators. Another unit test expects this (test/unit/operators/fhiaims.jl). Neither
# kind can be loaded (spin_overlap.jl), so the duplication has no effect yet.

@testset "collinear overlap kinds" begin
    mktempdir() do dir
        touch(joinpath(dir, "rs_overlap.out"))
        kinds = find_operatorkinds(M_FHI_SPIN, dir)
        @test Set(kinds) == Set([
            Quoll.Overlap(; source=:ref, spin=:up),
            Quoll.Overlap(; source=:ref, spin=:down),
        ])
        @test_broken length(kinds) == 1
    end
end
