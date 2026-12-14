# One overlap file, one overlap kind.
#
# FHI-aims writes one `rs_overlap.*` for both channels of a collinear calculation: the
# overlap has no spin. The format without spin finds it as `Overlap(source=:ref)`, and
# the spin format finds no overlap (src/operators/fhiaims.jl).
#
# The spin format once found the one file as two kinds, `Overlap(spin=:up)` and
# `Overlap(spin=:down)`, neither of which could be loaded.

@testset "collinear overlap kinds" begin
    mktempdir() do dir
        touch(joinpath(dir, "rs_overlap.out"))
        @test isempty(find_operatorkinds(M_FHI_SPIN, dir))
        @test find_operatorkinds(M_FHI, dir) == [Quoll.Overlap(; source=:ref)]
    end
end
