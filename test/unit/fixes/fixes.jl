# Tests of bugs that were found while Quoll.jl was ported to Python, one file per bug.
#
# A file states the correct behaviour with plain `@test`s, and its header says what Quoll
# once did instead.
#
# One file, units_by_kind.jl, describes a limitation that is left as it is for now. There
# the correct behaviour is stated with `@test_broken`, and a plain `@test` pins what Quoll
# does. If it is reported as an Unexpected Pass (an error), Quoll no longer has the
# limitation: turn the `@test_broken` into a `@test` and remove the pin.
#
# The inputs are synthetic directories (test/Synthetic.jl); no test data is needed.

using Test

include("common.jl")

@testset verbose = true "fixes" begin
    include("soc_orbital_types.jl")
    include("kgrid_symmetry_check.jl")
    include("fhiaims_onsite_completion.jl")
    include("zero_out_onsite.jl")
    include("deeph_half_to_full.jl")
    include("units_by_kind.jl")
    include("soc_single_shell.jl")
    include("shconv_lmax.jl")
    include("cutoff_rule.jl")
    include("spin_overlap.jl")
    include("collinear_overlap_kinds.jl")
    include("time_reversal_collinear.jl")
end
