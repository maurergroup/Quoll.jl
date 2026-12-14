# Tests of bugs that were found while Quoll.jl was ported to Python, one file per bug.
#
# A file states the correct behaviour. While its bug is not fixed, the correct behaviour is
# stated with `@test_broken`, and plain `@test`s pin what Quoll does instead. So:
#   Broken           the bug is present;
#   Unexpected Pass  Quoll no longer has the bug (reported as an error): turn the
#                    `@test_broken` into a `@test` and remove the pins;
#   Fail or Error    Quoll does not behave as the file describes.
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
