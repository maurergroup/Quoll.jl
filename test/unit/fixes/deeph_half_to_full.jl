# DeepH in half storage -> canonical in full storage.
#
# A DeepH directory in half storage holds the blocks (i, j) with i ≤ j. Converting it to a
# canonical operator that is not Hermitian fills the blocks (j, i) from their mirrors
# (the end of `convert_data!` for DeepH data in src/conversions/deeph.jl). The two loops
# of that step run over `axes(out_keydata_ij)` without a dimension: `jb` and `ib` are then
# the three index ranges of the block and not basis indices, and each assignment copies a
# slice.
#
# - Two atoms with the same number of functions and one image of the pair: the block
#   (j, i) is the block (i, j) without the transpose, its first row and column apart. No
#   error is raised.
# - Other cases throw (`BoundsError`, or a `DimensionMismatch` with several images), and
#   the loop is `@inbounds`, so they are not run here: Julia must be started with
#   `--check-bounds=yes` to make them safe.
#
# The application does not reach this path: it converts its input with the storage of
# the input (app/quoll.jl). The other direction, canonical in half storage to DeepH in
# full storage, has a mirror of its own, which is right.

@testset "DeepH in half storage to canonical in full storage" begin
    kind = Quoll.Hamiltonian(; source=:ref)

    # The same Hermitian operator from a directory in full storage and from one in half
    # storage. The first conversion has no mirror step and is the reference.
    function operators(ls)
        mktempdir() do full_dir
            mktempdir() do half_dir
                write_deeph_dir(full_dir, ls; symmetric=true)
                write_deeph_dir(half_dir, ls; symmetric=true)
                h5open(joinpath(half_dir, "hamiltonians.h5"), "r+") do file
                    delete_object(file, string([0, 0, 0, 2, 1]))
                end
                reference = canonical(
                    load_operator(Quoll.Operator, M_DEEPH, full_dir, kind)
                )
                half = load_operator(Quoll.Operator, M_DEEPH, half_dir, kind)
                return reference, half
            end
        end
    end

    # Both atoms have an s and a p shell: four functions each.
    reference, half = operators([[0, 1], [0, 1]])
    @test !Quoll.op_hermicity(reference)
    @test Quoll.op_hermicity(half)
    @test block(reference, 2, 1) == transpose(block(reference, 1, 2))

    # Controls: half storage to half storage, and the block that needs no mirror.
    @test block(canonical(half), 1, 2) == block(reference, 1, 2)
    full = canonical(half; hermitian=false)
    @test block(full, 1, 2) == block(reference, 1, 2)

    @test_broken block(full, 2, 1) == block(reference, 2, 1)
    # What Quoll gives: the first row and the first column are right, the rest is the
    # block (1, 2) as it is.
    @test block(full, 2, 1)[1, :] == block(reference, 2, 1)[1, :]
    @test block(full, 2, 1)[:, 1] == block(reference, 2, 1)[:, 1]
    @test block(full, 2, 1)[2:end, 2:end] == block(reference, 1, 2)[2:end, 2:end]
    @test block(full, 2, 1)[2:end, 2:end] != block(reference, 2, 1)[2:end, 2:end]
end
