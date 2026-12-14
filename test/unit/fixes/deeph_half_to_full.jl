# DeepH in half storage -> canonical in full storage.
#
# A DeepH directory in half storage holds the blocks (i, j) with i ≤ j. Converting it to a
# canonical operator that is not Hermitian fills the blocks (j, i) from their mirrors: the
# block (j, i) of the cell -R is the conjugate transpose of the block (i, j) of R (the end
# of `convert_data!` for DeepH data in src/conversions/deeph.jl).
#
# The two loops of that step once ran over `axes(block)` without a dimension. Their
# indices were then the three index ranges of the block, and each assignment copied a
# slice:
#
# - two atoms with the same number of functions and one image of the pair gave the block
#   (i, j) without the transpose, its first row and column apart, and no error;
# - atoms with different numbers of functions, or a pair with several images, threw
#   (`BoundsError` when Julia checks bounds, as it does in the tests).
#
# The application does not reach this path: it converts its input with the storage of
# the input (app/quoll.jl). The other direction, canonical in half storage to DeepH in
# full storage, has a mirror of its own.

@testset "DeepH in half storage to canonical in full storage" begin
    kind = Quoll.Hamiltonian(; source=:ref)

    # The same Hermitian operator from a directory in full storage and from one in half
    # storage. The first conversion has no mirror step and is the reference.
    function operators(ls, cells)
        mktempdir() do full_dir
            mktempdir() do half_dir
                write_deeph_dir(full_dir, ls; symmetric=true, cells=cells)
                write_deeph_dir(half_dir, ls; symmetric=true, cells=cells)
                h5open(joinpath(half_dir, "hamiltonians.h5"), "r+") do file
                    for R in cells
                        delete_object(file, string([R..., 2, 1]))
                    end
                end
                reference = canonical(
                    load_operator(Quoll.Operator, M_DEEPH, full_dir, kind)
                )
                half = load_operator(Quoll.Operator, M_DEEPH, half_dir, kind)
                return reference, half
            end
        end
    end

    five_cells = [R0, SA[1, 0, 0], SA[-1, 0, 0], SA[0, 1, 1], SA[0, -1, -1]]
    cases = [
        # Both atoms have an s and a p shell: four functions each.
        (ls=[[0, 1], [0, 1]], cells=[R0]),
        # Different numbers of functions: one and four.
        (ls=[[0], [0, 1]], cells=[R0]),
        # Several images of the pair.
        (ls=[[0, 1], [0, 1]], cells=five_cells),
        (ls=[[0], [0, 1]], cells=five_cells),
    ]
    @testset "shells $(case.ls), $(length(case.cells)) cell(s)" for case in cases
        reference, half = operators(case.ls, case.cells)
        @test !Quoll.op_hermicity(reference)
        @test Quoll.op_hermicity(half)
        half_to_half = canonical(half)
        full = canonical(half; hermitian=false)

        for R in case.cells
            @test block(reference, 2, 1, R) == transpose(block(reference, 1, 2, -R))

            # Controls: half storage to half storage, and the blocks that need no mirror.
            @test block(half_to_half, 1, 2, R) == block(reference, 1, 2, R)
            @test block(full, 1, 2, R) == block(reference, 1, 2, R)
            @test block(full, 1, 1, R) == block(reference, 1, 1, R)
            @test block(full, 2, 2, R) == block(reference, 2, 2, R)

            @test block(full, 2, 1, R) == block(reference, 2, 1, R)
        end
    end
end
