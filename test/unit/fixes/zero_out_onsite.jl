# Zero-out against a CSC pattern: the on-site blocks in a convention that reorders
# functions.
#
# `zero_out_data!` zeroes the elements (ib, jb), ib ≤ jb, that the CSC pattern lacks, at
# their output positions, and then completes each on-site block: the element (ib, jb) of
# the cell R gives the element (jb, ib) of the cell -R (the last loop of `zero_out_data!`
# for a CSC sparsity in src/conversions/canonical.jl).
#
# When the operator's convention orders the functions differently from the pattern's, a
# zeroed element can lie in the lower triangle of the output block. The completion
# therefore walks the triangle in the order of the pattern. It once copied the upper
# triangle of the output onto the lower one, which restored such an element from its
# mirror.
#
# Here the pattern lacks one element inside the p shell of atom 1: (p₋₁, p₊₁), functions
# 2 and 4 of the atom. In the DeepH convention p₊₁ comes before p₋₁.

@testset "zero-out against a CSC pattern: on-site blocks" begin
    mktempdir() do fhi_dir
        mktempdir() do deeph_dir
            write_fhiaims_dir(fhi_dir, SHELLS; keep=(ib, jb, cell) -> (ib, jb) != (2, 4))
            pattern = Quoll.load_metadata(M_FHI, fhi_dir, Quoll.Overlap(; source=:ref))

            # A dense Hermitian operator on the same atoms and shells.
            write_deeph_dir(deeph_dir, SHELL_LS; symmetric=true)
            H = load_operator(
                Quoll.Operator, M_DEEPH, deeph_dir, Quoll.Hamiltonian(; source=:ref)
            )
            deeph = Quoll.default_shconv(Quoll.DeepHSource())
            prepare(; kwargs...) = Quoll.cast_basisset(
                canonical(H; hermitian=true, kwargs...), Quoll.op_basisset(pattern)
            )
            wiki = prepare()
            reordered = prepare(; out_shconv=deeph)
            orders = atom_orders(wiki, deeph)
            same() = all(
                block(reordered, i, j) == block(wiki, i, j)[orders[i], orders[j]]
                for (i, j) in ((1, 1), (1, 2), (2, 2))
            )

            # Control: the two operators hold the same matrix before zeroing.
            @test same()
            @test block(wiki, 1, 1)[2, 4] != 0

            Quoll.zero_out_data!(wiki, pattern)
            Quoll.zero_out_data!(reordered, pattern)

            # Wiki convention (only phases differ from the pattern): the element and its
            # mirror are zero.
            @test block(wiki, 1, 1)[2, 4] == 0
            @test block(wiki, 1, 1)[4, 2] == 0

            # DeepH convention: the same matrix, so the element and its mirror are zero
            # there as well.
            @test same()
            position = invperm(orders[1])
            @test block(reordered, 1, 1)[position[2], position[4]] == 0
            @test block(reordered, 1, 1)[position[4], position[2]] == 0
        end
    end
end
