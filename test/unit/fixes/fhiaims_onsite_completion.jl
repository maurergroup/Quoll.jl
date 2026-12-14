# FHI-aims -> canonical: the on-site blocks in a convention that reorders functions.
#
# The files hold the elements (ib, jb) with ib ≤ jb. Quoll writes them to their output
# positions and then completes each on-site block: the stored element (ib, jb) of the cell
# R gives the element (jb, ib) of the cell -R (the last loop of `convert_data!` for CSC
# data in src/conversions/canonical.jl).
#
# When the output convention reorders functions, a stored element can lie in the lower
# triangle of the output block. The completion therefore walks the triangle in the order
# of the input. It once copied the upper triangle of the output onto the lower one, which
# overwrote such elements. With the default (wiki) output only phases change, so no
# regression case showed it.

@testset "FHI-aims to canonical: on-site blocks in a reordering convention" begin
    mktempdir() do dir
        # Three matrix cells: the on-site blocks of R and -R complete each other.
        cells = [SA[0, 0, 0], SA[1, 0, 0], SA[-1, 0, 0]]
        write_fhiaims_dir(dir, SHELLS; cells=cells)
        S = load_operator(Quoll.Operator, M_FHI, dir, Quoll.Overlap(; source=:ref))
        deeph = Quoll.default_shconv(Quoll.DeepHSource())

        wiki = canonical(S)
        reordered = canonical(S; out_shconv=deeph)
        orders = atom_orders(wiki, deeph)
        # The DeepH convention has no phases: the same matrix, with rows and columns moved.
        expected(i, j, R) = block(wiki, i, j, R)[orders[i], orders[j]]

        for R in cells
            # Controls: the wiki route gives Hermitian on-site blocks, and an off-site block
            # (no completion step) is right in the reordered output.
            @test block(wiki, 1, 1, R) == transpose(block(wiki, 1, 1, -R))
            @test block(reordered, 1, 2, R) == expected(1, 2, R)

            @test block(reordered, 1, 1, R) == expected(1, 1, R)
            @test block(reordered, 2, 2, R) == expected(2, 2, R)
        end
    end
end
