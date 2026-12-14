# FHI-aims -> canonical: the on-site blocks in a convention that reorders functions.
#
# The files hold the elements (ib, jb) with ib ≤ jb. Quoll writes them to their output
# positions and then copies the upper triangle of each on-site block onto the lower one
# by output index (the last loop of `convert_data!` for CSC data in
# src/conversions/canonical.jl). When the output convention reorders functions, a stored
# element can land in the lower triangle, where the copy overwrites it. With the default
# (wiki) output only phases change, so no regression case shows it.

@testset "FHI-aims to canonical: on-site blocks in a reordering convention" begin
    mktempdir() do dir
        write_fhiaims_dir(dir, SHELLS)
        S = load_operator(Quoll.Operator, M_FHI, dir, Quoll.Overlap(; source=:ref))
        deeph = Quoll.default_shconv(Quoll.DeepHSource())

        wiki = canonical(S)
        reordered = canonical(S; out_shconv=deeph)
        orders = atom_orders(wiki, deeph)
        # The DeepH convention has no phases: the same matrix, with rows and columns moved.
        expected(i, j) = block(wiki, i, j)[orders[i], orders[j]]

        # Controls: the wiki route gives symmetric on-site blocks, and an off-site block
        # (no completion step) is right in the reordered output.
        @test block(wiki, 1, 1) == transpose(block(wiki, 1, 1))
        @test block(reordered, 1, 2) == expected(1, 2)

        @test_broken block(reordered, 1, 1) == expected(1, 1)
        @test_broken block(reordered, 2, 2) == expected(2, 2)
    end
end
