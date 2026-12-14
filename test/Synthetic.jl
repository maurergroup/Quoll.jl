# Small synthetic FHI-aims and DeepH directories for the tests under unit/fixes/. Quoll
# reads them with its own readers, so a test can build the exact case it needs (shells,
# matrix cells, stored elements) without test data.
#
# The values follow a closed formula, not a random stream, so that they do not depend on
# the Julia version.
module Synthetic

using HDF5
using StaticArrays

export write_fhiaims_dir, write_deeph_dir, symmetric_block

"""
A value for the element (ib, jb); `salt` separates matrices.
"""
value(ib, jb, salt) = cos(1.7 * ib + salt) * sin(0.3 * jb + 0.11) + 0.01 * (ib + 2 * jb)

# A number that tells the cells apart; it changes sign with R and is zero at R = 0.
cell_shift(R) = 0.05 * (R[1] + 2 * R[2] + 3 * R[3])

# The element (ib, jb) with ib ≤ jb of the cell R. A diagonal element is the same at R and
# -R, as it is for a Hermitian operator.
function cell_value(ib, jb, R, salt=0.0)
    s = cell_shift(R)
    return value(ib, jb, salt) + (ib == jb ? abs(s) : s * cos(ib - 2.0 * jb))
end

const GEOMETRY = """
    lattice_vector 30.0  0.0  0.0
    lattice_vector  0.0 30.0  0.0
    lattice_vector  0.0  0.0 30.0
    atom 0.0 0.0 0.0 C
    atom 0.7 0.9 1.1 Si
    """

"""
    write_fhiaims_dir(dir, shells; cells, keep, files) -> Dict(cell => Matrix)

Write `geometry.in`, `basis-indices.out`, `rs_indices.out` and the matrix files `files` of
a two-atom system (C and Si in a 30 Å cubic cell).

  - `shells[a]` lists the (n, l) of the shells of atom `a`; m runs from -l to l.
  - `cells` are the matrix cells. Each holds its elements (ib, jb) with ib ≤ jb, as FHI-aims
    stores them, for which `keep(ib, jb, cell)` is true.

Returns, per cell, the matrix of the stored elements (zero where nothing is stored).
"""
function write_fhiaims_dir(
    dir, shells;
    cells=[SA[0, 0, 0]], keep=(ib, jb, cell) -> true,
    files=("rs_overlap.out", "rs_hamiltonian.out"),
)
    write(joinpath(dir, "geometry.in"), GEOMETRY)
    nb = 0
    open(joinpath(dir, "basis-indices.out"), "w") do io
        println(io)
        println(io, " fn.   type   at.   n   l   m")
        for (iat, shells_a) in enumerate(shells), (n, l) in shells_a, m in (-l):l
            nb += 1
            println(io, " $nb atomic $iat $n $l $m")
        end
    end

    # The stored elements, column by column within a cell. An empty column has the index
    # pair (0, -1), as in FHI-aims.
    rows = Int[]
    values = Float64[]
    first_index = zeros(Int, length(cells), nb)
    last_index = fill(-1, length(cells), nb)
    stored = Dict(cell => zeros(nb, nb) for cell in cells)
    for (ic, cell) in enumerate(cells), jb in 1:nb
        kept = [ib for ib in 1:jb if keep(ib, jb, cell)]
        isempty(kept) && continue
        first_index[ic, jb] = length(rows) + 1
        for ib in kept
            push!(rows, ib)
            push!(values, cell_value(ib, jb, cell))
            stored[cell][ib, jb] = values[end]
        end
        last_index[ic, jb] = length(rows)
    end

    # Every list ends with one unused entry: the last cell and the last element.
    open(joinpath(dir, "rs_indices.out"), "w") do io
        println(io, "n_hamiltonian_matrix_size: ", length(rows) + 1)
        println(io, "n_cells_in_hamiltonian: ", length(cells) + 1)
        println(io, "n_basis: ", nb)
        println(io, "cell_index")
        for cell in cells
            println(io, join(cell, " "))
        end
        println(io, "999999999 999999999 999999999")
        for (name, index, unused) in (
            ("index_hamiltonian(1,:,:)", first_index, 0),
            ("index_hamiltonian(2,:,:)", last_index, -1),
        )
            println(io, name)
            for ic in eachindex(cells)
                println(io, join(index[ic, :], " "))
            end
            println(io, join(fill(unused, nb), " "))
        end
        println(io, "column_index_hamiltonian")
        foreach(row -> println(io, row), rows)
        return println(io, 0)
    end

    for name in files
        open(joinpath(dir, name), "w") do io
            foreach(v -> println(io, repr(v)), values)
            return println(io, repr(0.0))
        end
    end
    return stored
end

"""
Both triangles of a matrix of which `upper` holds the elements (ib, jb) with ib ≤ jb.
"""
function symmetric_block(upper)
    out = copy(upper)
    for jb in axes(out, 2), ib in (jb + 1):size(out, 1)
        out[ib, jb] = upper[jb, ib]
    end
    return out
end

"""
    write_deeph_dir(dir, ls; symmetric, spinful, overlap, cells) -> Dict((i, j) => Matrix)

Write a DeepH directory of the same two-atom system with the blocks (i, j) of all four atom
pairs in `hamiltonians.h5` (full storage).

  - `ls[a]` lists the l of the shells of atom `a`.
  - `symmetric`: the blocks form a Hermitian operator (the block (j, i) of the cell -R is
    the transpose of the block (i, j) of R); otherwise the blocks are unrelated.
  - `spinful`: a spin-orbit directory, with complex blocks of twice the size.
  - `overlap`: also write `overlaps.h5`, with real spinless blocks as DeepH stores them.
  - `cells`: the cells R of the blocks. The default is R = 0 alone. A Hermitian operator
    needs -R for every R.

Returns the Hamiltonian blocks of the cell R = 0.
"""
function write_deeph_dir(
    dir, ls; symmetric=false, spinful=false, overlap=false, cells=[SA[0, 0, 0]]
)
    write(joinpath(dir, "element.dat"), "6\n14\n")
    write(joinpath(dir, "site_positions.dat"), "0.0 0.7\n0.0 0.9\n0.0 1.1\n")
    write(joinpath(dir, "lat.dat"), "30.0 0.0 0.0\n0.0 30.0 0.0\n0.0 0.0 30.0\n")
    write(joinpath(dir, "info.json"), "{\n  \"isspinful\": $spinful\n}\n")
    write(joinpath(dir, "orbital_types.dat"), join([join(l, " ") for l in ls], "\n") * "\n")

    spinless = [sum(2l + 1 for l in ls_a) for ls_a in ls]
    function blocks_of(nbasis, salt, T)
        offset = [0, nbasis[1]]
        function element(R, i, j, ib, jb)
            if symmetric
                # a and b are indices in the matrix of both atoms. The element (b, a) of
                # the cell -R is the element (a, b) of R.
                a, b = offset[i] + ib, offset[j] + jb
                return T(a ≤ b ? cell_value(a, b, R, salt) : cell_value(b, a, -R, salt))
            else
                return T(value(ib, jb, salt + i + 10.0 * j + cell_shift(R)))
            end
        end
        return Dict(
            (R, i, j) =>
                [element(R, i, j, ib, jb) for ib in 1:nbasis[i], jb in 1:nbasis[j]] for
            R in cells, i in 1:2, j in 1:2
        )
    end
    function write_blocks(name, blocks)
        h5open(joinpath(dir, name), "w") do file
            for ((R, i, j), block) in blocks
                # Quoll's layout: the dataset is the block in row-major order
                # (`write_data` in src/operators/deeph.jl).
                write(file, string([R..., i, j]), permutedims(block, (2, 1)))
            end
        end
    end

    hamiltonian = if spinful
        blocks_of(2 .* spinless, 0.0, ComplexF64)
    else
        blocks_of(spinless, 0.0, Float64)
    end
    write_blocks("hamiltonians.h5", hamiltonian)
    overlap && write_blocks("overlaps.h5", blocks_of(spinless, 3.0, Float64))
    return Dict((i, j) => hamiltonian[(SA[0, 0, 0], i, j)] for i in 1:2, j in 1:2)
end

end # module
