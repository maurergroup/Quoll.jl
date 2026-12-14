# Shared by the tests of this directory.

using AtomsBase
using Configurations
using DelimitedFiles
using HDF5
using Quoll
using StaticArrays
using Unitful

using Main.Synthetic

const M_FHI = Quoll.FHIaimsCSCNoSpinRealMetadata
const M_FHI_SPIN = Quoll.FHIaimsCSCSpinRealMetadata
const M_DEEPH = Quoll.DeepHBlockNoSpinRealMetadata
const M_DEEPH_SPIN = Quoll.DeepHBlockSpinRealMetadata
const R0 = SA[0, 0, 0]

canonical(operator; kwargs...) = convert_operator(
    Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, operator; kwargs...
)

"""
The block (i, j) at the image R of a canonical keyed operator.
"""
function block(operator, i, j, R=R0)
    keydata = Quoll.unwrap_data(Quoll.op_keydata(operator))
    images = Quoll.op_sparsity(operator).ij2images[(i, j)]
    return collect(keydata[(i, j)][:, :, only(findall(==(R), images))])
end

"""
Per atom, the permutation that takes the wiki order of `operator` to the order of
`shconv`: position p of the reordered basis holds the wiki function `orders[atom][p]`.
"""
function atom_orders(operator, shconv)
    basisset = Quoll.op_basisset(operator)
    orders = Quoll.precompute_orders(basisset, shconv)
    return [orders[z] for z in basisset.atom2species]
end

"""
`:ok`, or the type of the exception that `f()` throws.
"""
function outcome(f)
    try
        f()
        return :ok
    catch e
        return typeof(e)
    end
end

# Shells with l ≤ 3, so that the DeepH convention applies (its lmax is 3).
const SHELLS = [[(1, 0), (2, 1), (3, 2)], [(2, 1), (1, 0), (4, 3)]]
const SHELL_LS = [[0, 1, 2], [1, 0, 3]]
