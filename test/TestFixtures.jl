# Mostly used for higher-level API tests; for lower-level functions, e.g. when testing
# metadata components, the components themselves are usually constructed manually.
module TestFixtures

using Quoll
using AtomsBase
using StaticArrays
using Unitful
using Dictionaries

export make_test_atoms, make_test_basisset, make_test_block_sparsity,
    make_test_csc_sparsity, make_test_dense_recip_sparsity, make_test_spins,
    make_canonical_block_real_metadata, make_deeph_block_real_metadata,
    make_fhiaims_csc_real_metadata, make_canonical_dense_recip_metadata,
    make_spin_real_metadata, make_spin_recip_metadata,
    make_canonical_block_real_operator, make_canonical_block_real_keyed_operator,
    make_deeph_block_real_operator, make_fhiaims_csc_real_operator,
    make_canonical_dense_recip_operator,
    make_test_core_basis, make_hermitian_dense_recip_operator

### ATOMS ###

function make_test_atoms()
    cellvecs = SA[
        SA[5.0, 0.0, 0.0],
        SA[0.0, 5.0, 0.0],
        SA[0.0, 0.0, 5.0],
    ]u"Å"

    return periodic_system(
        [
            ChemicalSpecies(:H)  => SA[0.0, 0.0, 0.0]u"Å",
            ChemicalSpecies(:Li) => SA[2.5, 2.5, 2.5]u"Å",
        ],
        cellvecs,
    )
end

### BASIS SET ###

# Wiki-ordered basis: H has 1s + 2p (4 functions), Li has 1s + 2p (4 functions)
function make_test_basisset(atoms)
    H = ChemicalSpecies(:H)
    Li = ChemicalSpecies(:Li)

    basis = Base.ImmutableDict(
        H => [
            Quoll.BasisMetadata(H, 1, 0, 0, nothing),   # 1s
            Quoll.BasisMetadata(H, 2, 1, -1, nothing),   # 2p_{-1}
            Quoll.BasisMetadata(H, 2, 1, 0, nothing),    # 2p_0
            Quoll.BasisMetadata(H, 2, 1, 1, nothing),    # 2p_1
        ],
        Li => [
            Quoll.BasisMetadata(Li, 2, 0, 0, nothing),   # 2s
            Quoll.BasisMetadata(Li, 2, 1, -1, nothing),   # 2p_{-1}
            Quoll.BasisMetadata(Li, 2, 1, 0, nothing),    # 2p_0
            Quoll.BasisMetadata(Li, 2, 1, 1, nothing),    # 2p_1
        ],
    )

    atom2species = species(atoms, :)
    return Quoll.BasisSetMetadata(basis, atom2species)
end

### SPARSITY ###

function make_test_block_sparsity(; hermitian=false)
    if hermitian
        ij2images = dictionary([
            (1, 1) => [SA[0, 0, 0]],
            (1, 2) => [SA[0, 0, 0]],
            (2, 2) => [SA[0, 0, 0]],
        ])
    else
        ij2images = dictionary([
            (1, 1) => [SA[0, 0, 0]],
            (1, 2) => [SA[0, 0, 0]],
            (2, 1) => [SA[0, 0, 0]],
            (2, 2) => [SA[0, 0, 0]],
        ])
    end

    images = [SA[0, 0, 0]]
    return Quoll.BlockRealSparsity(ij2images, images, hermitian)
end

# Hermitian CSC sparsity with a single image, as FHI-aims stores it: column by column, the
# elements (ib, jb) with ib ≤ jb of the 8 basis functions of `make_test_basisset`.
# `keep(ib, jb)` tells which of these elements are part of the sparsity
function make_test_csc_sparsity(; keep=(ib, jb) -> true)
    nbasis = 8
    rowval = Int[]
    colcellptr = zeros(Int, 2, 1, nbasis)

    for jb in 1:nbasis
        colcellptr[1, 1, jb] = length(rowval) + 1
        append!(rowval, filter(ib -> keep(ib, jb), 1:jb))
        colcellptr[2, 1, jb] = length(rowval)
    end

    images = [SA[0, 0, 0]]
    return Quoll.CSCRealSparsity(rowval, colcellptr, images, true)
end

function make_test_dense_recip_sparsity(; hermitian=false)
    return Quoll.DenseRecipSparsity(hermitian)
end

### SPINS ###

function make_test_spins(basisset; spin=:up)
    kind = Quoll.Hamiltonian(; source=:ref, spin=spin)
    source = Quoll.CanonicalSource()
    return Quoll.SpinsMetadata(source, kind, basisset)
end

### METADATA FACTORIES ###

function make_canonical_block_real_metadata(; hermitian=false)
    atoms = make_test_atoms()
    basisset = make_test_basisset(atoms)
    sparsity = make_test_block_sparsity(; hermitian=hermitian)
    source = Quoll.CanonicalSource()
    shconv = Quoll.default_shconv(source)
    kind = Quoll.Hamiltonian(; source=:ref)

    basic = Quoll.BasicMetadataContainer(kind, source, sparsity, basisset, shconv, atoms)
    return Quoll.RealMetadata(basic)
end

function make_deeph_block_real_metadata(; hermitian=false)
    atoms = make_test_atoms()
    basisset = make_test_basisset(atoms)
    sparsity = make_test_block_sparsity(; hermitian=hermitian)
    source = Quoll.DeepHSource()
    shconv = Quoll.default_shconv(source)
    kind = Quoll.Hamiltonian(; source=:ref)

    # Reorder basis to DeepH SH convention
    basisset = Quoll.convert_basisset_shconv(basisset, shconv)

    basic = Quoll.BasicMetadataContainer(kind, source, sparsity, basisset, shconv, atoms)
    return Quoll.RealMetadata(basic)
end

function make_fhiaims_csc_real_metadata(; sparsity=make_test_csc_sparsity())
    atoms = make_test_atoms()
    basisset = make_test_basisset(atoms)
    source = Quoll.FHIaimsSource()
    shconv = Quoll.default_shconv(source)
    kind = Quoll.Hamiltonian(; source=:ref)

    basic = Quoll.BasicMetadataContainer(kind, source, sparsity, basisset, shconv, atoms)
    return Quoll.RealMetadata(basic)
end

function make_canonical_dense_recip_metadata(;
    hermitian=false, kpoint=SA[0.0, 0.0, 0.0],
    kind=Quoll.Hamiltonian(; source=:ref),
)
    atoms = make_test_atoms()
    basisset = make_test_basisset(atoms)
    sparsity = make_test_dense_recip_sparsity(; hermitian=hermitian)
    source = Quoll.CanonicalSource()
    shconv = Quoll.default_shconv(source)

    basic = Quoll.BasicMetadataContainer(kind, source, sparsity, basisset, shconv, atoms)
    return Quoll.RecipMetadata(basic, kpoint)
end

function make_spin_real_metadata(; hermitian=false, spin=:up)
    atoms = make_test_atoms()
    basisset = make_test_basisset(atoms)
    sparsity = make_test_block_sparsity(; hermitian=hermitian)
    source = Quoll.CanonicalSource()
    shconv = Quoll.default_shconv(source)
    kind = Quoll.Hamiltonian(; source=:ref, spin=spin)

    spins = Quoll.SpinsMetadata(source, kind, basisset)

    basic = Quoll.BasicMetadataContainer(kind, source, sparsity, basisset, shconv, atoms)
    return Quoll.SpinRealMetadata(basic, spins)
end

function make_spin_recip_metadata(;
    hermitian=false, kpoint=SA[0.0, 0.0, 0.0], spin=:up,
)
    atoms = make_test_atoms()
    basisset = make_test_basisset(atoms)
    sparsity = make_test_dense_recip_sparsity(; hermitian=hermitian)
    source = Quoll.CanonicalSource()
    shconv = Quoll.default_shconv(source)
    kind = Quoll.Hamiltonian(; source=:ref, spin=spin)

    spins = Quoll.SpinsMetadata(source, kind, basisset)

    basic = Quoll.BasicMetadataContainer(kind, source, sparsity, basisset, shconv, atoms)
    return Quoll.SpinRecipMetadata(basic, spins, kpoint)
end

### OPERATOR FACTORIES ###

function make_canonical_block_real_operator(; hermitian=false, value=0.0)
    metadata = make_canonical_block_real_metadata(; hermitian=hermitian)
    return Quoll.build_operator(Quoll.Operator, metadata; value=value)
end

function make_canonical_block_real_keyed_operator(; hermitian=false, value=0.0)
    metadata = make_canonical_block_real_metadata(; hermitian=hermitian)
    return Quoll.build_operator(Quoll.KeyedOperator, metadata; value=value)
end

function make_deeph_block_real_operator(; hermitian=false, value=0.0)
    metadata = make_deeph_block_real_metadata(; hermitian=hermitian)
    return Quoll.build_operator(Quoll.Operator, metadata; value=value)
end

# The data of the CSC format is a vector with one value per element of the sparsity
function make_fhiaims_csc_real_operator(; value=0.0)
    metadata = make_fhiaims_csc_real_metadata()
    nvalues = length(Quoll.op_sparsity(metadata).rowval)
    data = Quoll.wrap_data(typeof(metadata), fill(value, nvalues))
    return Quoll.build_operator(Quoll.Operator, metadata, data)
end

function make_canonical_dense_recip_operator(;
    hermitian=false, kpoint=SA[0.0, 0.0, 0.0],
    kind=Quoll.Hamiltonian(; source=:ref), value=zero(ComplexF64),
)
    metadata = make_canonical_dense_recip_metadata(;
        hermitian=hermitian, kpoint=kpoint, kind=kind,
    )
    return Quoll.build_operator(Quoll.Operator, metadata; value=value)
end

### PROJECTION FIXTURES ###

# Core basis: s-orbitals only (H:1s + Li:2s = 2 functions)
function make_test_core_basis()
    H = ChemicalSpecies(:H)
    Li = ChemicalSpecies(:Li)
    return [
        Quoll.BasisMetadata(H, 1, 0, 0, nothing),   # H 1s
        Quoll.BasisMetadata(Li, 2, 0, 0, nothing),   # Li 2s
    ]
end

# Dense reciprocal operator with hermitian-safe data (identity matrix)
function make_hermitian_dense_recip_operator(;
    kind=Quoll.Hamiltonian(; source=:ref), kpoint=SA[0.0, 0.0, 0.0],
)
    metadata = make_canonical_dense_recip_metadata(;
        hermitian=true, kpoint=kpoint, kind=kind,
    )
    operator = Quoll.build_operator(Quoll.Operator, metadata; value=zero(ComplexF64))
    data_body = Quoll.unwrap_data(Quoll.op_data(operator))
    for i in axes(data_body, 1)
        data_body[i, i] = one(ComplexF64)
    end
    return operator
end

end # module
