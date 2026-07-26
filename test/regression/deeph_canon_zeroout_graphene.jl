# Regression test for `zero_out_data!`.
#
# Two Hamiltonians describe the *same* graphene system, holding (up to numerical noise) the
# same matrix elements, but with different sparsity:
#
#   * `graphene_deeph`        — a MACE-H prediction in DeepH format, stored on a *denser*
#                               neighbour list.
#   * `graphene_fhi_injected` — the same prediction injected into FHI-aims and dumped right
#                               after injection, i.e. the data projected onto FHI-aims' own
#                               (sparser) CSC sparsity pattern.
#
# `zero_out_data!` restricts an operator to a sparser support without changing its type: it
# zeroes every entry of the (denser) DeepH operator whose sparsity is not contained in the
# FHI-aims CSC sparsity, while leaving the shared entries untouched. Because the FHI-aims
# operator is by construction the DeepH data projected onto that same CSC sparsity, the two
# operators must agree once the DeepH operator has been zeroed out.
#
# The same support can be described without FHI-aims' element-wise CSC pattern, by a
# `SubBlockRealSparsity` built from the confinement radii of the basis functions themselves:
# FHI-aims keeps a matrix element exactly when the two basis functions' radii overlap
# (assuming that packed_matrix_threshold is 0.0), and all basis functions of an angular
# momentum subblock share one radius. Zeroing against such a sparsity must therefore
# reproduce zeroing against the CSC pattern.
#
# The test therefore checks:
#   1. before zeroing, the two canonical operators differ (DeepH carries a few extra
#      long-range sub-blocks that FHI-aims truncated, and vice versa for other subblocks);
#   2. after zeroing the DeepH operator against the FHI-aims CSC metadata, they agree;
#   3. zeroing an independent copy against a `SubBlockRealSparsity` built from the FHI-aims
#      confinement radii gives the same result as (2).

using Quoll
using StaticArrays
using Dictionaries
using LazyArtifacts

using Test
using Main.TestUtils

# Tolerance for comparing the two Hamiltonians. The shared (non-zeroed) matrix elements are
# only equal up to the numerical error introduced by FHI-aims' internal FT/invFT loop during
# injection (see the README of the data). Tune if the regression flags a spurious mismatch.
compare_kwargs = (atol = 1e-8, rtol = 1e-6)

# Flatten a canonical `KeyedOperator` into a Dict keyed by `(iat, jat, R)` → dense block, so
# that two operators with *different* sparsity can be compared element-wise: a block absent
# from an operator's sparsity is treated as an implicit zero block by `same_data` below.
function collect_blocks(operator)
    keydata = Quoll.unwrap_data(Quoll.op_keydata(operator))
    ij2images = Quoll.op_sparsity(operator).ij2images
    blocks = Dict{Tuple{Int,Int,SVector{3,Int}},Matrix{Float64}}()
    for ((iat, jat), block) in pairs(keydata)
        images = ij2images[(iat, jat)]
        for k in eachindex(images)
            blocks[(iat, jat, images[k])] = Matrix{Float64}(collect(block[:, :, k]))
        end
    end
    return blocks
end

# Do two canonical operators carry the same data, treating any block missing from either
# operator's sparsity as a zero block?
function same_data(op1, op2; kwargs...)
    blocks1 = collect_blocks(op1)
    blocks2 = collect_blocks(op2)
    for key in union(keys(blocks1), keys(blocks2))
        block1 = get(blocks1, key, nothing)
        block2 = get(blocks2, key, nothing)
        block1 = isnothing(block1) ? zero(block2) : block1
        block2 = isnothing(block2) ? zero(block1) : block2
        isapprox(block1, block2; kwargs...) || return false
    end
    return true
end

# Confinement radii (in Å) of the FHI-aims basis functions used to compute the CSC sparsity of
# `graphene_fhi_injected`, keyed by the (n, l, type) of a subblock's basis functions, as they
# appear in basis-indices.out. `attach_radii` errors if a subblock is not covered by this table,
# or if two subblocks of a species share a key (which happens with arbitrarily degenerate
# subblocks — tell them apart by adding the :dgen extra, inserted by `lift_arbitrary_degeneracy`,
# to the key below and in `radius_key`).
const SUBBLOCK_RADII = Dict(
    (1, 0, :atomic) => 2.2128,
    (2, 0, :hydro) => 3.5646,
    (2, 0, :atomic) => 5.5353,
    (3, 0, :hydro) => 5.6034,
    (3, 1, :hydro) => 5.0813,
    (2, 1, :atomic) => 5.6034,
    (2, 1, :hydro) => 5.6723,
    (3, 2, :hydro, Symbol(1)) => 4.2820,
    (3, 2, :hydro, Symbol(2)) => 4.4966,
    (4, 3, :hydro) => 4.2300,
)

# Identify a subblock by (n, l, type), plus the :dgen label when the basis carries one. FHI-aims
# adds :dgen via `lift_arbitrary_degeneracy` to distinguish arbitrarily degenerate subblocks
# (here the two 3d hydro shells), which would otherwise share an (n, l, type) key.
function radius_key(basisf)
    base = (basisf.n, basisf.l, basisf.extras[:type])
    return haskey(basisf.extras, :dgen) ? (base..., basisf.extras[:dgen]) : base
end

# Return a copy of `basisset` whose basis functions carry their confinement radius in a
# `:radius` extras entry, which is what `build_sparsity(SubBlockRealSparsity, ...)` reads.
# Radii are uniform within a subblock, so the subblock decomposition — and hence
# `same_basisset` against the canonical operator — is unaffected.
function attach_radii(basisset, radii)
    basis = Dict(
        z => attach_radii_species(Quoll.basis_species(basisset, z), radii, z)
        for z in keys(basisset.basis)
    )
    return Quoll.BasisSetMetadata(
        Base.ImmutableDict(pairs(basis)...), basisset.atom2species
    )
end

function attach_radii_species(basis_z, radii, z)
    # The key has to identify a subblock uniquely, otherwise two distinct subblocks would
    # silently receive the same radius
    subblock_keys = radius_key.(Quoll.get_basis_per_subblock(basis_z))
    allunique(subblock_keys) || error(
        "species $(z) has subblocks sharing an (n, l, type) key ($(subblock_keys)); " *
        "extend the key to tell them apart"
    )

    return map(basis_z) do b
        key = radius_key(b)
        haskey(radii, key) || error("no radius given for subblock $(key) of species $(z)")
        Quoll.BasisMetadata(
            b.z, b.n, b.l, b.m, Base.ImmutableDict(b.extras, :radius => Symbol(radii[key]))
        )
    end
end

test_data = artifact"test_data"
tarballs = [
    joinpath(test_data, "graphene_deeph.tar.gz")
    joinpath(test_data, "graphene_fhi_injected.tar.gz")
]

setupteardown_tmp(tarballs = tarballs) do
    deeph_dir = joinpath("graphene_deeph", "graphene_deeph")
    fhi_dir = joinpath("graphene_fhi_injected", "graphene_fhi_injected")

    @info "Loading the DeepH (denser) and FHI-aims-injected (sparser) Hamiltonians"
    H_deeph = load_operator(
        Quoll.Operator, Quoll.DeepHBlockNoSpinRealMetadata, deeph_dir,
        Quoll.Hamiltonian(source=:pred),
    )
    H_fhi = load_operator(
        Quoll.Operator, Quoll.FHIaimsCSCNoSpinRealMetadata, fhi_dir,
        Quoll.Hamiltonian(source=:ref),
    )
    @test Quoll.op_metadata(H_deeph) isa Quoll.DeepHBlockNoSpinRealMetadata
    @test Quoll.op_metadata(H_fhi) isa Quoll.FHIaimsCSCNoSpinRealMetadata

    # Keep the FHI-aims CSC metadata: its (sparser) sparsity is what we zero the DeepH
    # operator against, and it must be captured before `H_fhi` is converted to canonical.
    fhi_csc_metadata = Quoll.op_metadata(H_fhi)

    @info "Converting both operators to the canonical block format"
    # The DeepH prediction is dumped with full (non-hermitian) storage, so hermiticity is
    # forced on conversion — `zero_out_data!` only supports the hermitian-to-hermitian case.
    H_deeph_canon = convert_operator(
        Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, H_deeph; hermitian=true
    )
    H_fhi_canon = convert_operator(
        Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, H_fhi
    )
    @test Quoll.op_metadata(H_deeph_canon) isa Quoll.CanonicalBlockNoSpinRealMetadata
    @test Quoll.op_metadata(H_fhi_canon) isa Quoll.CanonicalBlockNoSpinRealMetadata

    # The DeepH-derived canonical basis carries a synthesized n and no extras, while the
    # FHI-aims basis carries the true n and the orbital-type extras. Both describe the same
    # physical basis, so cast the FHI-aims basis set metadata onto the canonical operator;
    # otherwise `zero_out_data!` basis set check would reject the pair. The cast only
    # re-labels n/extras, so the ordering, SH convention and zeroing result are unchanged.
    # Note the returned operator shares its data arrays with H_deeph_canon.
    H_deeph_canon = Quoll.cast_basisset(H_deeph_canon, Quoll.op_basisset(fhi_csc_metadata))
    @test Quoll.op_metadata(H_deeph_canon) isa Quoll.CanonicalBlockNoSpinRealMetadata
    @test Quoll.same_basisset(
        Quoll.op_basisset(H_deeph_canon), Quoll.op_basisset(fhi_csc_metadata)
    )

    # An independent copy for the SubBlockRealSparsity route below
    H_deeph_canon_sub = convert_operator(
        Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, H_deeph; hermitian=true
    )
    H_deeph_canon_sub = Quoll.cast_basisset(
        H_deeph_canon_sub, Quoll.op_basisset(fhi_csc_metadata)
    )

    @info "Before zeroing out: the operators should differ (DeepH carries extra blocks)"
    @test !same_data(H_deeph_canon, H_fhi_canon; compare_kwargs...)

    @info "Zeroing out the DeepH operator against the FHI-aims CSC sparsity"
    Quoll.zero_out_data!(H_deeph_canon, fhi_csc_metadata)

    @info "After zeroing out: the operators should agree"
    @test same_data(H_deeph_canon, H_fhi_canon; compare_kwargs...)

    @info "Building a SubBlockRealSparsity from the FHI-aims basis function radii"
    atoms = Quoll.op_atoms(fhi_csc_metadata)
    basisset_radii = attach_radii(Quoll.op_basisset(fhi_csc_metadata), SUBBLOCK_RADII)
    subblock_sparsity = Quoll.build_sparsity(
        Quoll.SubBlockRealSparsity, atoms, basisset_radii; hermitian=true
    )

    # The metadata is only a carrier for the sparsity: `zero_out_data!` takes the atoms, the
    # basis set and the sparsity from it, and no FHI-aims format actually stores its data
    # subblock-wise. It is still built around the FHI-aims source and SH convention, since
    # that is where the basis set and the radii come from
    subblock_metadata = Quoll.RealMetadata(
        Quoll.BasicMetadataContainer(
            Quoll.op_kind(fhi_csc_metadata),
            Quoll.op_source(fhi_csc_metadata),
            subblock_sparsity,
            basisset_radii,
            Quoll.op_shconv(fhi_csc_metadata),
            atoms,
        ),
    )
    @test Quoll.op_sparsity_type(typeof(subblock_metadata)) <: Quoll.SubBlockRealSparsity
    @test Quoll.same_basisset(Quoll.op_basisset(H_deeph_canon_sub), basisset_radii)

    @info "Zeroing out a second copy against the subblock sparsity"
    @test !same_data(H_deeph_canon_sub, H_fhi_canon; compare_kwargs...)
    Quoll.zero_out_data!(H_deeph_canon_sub, subblock_metadata)

    @info "Both zeroing routes should give the same result"
    @test same_data(H_deeph_canon_sub, H_deeph_canon; compare_kwargs...)
    @test same_data(H_deeph_canon_sub, H_fhi_canon; compare_kwargs...)
end
