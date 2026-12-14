"""
    AbstractSparsity

Abstract supertype for all sparsity patterns. All concrete subtypes store a `hermitian`
flag (accessible via `op_hermicity`) and, for real-space types, an `images` vector of
lattice translation vectors.
"""
abstract type AbstractSparsity end
op_hermicity(sparsity::AbstractSparsity) = sparsity.hermitian
op_images(sparsity::AbstractSparsity) = sparsity.images

struct CSCRealSparsity <: AbstractSparsity
    rowval::Vector{Int}
    colcellptr::Array{Int,3}
    images::Vector{SVector{3,Int}}
    hermitian::Bool
end

struct CSCRecipSparsity <: AbstractSparsity
    rowval::Vector{Int}
    colptr::Vector{Int}
    hermitian::Bool
end

"""
    BlockRealSparsity

Real-space sparsity resolved per atom pair. `ij2images` maps each atom pair `(i, j)` to the
lattice translations `R` for which that block is retained, and `images` is the union of all such
translations. This is the sparsity of the canonical block-real operator format and the layout its
data follows.

When `hermitian` is `true`, only `j ≥ i` atom pairs are stored (off-site partners follow by
Hermitian conjugation), while on-site pairs keep every image (both `R` and `-R`). See
[`SubBlockRealSparsity`](@ref) for the finer, angular-momentum-subblock-resolved variant.
"""
struct BlockRealSparsity <: AbstractSparsity
    ij2images::Dictionary{NTuple{2,Int},Vector{SVector{3,Int}}}
    images::Vector{SVector{3,Int}}
    hermitian::Bool
end

"""
    SubBlockRealSparsity

Real-space sparsity resolved down to angular momentum subblocks. On top of the atom-pair image
lists of [`BlockRealSparsity`](@ref) (`ij2images`, which still describes the atom-pair level and
the data layout), `ij2isbjsb2images` maps each atom pair `(i, j)` to a dictionary keyed by
subblock index pairs `(isb, jsb)`, each holding the images for which that particular subblock
pair is within its own cutoff. Every basis function of a subblock shares one cutoff, so a
subblock is the finest resolution of this pattern.

Subblock indices count the angular momentum subblocks of the atom's species in basis set order,
i.e. they index into [`get_subblock_ranges`](@ref)`(basisset)[z]`: `isb` indexes the subblocks
of atom `i` and `jsb` those of atom `j`.

Hermicity follows the same convention as [`BlockRealSparsity`](@ref): only `j ≥ i` atom pairs
are stored, and on-site pairs keep every image (both `R` and `-R`). In addition, on-site pairs
only store `jsb ≥ isb` subblock pairs; the remaining ones follow from `(jsb, isb)` at `-R`. No
information is lost, because the interatomic distance does not depend on the subblock, which
makes the on-site subblock pattern symmetric in `(isb, jsb)`.

Build one with [`build_sparsity`](@ref) from per-subblock radii (one cutoff vector per species)
or from a `BasisSetMetadata` carrying `:radius` extras.
"""
struct SubBlockRealSparsity <: AbstractSparsity
    ij2images::Dictionary{NTuple{2,Int},Vector{SVector{3,Int}}}
    ij2isbjsb2images::Dictionary{
        NTuple{2,Int},Dictionary{NTuple{2,Int},Vector{SVector{3,Int}}}
    }
    images::Vector{SVector{3,Int}}
    hermitian::Bool
end

struct BlockRecipSparsity <: AbstractSparsity
    ij::Vector{NTuple{2,Int}}
    hermitian::Bool
end

struct DenseRealSparsity <: AbstractSparsity
    images::Vector{SVector{3,Int}}
    hermitian::Bool
end

struct DenseRecipSparsity <: AbstractSparsity
    hermitian::Bool
end

### SPARSITY FROM NEIGHBOURLIST ###

"""
    build_sparsity(::Type{S}, atoms, radii; hermitian=false)
    build_sparsity(::Type{S}, atoms, basisset; hermitian=false)

Build a sparsity pattern of type `S` from an atomic system and interaction radii. Constructs a
neighbour list — whose cutoff is derived from `radii` via `get_maxedges` and `get_nlist_cut` —
and retains pairs within the sum of their radii. A pair at a distance equal to the sum of its
radii is retained.

`radii` may be:

- **per-species**: a dictionary of one scalar cutoff per `ChemicalSpecies`. Builds an atom-pair
  resolved pattern, e.g. a [`BlockRealSparsity`](@ref).
- **per-subblock**: a dictionary of one cutoff *vector* per species (one entry per angular
  momentum subblock, in basis set order; see [`get_subblock_radii`](@ref)). Required to build a
  subblock resolved [`SubBlockRealSparsity`](@ref); per-species scalar radii cannot convey how
  many subblocks a species has and are rejected for that type.

The `basisset` form reads per-subblock radii off the basis functions' `:radius` `extras` and
forwards to the `radii` form — a convenience for callers that keep cutoffs on the basis set
rather than passing them separately. Radii without units are assumed to be in Å.
"""
function build_sparsity(
    ::Type{S}, atoms::AbstractSystem, radii::SpeciesAnyDict;
    hermitian=false,
) where {S<:AbstractSparsity}
    @debug "Computing sparsity manually from radii"
    maxedges = get_maxedges(radii)
    nlist = PairList(atoms, get_nlist_cut(maxedges))
    return build_sparsity(S, atoms, nlist, maxedges; hermitian=hermitian)
end

# Per-species scalar radii cannot resolve subblocks (no way to know how many a species has).
# Narrowed to `{<:Number}` so per-subblock vector radii still reach the generic entry above;
# caught here so it fails before building a neighbour list
function build_sparsity(
    ::Type{<:SubBlockRealSparsity}, ::AbstractSystem, ::SpeciesAnyDict{<:Number};
    hermitian=false,
)
    throw(
        ArgumentError(
            "SubBlockRealSparsity needs per-subblock radii (a cutoff vector per species) or a " *
            "BasisSetMetadata carrying `:radius` extras; per-species scalar radii cannot " *
            "convey how many subblocks a species has",
        ),
    )
end

# Read per-subblock radii off the basis functions and forward to the radii entry. Niche path,
# kept out of the main conversion flow (which passes radii dictionaries directly)
function build_sparsity(
    ::Type{S}, atoms::AbstractSystem, basisset::BasisSetMetadata;
    hermitian=false,
) where {S<:AbstractSparsity}
    return build_sparsity(S, atoms, get_subblock_radii(basisset); hermitian=hermitian)
end

# NeighbourLists.jl keeps a pair when d < cutoff, and the builders keep it when d ≤ the
# cutoff of its pair. The list is built a little beyond the largest cutoff, so that the
# second rule alone decides.
const NLIST_MARGIN = 1e-8

# Compute the neighbour list cutoff from the species-pair cutoffs, whatever their shape:
# a single value per pair (per-species radii) or a matrix per pair (per-subblock radii)
function get_nlist_cut(maxedges::SpeciesPairAnyDict{<:Number})
    return maximum(values(maxedges)) * (1 + NLIST_MARGIN)
end
function get_nlist_cut(maxedges::SpeciesPairAnyDict{<:AbstractArray})
    return maximum(maximum, values(maxedges)) * (1 + NLIST_MARGIN)
end

function build_sparsity(
    ::Type{<:BlockRealSparsity},
    atoms::AbstractSystem,
    nlist::PairList,
    maxedges::SpeciesPairAnyDict{<:Number};
    hermitian=false,
)
    ij2images, _, images = build_ij2images(atoms, nlist, maxedges; hermitian=hermitian)
    return BlockRealSparsity(ij2images, images, hermitian)
end

# Per-subblock radii can still build an atom-pair resolved BlockRealSparsity: collapse each
# species pair to its largest subblock cutoff, i.e. the longest-ranged orbital pair
function build_sparsity(
    ::Type{S},
    atoms::AbstractSystem,
    nlist::PairList,
    maxedges::SpeciesPairAnyDict{<:AbstractMatrix};
    hermitian=false,
) where {S<:BlockRealSparsity}
    block_maxedges = Dict(zizj => maximum(edges) for (zizj, edges) in pairs(maxedges))
    return build_sparsity(S, atoms, nlist, block_maxedges; hermitian=hermitian)
end

function build_sparsity(
    ::Type{<:SubBlockRealSparsity},
    atoms::AbstractSystem,
    nlist::PairList,
    subblock_maxedges::SpeciesPairAnyDict{<:AbstractMatrix};
    hermitian=false,
)
    # The atom-pair level has to keep everything any subblock pair could need
    block_maxedges = Dict(
        zizj => maximum(edges)
        for (zizj, edges) in pairs(subblock_maxedges)
    )
    ij2images, ij2distances, images = build_ij2images(
        atoms, nlist, block_maxedges; hermitian=hermitian
    )

    subblock_maxedges_nounits = Base.ImmutableDict(
        (
            key => ustrip.(value)
            for (key, value) in pairs(subblock_maxedges)
        )...,
    )

    # Sift the images of each atom pair once more, now against the cutoff of each subblock
    # pair. Every image kept above is within the largest subblock cutoff of that atom pair,
    # so at least one subblock pair survives for each key of ij2images
    ij2isbjsb2images = map(keys(ij2images)) do ij
        iat, jat = ij
        images_ij = ij2images[ij]
        distances_ij = ij2distances[ij]
        edges_ij = subblock_maxedges_nounits[(species(atoms, iat), species(atoms, jat))]

        isbjsb2images = Dictionary{NTuple{2,Int},Vector{SVector{3,Int}}}()
        for isb in axes(edges_ij, 1), jsb in axes(edges_ij, 2)
            # On-site subblock sparsity is symmetric in (isb, jsb) because the distance does
            # not depend on the subblock, hence only the upper triangle is needed
            # (see the docstring of SubBlockRealSparsity)
            hermitian && iat == jat && jsb < isb && continue

            images_isbjsb = SVector{3,Int}[
                image
                for (image, r) in zip(images_ij, distances_ij)
                if r ≤ edges_ij[isb, jsb]
            ]

            isempty(images_isbjsb) && continue
            insert!(isbjsb2images, (isb, jsb), images_isbjsb)
        end

        isbjsb2images
    end

    return SubBlockRealSparsity(ij2images, ij2isbjsb2images, images, hermitian)
end

# Walk the neighbour list once, collecting for each atom pair the images within the cutoff of
# that pair together with the corresponding interatomic distances. Shared by the block-wise
# sparsity builders: SubBlockRealSparsity needs the distances to sift the images against
# per-subblock cutoffs without building a second neighbour list
function build_ij2images(
    atoms::AbstractSystem,
    nlist::PairList{T},
    maxedges::SpeciesPairAnyDict;
    hermitian=false,
) where {T}
    unique_ij = unique(zip(nlist.i, nlist.j))
    if hermitian
        unique_ij = [(i, j) for (i, j) in unique_ij if j ≥ i]
    end

    ij2images = Dictionary(unique_ij, [SVector{3,Int}[] for ij in unique_ij])
    # `Dictionary` aliases the key vector as its backing store, so two dictionaries built from
    # the same `unique_ij` object would share it and corrupt each other on `get!` insertion.
    # Give the distances their own copy of the keys.
    ij2distances = Dictionary(copy(unique_ij), [T[] for ij in unique_ij])

    maxedges_nounits = Base.ImmutableDict(
        (
            key => ustrip(value)
            for (key, value) in pairs(maxedges)
        )...,
    )

    for (pair, image) in zip(pairs(nlist), nlist.S)
        i, j = pair[1], pair[2]
        hermitian && i > j && continue

        # Sift edges which are beyond the cutoff value
        r = norm(pair[3])
        if r ≤ maxedges_nounits[(species(atoms, i), species(atoms, j))]
            push!(ij2images[(i, j)], image)
            push!(ij2distances[(i, j)], r)
        end
    end

    # Add self-interactions for R = [0, 0, 0]
    # This results in non-hermitian on-site ij2images even when hermitian is true.
    # Before having seen element-wise sparsity, there is no way to tell whether
    # any on-site blocks will only contain data in the upper diagonal.
    # Therefore, to be consistent with the rest of the code, I'm assuming that
    # on-site ij2images always contain mirror images even when they are
    # not strictly required e.g. during sparsity conversion from CSC to block-wise
    for (iat, _) in enumerate(atoms)
        ii = (iat, iat)

        # Add empty array if the key doesn't exist yet
        # (would be in the case of no i self-interactions across periodic boundaries)
        get!(Vector{SVector{3,Int}}, ij2images, ii)
        get!(Vector{T}, ij2distances, ii)
        push!(ij2images[ii], SA[0, 0, 0])
        push!(ij2distances[ii], zero(T))
    end

    # ij2images dictionary keys are constructed from the largest cutoff, which means
    # there is a chance that no images will be present for some of the keys. Such keys
    # need to be filtered out
    filter!(images_ij -> length(images_ij) > 0, ij2images)
    ij2distances = getindices(ij2distances, keys(ij2images))

    # Finally, remap images such that each atom is assumed to be in the central unit cell
    # (NeighbourLists.jl yields images where the images of original atoms is taken into
    # account, whereas here we assume that each atom is in the central unit cell; this is 
    # consistent with most machine learning methods and electronic structure packages)
    Rs_original = get_images(atoms)
    ij2images = map(keys(ij2images)) do ij
        i, j = ij
        ΔRji = Rs_original[j] - Rs_original[i]
        map(ij2images[ij]) do img
            img - ΔRji
        end
    end

    images = unique(vcat(values(ij2images)...))
    if hermitian
        images = union(images, -images)
    end

    return ij2images, ij2distances, images
end

function get_maxedges(radii::SpeciesAnyDict{T}) where {T<:Number}
    angstrom = unit(T) == NoUnits ? u"Å" : one(T)
    maxedges = Dict(
        (zi, zj) => (i_cut + j_cut) * angstrom
        for (zi, i_cut) in pairs(radii)
        for (zj, j_cut) in pairs(radii)
    )
    return maxedges
end

# Subblock resolved counterpart: each species pair maps to a matrix of cutoffs indexed by the
# subblock indices of the two species
function get_maxedges(radii::SpeciesAnyDict{V}) where {V<:AbstractVector{T}} where {T<:Number}
    angstrom = unit(T) == NoUnits ? u"Å" : one(T)
    maxedges = Dict(
        (zi, zj) => [
            (i_cut + j_cut) * angstrom
            for i_cut in i_cuts, j_cut in j_cuts
        ]
        for (zi, i_cuts) in pairs(radii)
        for (zj, j_cuts) in pairs(radii)
    )
    return maxedges
end

"""
    get_subblock_radii(basisset) -> Dictionary{ChemicalSpecies,Vector}
    get_subblock_radii(basis_z) -> Vector

Return the interaction radius of every angular momentum subblock, read from the `:radius`
entry of the `extras` field of its basis functions. Radii are given per subblock because all
basis functions of a subblock share one radius — [`share_subblock`](@ref) compares `extras`, so
a differing radius would place the basis functions in different subblocks to begin with.

Values may be numbers (optionally with units) or `Symbol`s / strings parsed as `Float64`; those
without units are assumed to be in Å. Throws an `ArgumentError` if a subblock carries no
`:radius`.
"""
function get_subblock_radii(basisset::BasisSetMetadata)
    unique_species_keys = Indices(keys(basisset.basis))
    return map(unique_species_keys) do z
        get_subblock_radii(basis_species(basisset, z))
    end
end

function get_subblock_radii(basis_z::AbstractVector{<:BasisMetadata})
    ranges = get_subblock_ranges(basis_z)
    return [get_basis_radius(basis_z[first(subblock)]) for subblock in ranges]
end

function get_basis_radius(basisf::BasisMetadata)
    extras = getfield(basisf, :extras)
    if isnothing(extras) || !haskey(extras, :radius)
        throw(
            ArgumentError(
                "get_subblock_radii: basis function $(basisf) carries no `:radius` entry " *
                "in its extras, which is required to resolve sparsity per subblock",
            ),
        )
    end
    return parse_basis_radius(extras[:radius])
end

parse_basis_radius(radius::Number) = radius
parse_basis_radius(radius::Symbol) = parse(Float64, String(radius))
parse_basis_radius(radius::AbstractString) = parse(Float64, radius)

### SPARSITY CONVERSIONS ###

"""
    convert_sparsity(::Type{Sₒᵤₜ}, in_sparsity, basisset; hermitian=false)

Convert a sparsity pattern to type `Sₒᵤₜ`, optionally changing hermicity. When input and
output types match, only the hermicity is adjusted. Cross-type conversions (e.g.
`CSCRealSparsity → BlockRealSparsity`, `BlockRealSparsity → DenseRecipSparsity`) are also
supported.
"""
function convert_sparsity(
    ::Type{S}, in_sparsity::S, ::BasisSetMetadata;
    hermitian=false,
) where {S<:AbstractSparsity}
    if hermitian
        return convert_to_hermitian(in_sparsity)
    else
        return convert_to_nonhermitian(in_sparsity)
    end
end

function convert_sparsity(
    ::Type{Sₒᵤₜ},
    in_sparsity::CSCRealSparsity,
    basisset::BasisSetMetadata;
    hermitian=false,
) where {Sₒᵤₜ<:BlockRealSparsity}
    basis2atom = get_basis2atom(basisset)
    if in_sparsity.hermitian
        out_sparsity = BlockRealSparsity(
            in_sparsity.colcellptr, in_sparsity.rowval, in_sparsity.images, basis2atom
        )
    else
        throw(error("Currently, converting non-hermitian CSCRealSparsity to
        BlockRealSparsity is not supported."))
    end
    # Pass through `convert_sparsity` to convert hermicity
    return convert_sparsity(Sₒᵤₜ, out_sparsity, basisset; hermitian=hermitian)
end

# NOTE:
# - Tried using LittleSet for a 2 atom system and it was ~10 times slower.
#   For more atoms where unit cells are larger LittleSet might outperform regular Set.
#   One could choose the type of set to use based on the number of images inside `images`
# - When hermitian = true, ij2images keys (ij pairs) are already in the upper
#   triangle as required
# - Currently this function only works when the CSC sparsity is hermitian
function BlockRealSparsity(
    colcellptr::Array{T,3}, rowval::Vector{T}, images, basis2atom::Vector{T}
) where {T<:Integer}
    natoms = maximum(basis2atom)
    ij2images_set = [Set{SVector{3,Int}}() for _ in 1:natoms, _ in 1:natoms]

    # Could define csc iteration, but i_atom_col would have to be evaluated in inner loop
    for i_cell in axes(colcellptr, 2)
        image = images[i_cell]

        for i_basis_col in axes(colcellptr, 3)
            i_atom_col = basis2atom[i_basis_col]

            i_index_first = colcellptr[1, i_cell, i_basis_col]
            i_index_last = colcellptr[2, i_cell, i_basis_col]

            for i_index in i_index_first:i_index_last
                i_basis_row = rowval[i_index]
                i_atom_row = basis2atom[i_basis_row]

                push!(ij2images_set[i_atom_row, i_atom_col], image)
            end
        end
    end

    ij_nonempty_cartesian = findall(!isempty, ij2images_set)
    ij2images = Dictionary(
        Tuple.(ij_nonempty_cartesian),
        collect.(ij2images_set[ij_nonempty_cartesian]),
    )

    # Make on-site atom pair sparsity non-hermitian even when hermitian == true.
    make_onsite_nonhermitian!(ij2images)

    return BlockRealSparsity(ij2images, images, true)
end

function convert_sparsity(
    ::Type{<:DenseRecipSparsity}, in_sparsity::BlockRealSparsity, ::BasisSetMetadata;
    hermitian=false,
)
    return DenseRecipSparsity(hermitian)
end

### SPARSITY HERMICITY CONVERSIONS ###

function convert_to_nonhermitian(sparsity::DenseRecipSparsity)
    !op_hermicity(sparsity) && return sparsity

    return DenseRecipSparsity(false)
end

function convert_to_nonhermitian(sparsity::BlockRealSparsity)
    !op_hermicity(sparsity) && return sparsity

    # Shallow copy
    ij2images_nonherm = copy(sparsity.ij2images)

    upper_ij = filter(keys(sparsity.ij2images)) do ij
        i, j = ij
        i < j
    end

    # Insert ji pairs with -R images to the copy
    for (i, j) in upper_ij
        insert!(ij2images_nonherm, (j, i), -sparsity.ij2images[(i, j)])
    end

    return BlockRealSparsity(ij2images_nonherm, sparsity.images, false)
end

function convert_to_hermitian(sparsity::DenseRecipSparsity)
    op_hermicity(sparsity) && return sparsity

    return DenseRecipSparsity(true)
end

function convert_to_hermitian(sparsity::BlockRealSparsity)
    op_hermicity(sparsity) && return sparsity

    # Upper plus diagonal
    upperd_ij = filter(keys(sparsity.ij2images)) do ij
        i, j = ij
        i ≤ j
    end
    ij2images_herm = getindices(sparsity.ij2images, upperd_ij)

    return BlockRealSparsity(ij2images_herm, sparsity.images, true)
end

function make_onsite_nonhermitian!(ij2images)
    onsite_keys = filter(keys(ij2images)) do ij
        i, j = ij
        i == j
    end

    for ii in onsite_keys
        ij2images[ii] = union(ij2images[ii], -ij2images[ii])
    end
    return ij2images
end

### UTILITY FUNCTIONS ###

"""
    get_iglobal2ilocal(sparsity::BlockRealSparsity)

Return per-pair index maps from global image indices to local image indices in `ij2images`.
"""
function get_iglobal2ilocal(sparsity::BlockRealSparsity)
    return get_iexternal2ilocal(sparsity.images, sparsity)
end

function get_iexternal2ilocal(images, sparsity::BlockRealSparsity)
    return map(sparsity.ij2images) do images_local
        indexin(images, images_local)
    end
end

function get_iexternal2imlocal(images, sparsity::BlockRealSparsity)
    return map(sparsity.ij2images) do images_local
        indexin(images, -images_local)
    end
end

# local ⊆ global
function get_ilocal2iglobal(sparsity::BlockRealSparsity)
    ilocal2iexternal = get_ilocal2iexternal(sparsity.images, sparsity)
    return map(ilocal2iexternal) do ilocal2iexternal_ij
        convert(Vector{Int}, ilocal2iexternal_ij)
    end
end

function get_ilocal2iexternal(images, sparsity::BlockRealSparsity)
    return map(sparsity.ij2images) do images_local
        indexin(images_local, images)
    end
end

function get_imlocal2iexternal(images, sparsity::BlockRealSparsity)
    return map(sparsity.ij2images) do images_local
        indexin(-images_local, images)
    end
end

# Assuming sparsity.ij2images[(i, j)] for i == j will contain
# redundant images even when sparsity.hermitian == true
# ⟹ returned values are never of type Nothing
function get_onsite_ilocal2imlocal(sparsity::BlockRealSparsity)
    onsite_keys = filter(keys(sparsity.ij2images)) do ij
        i, j = ij
        i == j
    end

    # ij keys
    ilocal2imlocal = map(view(sparsity.ij2images, onsite_keys)) do images_local
        indexin(images_local, -images_local)
    end

    # i keys
    return Dictionary(
        values(map(first, keys(ilocal2imlocal))),
        values(ilocal2imlocal),
    )
end

# For a given iR in ij2images[ij] that corresponds to some image R,
# return miR in ij2images[ji] that corresponds to -R.
# Valid only if non-hermitian, otherwise all (iat, jat) pairs where
# iat ≠ jat will yield Nothing arrays
function get_ilocal2imlocal(sparsity::BlockRealSparsity)
    @argcheck !op_hermicity(sparsity)
    return map(keys(sparsity.ij2images)) do ij
        i, j = ij
        images_ijR = sparsity.ij2images[(i, j)]
        images_jimR = sparsity.ij2images[(j, i)]
        indexin(images_ijR, -images_jimR)
    end
end
