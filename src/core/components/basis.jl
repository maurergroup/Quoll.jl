"""
    BasisMetadata{E}

Metadata for a single basis function: chemical species `z`, principal quantum number `n`,
angular momentum `l`, magnetic quantum number `m` (always in wiki SH convention), and
optional `extras` (e.g. degeneracy labels). Two `BasisMetadata` are equal if all fields
match; they [`share_subblock`](@ref) if everything except `m` matches.
"""
struct BasisMetadata{E}
    z::ChemicalSpecies
    n::Int
    l::Int
    m::Int
    extras::E
end

function Base.hash(b::BasisMetadata, h::UInt)
    return hash(
        getfield(b, :z),
        hash(
            getfield(b, :n),
            hash(
                getfield(b, :l),
                hash(
                    getfield(b, :m),
                    hash(
                        getfield(b, :extras),
                        hash(:BasisMetadata, h),
                    ),
                ),
            ),
        ),
    )
end

function Base.:(==)(b1::BasisMetadata, b2::BasisMetadata)
    return (
        getfield(b1, :z) == getfield(b2, :z) &&
        getfield(b1, :n) == getfield(b2, :n) &&
        getfield(b1, :l) == getfield(b2, :l) &&
        getfield(b1, :m) == getfield(b2, :m) &&
        getfield(b1, :extras) == getfield(b2, :extras)
    )
end

function Base.isequal(b1::BasisMetadata, b2::BasisMetadata)
    return (
        isequal(getfield(b1, :z), getfield(b2, :z)) &&
        isequal(getfield(b1, :n), getfield(b2, :n)) &&
        isequal(getfield(b1, :l), getfield(b2, :l)) &&
        isequal(getfield(b1, :m), getfield(b2, :m)) &&
        isequal(getfield(b1, :extras), getfield(b2, :extras))
    )
end

"""
    share_subblock(b1::BasisMetadata, b2::BasisMetadata) -> Bool

Return `true` if `b1` and `b2` have the labels of the same angular momentum subblock (same
species, `n`, `l`, and extras — only `m` may differ).

Equal labels are necessary for two basis functions to belong to one subblock, and not
sufficient: a subblock holds each `m` once, so two shells with equal labels that follow one
another are two subblocks (see [`get_subblock_ranges`](@ref)).
"""
function share_subblock(b1::BasisMetadata, b2::BasisMetadata)
    return (
        isequal(getfield(b1, :z), getfield(b2, :z)) &&
        isequal(getfield(b1, :n), getfield(b2, :n)) &&
        isequal(getfield(b1, :l), getfield(b2, :l)) &&
        isequal(getfield(b1, :extras), getfield(b2, :extras))
    )
end

function Base.show(io::IO, basisf::BasisMetadata)
    return print(io, "$(basisf.z)$(basisf.n)$(basisf.l)$(basisf.m)")
end

"""
    BasisSetMetadata{B,A}

A basis set. Contains a `basis` dictionary mapping each `ChemicalSpecies` to its vector
of [`BasisMetadata`](@ref) entries, and an `atom2species` vector mapping atom indices
to species.
"""
struct BasisSetMetadata{B<:SpeciesAnyDict,A<:AbstractVector{ChemicalSpecies}}
    basis::B
    atom2species::A
end

function basis_atom(basisset::BasisSetMetadata, iat::Int)
    return basisset.basis[basisset.atom2species[iat]]
end

function basis_species(basisset::BasisSetMetadata, species::ChemicalSpecies)
    return basisset.basis[species]
end

get_unique_species(basisset::BasisSetMetadata) = unique(basisset.atom2species)

"""
    get_angular_momenta(basis) -> Vector{Int}

Return the angular momentum `l` of each subblock's representative basis function.

Subblocks with equal labels (see [`share_subblock`](@ref)) have one representative and give
one entry: the up and the down copy of a shell in a spin-orbit basis are listed once.
"""
function get_angular_momenta(basis::AbstractVector{T}) where {T<:BasisMetadata}
    return getfield.(get_basis_per_subblock(basis), :l)
end

"""
    get_subblock_ranges(basisset::BasisSetMetadata)
    get_subblock_ranges(basis_z::AbstractVector{<:BasisMetadata})

Return contiguous index ranges for each angular momentum subblock. The `BasisSetMetadata`
form returns a `Dictionary{ChemicalSpecies, Vector{UnitRange{Int}}}`. It is assumed that
all basis functions belonging to a sublock are next to each other.

A subblock is a run of neighbouring basis functions with equal labels (see
[`share_subblock`](@ref)) in which each `m` comes once: a run also ends where an `m` comes a
second time. This keeps apart two shells with equal labels that follow one another:

  - the up and the down copy of a shell in a spin-orbit basis, which lists the basis functions
    of a species twice, and
  - shells of equal `(n, l)` whose arbitrary degeneracy has not been lifted (see
    [`lift_arbitrary_degeneracy`](@ref)).
"""
function get_subblock_ranges(basisset::BasisSetMetadata)
    ranges_dict = Dictionary{ChemicalSpecies,Vector{UnitRange{Int}}}()
    for z in keys(basisset.basis)
        insert!(ranges_dict, z, get_subblock_ranges(basis_species(basisset, z)))
    end
    return ranges_dict
end

function get_subblock_ranges(basis_z::AbstractVector{<:BasisMetadata})
    ranges = UnitRange{Int}[]
    isempty(basis_z) && return ranges
    interval_start = firstindex(basis_z)

    for i in (firstindex(basis_z) + 1):lastindex(basis_z)
        # The next subblock starts where the labels change, or where an m comes a second
        # time: a subblock holds each m once, and a spin-orbit basis lists the functions
        # of a species twice with equal labels (up, then down)
        same_labels = share_subblock(basis_z[i - 1], basis_z[i])
        repeated_m = any(j -> basis_z[j].m == basis_z[i].m, interval_start:(i - 1))
        if !same_labels || repeated_m
            push!(ranges, interval_start:(i - 1))
            interval_start = i
        end
    end
    push!(ranges, interval_start:lastindex(basis_z))

    return ranges
end

"""
    same_basisset(bs1::BasisSetMetadata, bs2::BasisSetMetadata) -> Bool

Return `true` if `bs1` and `bs2` describe the same set of basis functions, allowing:

- a difference in the ordering of the magnetic quantum numbers `m` *within* each angular
  momentum subblock (legitimate when the two basis sets use different spherical harmonics
  conventions), and
- `extras` entries present on one side but not the other (legitimate after
  [`cast_basisset`](@ref), which may leave the result carrying *more* extras than its source).
  Keys present in *both* must agree — see [`compatible_extras`](@ref).

`z`, `n`, `l` and `m` must match exactly, as must `atom2species`, the species, and — per
species — the subblock structure.

!!! note "Subblock boundaries"

    Each basis set is decomposed into subblocks independently (see
    [`get_subblock_ranges`](@ref)): a subblock ends where the labels `(z, n, l, extras)`
    change, or where an `m` comes a second time. Two complete shells that follow one another
    are therefore two subblocks on both sides, whether `extras` tell them apart or not. In
    particular, two basis sets are decomposed alike whether or not an arbitrary degeneracy
    was lifted in one of them (see [`lift_arbitrary_degeneracy`](@ref)).
"""
function same_basisset(bs1::BasisSetMetadata, bs2::BasisSetMetadata)
    bs1.atom2species == bs2.atom2species || return false
    Set(keys(bs1.basis)) == Set(keys(bs2.basis)) || return false
    for z in keys(bs1.basis)
        same_basis_species(basis_species(bs1, z), basis_species(bs2, z)) || return false
    end
    return true
end

# Compare two per-species basis vectors, allowing only a reordering of the magnetic quantum
# number m within each angular momentum subblock, plus extras present on only one side.
function same_basis_species(
    basis1::AbstractVector{<:BasisMetadata}, basis2::AbstractVector{<:BasisMetadata}
)
    length(basis1) == length(basis2) || return false

    # SH convention reordering only permutes within a subblock, so subblock ranges must match.
    ranges1 = get_subblock_ranges(basis1)
    ranges2 = get_subblock_ranges(basis2)
    ranges1 == ranges2 || return false

    for r in ranges1
        # Sorting each subblock by m before comparing accepts an m reordering. Within a subblock
        # the m are unique, so the sorted order is unambiguous.
        sorted1 = sort(basis1[r]; by=b -> b.m)
        sorted2 = sort(basis2[r]; by=b -> b.m)
        all(same_basisfunction.(sorted1, sorted2)) || return false
    end
    return true
end

# Compare two basis functions exactly on z / n / l / m, and leniently on extras.
function same_basisfunction(b1::BasisMetadata, b2::BasisMetadata)
    return (
        isequal(getfield(b1, :z), getfield(b2, :z)) &&
        isequal(getfield(b1, :n), getfield(b2, :n)) &&
        isequal(getfield(b1, :l), getfield(b2, :l)) &&
        isequal(getfield(b1, :m), getfield(b2, :m)) &&
        compatible_extras(getfield(b1, :extras), getfield(b2, :extras))
    )
end

"""
    compatible_extras(extras1, extras2) -> Bool

Return `true` if two `extras` payloads do not contradict each other: every key present in
*both* must map to equal values. Keys present in only one of them are allowed, and `nothing`
(no extras) is compatible with anything.
"""
compatible_extras(::Nothing, ::Nothing) = true
compatible_extras(::Nothing, ::Any) = true
compatible_extras(::Any, ::Nothing) = true

function compatible_extras(extras1, extras2)
    for (key, value) in pairs(extras1)
        haskey(extras2, key) || continue
        isequal(value, extras2[key]) || return false
    end
    return true
end

"""
    get_indices_in_subblock(basisset::BasisSetMetadata)
    get_indices_in_subblock(basis_z::AbstractVector{<:BasisMetadata})

Return the 1-based position of each basis function within its subblock. Unlike `m`, this
reflects the actual ordering after SH convention reordering.
"""
function get_indices_in_subblock(basisset::BasisSetMetadata)
    indices_dict = Dictionary{ChemicalSpecies,Vector{Int}}()
    for z in keys(basisset.basis)
        insert!(indices_dict, z, get_indices_in_subblock(basis_species(basisset, z)))
    end
    return indices_dict
end

function get_indices_in_subblock(basis_z::AbstractVector{<:BasisMetadata})
    ranges = get_subblock_ranges(basis_z)
    norm_ranges = [first(ranges)...]

    for i in Base.Iterators.drop(eachindex(ranges), 1)
        cumsum_prev = last(ranges[i - 1])
        range = (first(ranges[i]) - cumsum_prev):(last(ranges[i]) - cumsum_prev)
        push!(norm_ranges, range...)
    end
    return norm_ranges
end

"""
    convert_basisset_shconv(basisset, shconv) -> BasisSetMetadata

Reorder each species' basis functions by the positional permutation of `shconv`, applied per
angular momentum subblock. The reordering is purely positional — it depends only on the
subblock `l`-structure, not on the current `m` ordering — so `shconv` must be the transformation
*from the input basis's current convention to the target*. Pass the target convention directly
when the input is wiki-ordered (as the format loaders do), or the delta `target ∘ inv(current)`
when the input is already in some convention (as `convert_metadata_basic` does).
"""
function convert_basisset_shconv(basisset::BasisSetMetadata, shconv::SHConvention)
    in_basis = basisset.basis
    out_basis = convert_speciesdict_shconv(in_basis, in_basis, shconv)
    return BasisSetMetadata(out_basis, basisset.atom2species)
end

"""
    cast_basisset(out_basisset, in_basisset) -> BasisSetMetadata

Return a copy of `out_basisset` whose principal quantum numbers `n` and `extras` have been
taken from `in_basisset`, matched subblock by subblock.

!!! warning "Only for basis sets already known to be identical"
    This is a metadata *re-labelling*, not a conversion. It assumes `out_basisset` and
    `in_basisset` describe the **same physical basis set** and differ only in how much metadata
    each format preserved (e.g. DeepH dumps lose the true `n` and the orbital-type `extras` that
    FHI-aims keeps). Subblock `i` of `out_basisset` unconditionally receives the `n` and
    `extras` of subblock `i` of `in_basisset`. If the two basis sets are not in fact the same,
    or if their subblocks are ordered differently, the transferred metadata is silently wrong.

Preserved from `out_basisset`: `z`, `l`, `m`, the ordering of the basis functions (and hence its
spherical harmonics convention) and `atom2species`.

`extras` are *merged*, not overwritten: `out_basisset`'s entries are kept — except `:dgen`,
which is dropped because it labels a degeneracy of the `n` being replaced — and `in_basisset`'s
entries, including its `:dgen`, are laid on top. A key present in both with differing values is
taken from `in_basisset` and warned about, since it suggests the two basis sets are not really
the same.

Throws `ArgumentError` if the two are structurally incompatible: differing species,
`atom2species`, number of subblocks, subblock angular momenta, or subblock `m` values.

See also [`same_basisset`](@ref), [`convert_basisset_shconv`](@ref).
"""
function cast_basisset(out_basisset::BasisSetMetadata, in_basisset::BasisSetMetadata)
    if Set(keys(out_basisset.basis)) != Set(keys(in_basisset.basis))
        throw(
            ArgumentError(
                "cast_basisset: out_basisset and in_basisset cover different species",
            ),
        )
    end
    if out_basisset.atom2species != in_basisset.atom2species
        throw(
            ArgumentError(
                "cast_basisset: out_basisset and in_basisset have different atom2species",
            ),
        )
    end

    # Widened extras key/value types, so the merged extras stay concretely typed
    K, V = get_extras_types(out_basisset, in_basisset)

    species_keys = collect(keys(out_basisset.basis))
    casts = [
        cast_basis_species(
            basis_species(out_basisset, z), basis_species(in_basisset, z), z, K, V
        )
        for z in species_keys
    ]

    # Fall back to `nothing` only when no basis function ends up carrying any extras at all,
    # so that every basis function shares one concrete extras type
    has_extras = any(any(!isempty, extras) for (_, extras) in casts)
    E = has_extras ? Base.ImmutableDict{K,V} : Nothing

    newbasis = Dict{ChemicalSpecies,Vector{BasisMetadata{E}}}()
    for (z, (ns, extras)) in zip(species_keys, casts)
        newbasis[z] = [
            BasisMetadata(b.z, ns[i], b.l, b.m, construct_extras(E, extras[i]))
            for (i, b) in enumerate(basis_species(out_basisset, z))
        ]
    end

    return BasisSetMetadata(Base.ImmutableDict(pairs(newbasis)...), out_basisset.atom2species)
end

# Cast one species' basis, returning the new `n` of each basis function and the merged extras
# of each basis function (as a vector of pairs, materialised into a dictionary later).
function cast_basis_species(
    out_basis_z::AbstractVector{<:BasisMetadata},
    in_basis_z::AbstractVector{<:BasisMetadata},
    z::ChemicalSpecies, ::Type{K}, ::Type{V},
) where {K,V}
    out_ranges = get_subblock_ranges(out_basis_z)
    in_ranges = get_subblock_ranges(in_basis_z)

    if length(out_ranges) != length(in_ranges)
        throw(
            ArgumentError(
                "cast_basisset: species $(z) has $(length(out_ranges)) subblocks in " *
                "out_basisset but $(length(in_ranges)) in in_basisset",
            ),
        )
    end

    ns = Vector{Int}(undef, length(out_basis_z))
    extras = Vector{Vector{Pair{K,V}}}(undef, length(out_basis_z))

    for (isub, (r_out, r_in)) in enumerate(zip(out_ranges, in_ranges))
        b_out = out_basis_z[first(r_out)]
        b_in = in_basis_z[first(r_in)]

        if !isequal(b_out.l, b_in.l)
            throw(
                ArgumentError(
                    "cast_basisset: subblock $(isub) of species $(z) has l = $(b_out.l) in " *
                    "out_basisset but l = $(b_in.l) in in_basisset",
                ),
            )
        end

        # Guards against partially filled subblocks, e.g. after `reduce_basisset`
        ms_out = sort(getfield.(out_basis_z[r_out], :m))
        ms_in = sort(getfield.(in_basis_z[r_in], :m))
        if ms_out != ms_in
            throw(
                ArgumentError(
                    "cast_basisset: subblock $(isub) of species $(z) has m = $(ms_out) in " *
                    "out_basisset but m = $(ms_in) in in_basisset",
                ),
            )
        end

        # `share_subblock` includes extras, so extras are uniform within a subblock and the
        # merge only needs computing once per subblock
        merged = merge_extras(b_out.extras, b_in.extras, z, K, V)

        for ib in r_out
            ns[ib] = b_in.n
            extras[ib] = merged
        end
    end

    return ns, extras
end

# Merge one subblock's extras: out's entries (minus `:dgen`) overlaid with in's entries.
function merge_extras(out_extras, in_extras, z::ChemicalSpecies, ::Type{K}, ::Type{V}) where {K,V}
    merged = Pair{K,V}[]

    if !isnothing(out_extras)
        for (key, value) in pairs(out_extras)
            # `:dgen` labels a degeneracy of the old `n`, which is about to be replaced
            isequal(key, :dgen) && continue
            push!(merged, key => value)
        end
    end

    isnothing(in_extras) && return merged

    for (key, value) in pairs(in_extras)
        i = findfirst(pair -> isequal(first(pair), key), merged)
        if isnothing(i)
            push!(merged, key => value)
            continue
        end
        if !isequal(last(merged[i]), value)
            @warn(
                "cast_basisset: extras key $(key) of species $(z) is being overwritten " *
                "($(last(merged[i])) -> $(value)), which suggests out_basisset and " *
                "in_basisset do not describe the same basis set"
            )
        end
        merged[i] = key => value
    end

    return merged
end

# Widened key/value types covering every extras entry of the given basis sets.
function get_extras_types(basissets::BasisSetMetadata...)
    keys_type = Union{}
    values_type = Union{}
    for basisset in basissets, basis_z in values(basisset.basis), b in basis_z
        extras = getfield(b, :extras)
        isnothing(extras) && continue
        for (key, value) in pairs(extras)
            keys_type = typejoin(keys_type, typeof(key))
            values_type = typejoin(values_type, typeof(value))
        end
    end

    # Neither basis set carries extras; the types are unused but must still be concrete
    keys_type === Union{} && (keys_type = Symbol)
    values_type === Union{} && (values_type = Symbol)
    return keys_type, values_type
end

construct_extras(::Type{Nothing}, ::Any) = nothing

function construct_extras(
    ::Type{Base.ImmutableDict{K,V}}, extras_pairs
) where {K,V}
    extras = Base.ImmutableDict{K,V}()
    for pair in extras_pairs
        extras = Base.ImmutableDict(extras, pair)
    end
    return extras
end

"""
    lift_arbitrary_degeneracy(basis)
    lift_arbitrary_degeneracy(basis_z)

When multiple subblocks share the same `(z, n, l)` (arbitrary degeneracy), add a `:dgen`
label to the `extras` field of each basis function to distinguish them.
"""
function lift_arbitrary_degeneracy(
    basis::Base.ImmutableDict{ChemicalSpecies,B}
) where {K,V,E<:Base.ImmutableDict{K,V},T<:BasisMetadata{E},B<:Vector{T}}
    # Check if there are any arbitrary degeneracies
    if !is_arbitrary_degeneracy(basis)
        return basis
    end

    # Construct new key-value types because a new key-value pair will be added
    Kₒᵤₜ = typejoin(K, Symbol)
    Vₒᵤₜ = typejoin(V, Symbol)

    newbasis = Dict{ChemicalSpecies,Vector{BasisMetadata{Base.ImmutableDict{Kₒᵤₜ,Vₒᵤₜ}}}}()
    for z in keys(basis)
        newbasis[z] = lift_arbitrary_degeneracy(basis[z])
    end

    return Base.ImmutableDict(pairs(newbasis)...)
end

# Split the arbitrarily degenerate basis functions into separate subsets
# - Iteratively search the first m=(-l:l) basis functions
# - Works assuming that the basis functions are in separate subblocks
#   and that each subblock is full (all ms for a given l present)
# Add additional labels to those subsets to extras (`:dgen = 1`) 
function lift_arbitrary_degeneracy(
    basis_z::AbstractVector{T}
) where {K,V,E<:Base.ImmutableDict{K,V},T<:BasisMetadata{E}}

    # Construct new key-value types because a new key-value pair will be added
    Kₒᵤₜ = typejoin(K, Symbol)
    Vₒᵤₜ = typejoin(V, Symbol)

    basis_extras_pairs =
        convert.(
            Vector{Pair{Kₒᵤₜ,Vₒᵤₜ}},
            collect.(pairs.(getfield.(basis_z, :extras))),
        )

    basis_per_subblock = get_basis_per_subblock(basis_z)
    for b in basis_per_subblock
        shared_ib_list = findall(b2 -> share_subblock(b, b2), basis_z)
        nb_subblock = length(shared_ib_list)
        nb_froml = (2b.l + 1)

        # If arbitrary degeneracy is present
        if nb_subblock > nb_froml
            n_subblocks = div(nb_subblock, nb_froml)
            for i_subblock in 1:n_subblocks

                # Find subblock basis indices in an arbitrarily degenerate larger subblock
                subblock_ib_list = shared_ib_list[[
                    findfirst(b2 -> isequal(m, b2.m), basis_z[shared_ib_list])
                    for m in ((-b.l):(b.l))
                ]]

                for ib in subblock_ib_list
                    # Add additional field in extras to the found basis functions
                    push!(basis_extras_pairs[ib], :dgen => Symbol(i_subblock))
                    # Remove the found basis functions from shared_ib_list
                    popat!(shared_ib_list, findfirst(isequal(ib), shared_ib_list))
                end
            end
        end
    end

    # Construct basis functions with the new extra metadata
    newbasis_z = [
        BasisMetadata(
            b.z, b.n, b.l, b.m,
            Base.ImmutableDict(p...),
        )
        for (b, p) in zip(basis_z, basis_extras_pairs)
    ]
    return newbasis_z
end

"""
    is_arbitrary_degeneracy(basisset) -> Bool
    is_arbitrary_degeneracy(basis_z) -> Bool

Check whether any species has multiple subblocks sharing the same `(n, l)` quantum numbers.
"""
is_arbitrary_degeneracy(basisset::BasisSetMetadata) = is_arbitrary_degeneracy(basisset.basis)

function is_arbitrary_degeneracy(basis::SpeciesAnyDict)
    return any(is_arbitrary_degeneracy.(values(basis)))
end

# Check if there are any duplicates in the basis
# - Filter all basis functions to only a single basis function per subblock
# - Check how many basis functions are equal to that basis function
# - Check if that number agrees with the angular momentum of that basis function
#   (check if not more, can be fewer if not all basis functions are used)
function is_arbitrary_degeneracy(basis_z::AbstractVector{<:BasisMetadata})
    basis_per_subblock = get_basis_per_subblock(basis_z)
    for b in basis_per_subblock
        ib_all = findall(b2 -> share_subblock(b, b2), basis_z)
        nb_subblock = length(ib_all)
        nb_froml = (2b.l + 1)
        if nb_subblock > nb_froml
            return true
        end
    end
    return false
end

function get_basis_per_subblock(basis_z::AbstractVector{<:BasisMetadata})
    basis_per_subblock_repeated = map(basis_z) do b
        ib_first = findfirst(b2 -> share_subblock(b, b2), basis_z)
        basis_z[ib_first]
    end
    return unique(basis_per_subblock_repeated)
end

"""
    reduce_basisset(basisset, subbasis; inverted=false) -> BasisSetMetadata
    reduce_basisset(basisset, subbasis_masks) -> BasisSetMetadata

Return a new `BasisSetMetadata` containing only the basis functions selected by `subbasis`
(a vector of `BasisMetadata` to keep). If `inverted=true`, keep the complement instead.
The second form accepts precomputed per-species `BitVector` masks.
"""
function reduce_basisset(
    basisset::BasisSetMetadata, subbasis::AbstractVector{<:BasisMetadata};
    inverted=false,
)
    subbasis_masks = get_subbasis_masks(basisset, subbasis; inverted=inverted)
    return reduce_basisset(basisset, subbasis_masks)
end

function reduce_basisset(
    basisset::BasisSetMetadata, subbasis_masks::SpeciesDictionary
)
    unique_species_keys = Indices(keys(basisset.basis))
    subbasis_dict = map(unique_species_keys) do z
        basis_z = basis_species(basisset, z)
        basis_z[subbasis_masks[z]]
    end
    return BasisSetMetadata(
        Base.ImmutableDict(pairs(subbasis_dict)...), basisset.atom2species
    )
end

"""
    get_subbasis_masks(basisset, subbasis; inverted=false) -> Dictionary{ChemicalSpecies, BitVector}

Compute per-species boolean masks indicating which basis functions belong to `subbasis`.
If `inverted=true`, the masks select the complement (i.e. everything *not* in `subbasis`).
"""
function get_subbasis_masks(
    basisset::BasisSetMetadata, subbasis::AbstractVector{<:BasisMetadata};
    inverted=false,
)
    unique_species_keys = Indices(keys(basisset.basis))

    return map(unique_species_keys) do z
        basis_z = basis_species(basisset, z)
        subbasis_z = filter(orbital -> isequal(orbital.z, z), subbasis)

        # Throw a warning if some orbitals in subbasis are not present in basisset
        # (which could happen if the orbitals were supplied incorrectly in the input file)
        if !all(subbasis_z .∈ Ref(basis_z))
            @warn "Some orbitals in the subbasis are not present in the full basis"
        end

        inverted ? basis_z .∉ Ref(subbasis_z) : basis_z .∈ Ref(subbasis_z)
    end
end

"""
    get_dense_subbasis_mask(basisset, subbasis; inverted=false) -> BitVector
    get_dense_subbasis_mask(basisset, subbasis_masks) -> BitVector

Flatten per-species subbasis masks into a single `BitVector` over all atoms (following
`atom2species` ordering), suitable for indexing into dense matrices.
"""
function get_dense_subbasis_mask(
    basisset::BasisSetMetadata, subbasis::AbstractVector{<:BasisMetadata};
    inverted=false,
)
    subbasis_masks = get_subbasis_masks(basisset, subbasis; inverted=inverted)
    return get_dense_subbasis_mask(basisset, subbasis_masks)
end

function get_dense_subbasis_mask(
    basisset::BasisSetMetadata, subbasis_masks::Dictionary{ChemicalSpecies,BitVector}
)
    return reduce(vcat, (subbasis_masks[z] for z in basisset.atom2species))
end

"""
    get_atom2nbasis(basisset) -> Vector{Int}

Return the number of basis functions per atom.
"""
function get_atom2nbasis(basisset::BasisSetMetadata)
    return get_atom2nbasis(basisset.basis, basisset.atom2species)
end
get_atom2nbasis(basis, atom2species) = [length(basis[z]) for z in atom2species]

"""
    get_atom2basis(basisset) -> Vector{UnitRange{Int}}

Return the global basis function index range for each atom.
"""
function get_atom2basis(basisset::BasisSetMetadata)
    return get_atom2basis(basisset.basis, basisset.atom2species)
end

function get_atom2basis(basis, atom2species)
    atom2nbasis = get_atom2nbasis(basis, atom2species)
    return get_atom2basis(atom2nbasis)
end

function get_atom2basis(atom2nbasis)
    n_atoms = length(atom2nbasis)
    atom2basis_start = cumsum(atom2nbasis) .- atom2nbasis .+ 1
    return [
        atom2basis_start[iat]:(atom2basis_start[iat] + atom2nbasis[iat] - 1)
        for iat in 1:n_atoms
    ]
end

"""
    get_basis2atom(basisset) -> Vector{Int}

Return the atom index for each global basis function index.
"""
function get_basis2atom(basisset::BasisSetMetadata)
    return get_basis2atom(basisset.basis, basisset.atom2species)
end

function get_basis2atom(basis, atom2species)
    atom2nbasis = get_atom2nbasis(basis, atom2species)
    return get_basis2atom(atom2nbasis)
end

function get_basis2atom(atom2nbasis)
    return reduce(vcat, [fill(iat, nbasis) for (iat, nbasis) in enumerate(atom2nbasis)])
end

"""
    get_species2nbasis(basisset) -> ImmutableDict{ChemicalSpecies, Int}

Return the number of basis functions per chemical species.
"""
function get_species2nbasis(basisset::BasisSetMetadata)
    d = Base.ImmutableDict(
        (
            z => length(basis_species(basisset, z))
            for z in keys(basisset.basis)
        )...,
    )
    return d
end

"""
    get_atom2offset(basisset) -> Vector{Int}

Return the cumulative basis function offset for each atom (number of basis functions
belonging to atoms with lower index).
"""
function get_atom2offset(basisset::BasisSetMetadata)
    atom2basis = get_atom2basis(basisset)
    return get_atom2offset(atom2basis)
end

get_atom2offset(atom2basis) = [first(interval) - 1 for interval in atom2basis]

function precompute_shifts(basisset::BasisSetMetadata, shconv::SHConvention)
    return precompute_shifts(basisset.basis, shconv)
end

function precompute_orders(basisset::BasisSetMetadata, shconv::SHConvention)
    return precompute_orders(basisset.basis, shconv)
end

function precompute_shphases(
    basisset::BasisSetMetadata, shconv::SHConvention, ::Val{D}=Val(1), ::Type{T}=Float64
) where {D,T}
    return precompute_shphases(basisset.basis, shconv, Val(D), T)
end

function precompute_signed_perm_matrices(
    basisset::BasisSetMetadata, shconv::SHConvention, ::Type{T}=Float64
) where {T}
    return precompute_signed_perm_matrices(basisset.basis, shconv, T)
end