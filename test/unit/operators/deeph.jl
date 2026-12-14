using Quoll
using StaticArrays
using Dictionaries
using AtomsBase
using Unitful
using HDF5

using Test
using AtomsBaseTesting
using Main.TestUtils

function write_get_deeph_ref(::Type{M}) where {M<:Quoll.DeepHBlockRealMetadata}
    #! format: off
    ks = [
        ( 0,  0,  0, 1, 1),
        ( 1,  0,  0, 1, 1),
        (-1,  0,  0, 1, 1),
        ( 0,  0,  1, 1, 2),
        ( 0,  0, -1, 2, 1),
        ( 0,  0,  0, 2, 2),
        ( 1,  0,  0, 2, 2),
        (-1,  0,  0, 2, 2),
    ]
    #! format: on
    blocks = [reshape(fill(10.0 * i, 4) .+ collect(1:4), 2, 2) for i in axes(ks, 1)]
    if M <: Quoll.DeepHBlockSpinRealMetadata
        blocks = [Complex{Float64}.(block) for block in blocks]
    end
    data = Quoll.wrap_data(M, Dictionary{NTuple{5,Int},Matrix{Float64}}(ks, blocks))

    ij2images = dictionary([
        (1, 1) => [SA[0, 0, 0], SA[1, 0, 0], SA[-1, 0, 0]],
        (1, 2) => [SA[0, 0, 1]],
        (2, 1) => [SA[0, 0, -1]],
        (2, 2) => [SA[0, 0, 0], SA[1, 0, 0], SA[-1, 0, 0]],
    ])
    images = [
        SA[0, 0, 0],
        SA[0, 0, -1],
        SA[0, 0, 1],
        SA[-1, 0, 0],
        SA[1, 0, 0],
    ]
    sparsity = Quoll.BlockRealSparsity(ij2images, images, false)

    h5open("hamiltonians.h5", "w") do db
        for (k, block) in zip(ks, blocks)
            k_str = string(collect(k))
            write(db, k_str, permutedims(block, (2, 1)))
        end
    end

    return data, sparsity
end

@testset "load_atoms" begin
    element_dat = """
    1
    1
    """

    site_positions_dat = """
    0.0 1.0
    0.0 2.0
    0.0 3.0
    """

    lat_dat = """
    2.0 0.0 0.0
    0.0 4.0 0.0
    0.0 0.0 6.0
    """

    cell_vectors = [
        SA[2.0, 0.0, 0.0],
        SA[0.0, 4.0, 0.0],
        SA[0.0, 0.0, 6.0],
    ]u"Å"
    ref_atoms = periodic_system(
        [
            :H => [0.0, 0.0, 0.0]u"Å"
            :H => [1.0, 2.0, 3.0]u"Å"
        ],
        cell_vectors,
    )

    setupteardown_tmp() do
        open("element.dat", "w") do io
            write(io, element_dat)
        end
        open("site_positions.dat", "w") do io
            write(io, site_positions_dat)
        end
        open("lat.dat", "w") do io
            write(io, lat_dat)
        end
        dir = pwd()
        atoms = Quoll.load_atoms(Quoll.DeepHSource(), dir)
        test_approx_eq(atoms, ref_atoms)
    end
end

@testset "BasisSetMetadata" begin
    orbital_types_dat = """
    0 0 1
    0 1
    """
    setupteardown_tmp() do
        open("orbital_types.dat", "w") do io
            write(io, orbital_types_dat)
        end
        z1 = ChemicalSpecies(:H)
        z2 = ChemicalSpecies(:Li)
        cell_vectors = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]u"Å"
        atoms = periodic_system(
            [
                z1 => [0, 0, 0]u"Å"
                z2 => [0, 0, 0.5]u"Å"
            ],
            cell_vectors,
        )

        @testset "No spin" begin
            kind = Quoll.Hamiltonian(spin=:none)
            basis_metadata = Quoll.BasisSetMetadata(Quoll.DeepHSource(), pwd(), atoms, kind)

            # Note the reordering of p functions
            @test basis_metadata.basis[z1] ==
                [
                Quoll.BasisMetadata(z1, 1, 0, 0, nothing)
                Quoll.BasisMetadata(z1, 2, 0, 0, nothing)
                Quoll.BasisMetadata(z1, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z1, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z1, 1, 1, 0, nothing)
            ]
            @test basis_metadata.basis[z2] ==
                [
                Quoll.BasisMetadata(z2, 1, 0, 0, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 0, nothing)
            ]
            @test basis_metadata.atom2species == [z1, z2]
        end

        @testset "SOC" begin
            kind = Quoll.Hamiltonian(spin=:soc)
            basis_metadata = Quoll.BasisSetMetadata(Quoll.DeepHSource(), pwd(), atoms, kind)

            # The basis set is doubled
            @test basis_metadata.basis[z1] ==
                [
                Quoll.BasisMetadata(z1, 1, 0, 0, nothing)
                Quoll.BasisMetadata(z1, 2, 0, 0, nothing)
                Quoll.BasisMetadata(z1, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z1, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z1, 1, 1, 0, nothing)
                Quoll.BasisMetadata(z1, 1, 0, 0, nothing)
                Quoll.BasisMetadata(z1, 2, 0, 0, nothing)
                Quoll.BasisMetadata(z1, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z1, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z1, 1, 1, 0, nothing)
            ]
            @test basis_metadata.basis[z2] ==
                [
                Quoll.BasisMetadata(z2, 1, 0, 0, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 0, nothing)
                Quoll.BasisMetadata(z2, 1, 0, 0, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 0, nothing)
            ]
            @test basis_metadata.atom2species == [z1, z2]
        end
    end

    @testset "SOC, single shell" begin
        orbital_types_dat = """
        0
        1
        """
        setupteardown_tmp() do
            open("orbital_types.dat", "w") do io
                write(io, orbital_types_dat)
            end
            z1 = ChemicalSpecies(:H)
            z2 = ChemicalSpecies(:Li)
            cell_vectors = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]u"Å"
            atoms = periodic_system(
                [
                    z1 => [0, 0, 0]u"Å"
                    z2 => [0, 0, 0.5]u"Å"
                ],
                cell_vectors,
            )

            kind = Quoll.Hamiltonian(spin=:soc)
            basis_metadata = Quoll.BasisSetMetadata(Quoll.DeepHSource(), pwd(), atoms, kind)

            # The up and the down copy of the shell follow one another with the same
            # quantum numbers, and each of them is reordered on its own
            @test basis_metadata.basis[z1] ==
                [
                Quoll.BasisMetadata(z1, 1, 0, 0, nothing)
                Quoll.BasisMetadata(z1, 1, 0, 0, nothing)
            ]
            @test basis_metadata.basis[z2] ==
                [
                Quoll.BasisMetadata(z2, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 0, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, -1, nothing)
                Quoll.BasisMetadata(z2, 1, 1, 0, nothing)
            ]
            @test Quoll.get_subblock_ranges(basis_metadata.basis[z1]) == [1:1, 2:2]
            @test Quoll.get_subblock_ranges(basis_metadata.basis[z2]) == [1:3, 4:6]
        end
    end
end

@testset "DeepHBlockRealMetadata" begin
    @testset "find_operatorkinds" begin
        paths = ["hamiltonians.h5", "overlaps.h5"]
        root, abspaths = create_temptree(paths)
        found_operatorkinds = find_operatorkinds(Quoll.DeepHBlockNoSpinRealMetadata, root)
        @test Set(found_operatorkinds) ==
            Set([Overlap(; source=:ref), Hamiltonian(; source=:ref)])

        # The overlap has no spin: it is found by the format without spin only
        found_operatorkinds = find_operatorkinds(Quoll.DeepHBlockSpinRealMetadata, root)
        @test Set(found_operatorkinds) == Set([Hamiltonian(; source=:ref, spin=:soc)])

        paths = ["foo"]
        root, abspaths = create_temptree(paths)
        found_operatorkinds = find_operatorkinds(Quoll.DeepHBlockNoSpinRealMetadata, root)
        @test isempty(found_operatorkinds)
    end

    @testset "get_avail_filename" begin
        kind = Hamiltonian(; source=:ref, spin=:soc)
        @test Quoll.get_avail_filename(
            Quoll.DeepHBlockSpinRealMetadata, Quoll.statictuple(kind)
        ) == "hamiltonians.h5"

        kind = Overlap(; source=:ref)
        @test Quoll.get_avail_filename(
            Quoll.DeepHBlockNoSpinRealMetadata, Quoll.statictuple(kind)
        ) == "overlaps.h5"

        # The spin format has no overlap, with a spin tag or without
        kind = Overlap(; source=:ref, spin=:soc)
        @test_throws ArgumentError Quoll.get_avail_filename(
            Quoll.DeepHBlockSpinRealMetadata, Quoll.statictuple(kind)
        )

        kind = Overlap(; source=:ref)
        @test_throws ArgumentError Quoll.get_avail_filename(
            Quoll.DeepHBlockSpinRealMetadata, Quoll.statictuple(kind)
        )
    end

    @testset "BlockRealSparsity" begin
        setupteardown_tmp() do
            _, ref_sparsity = write_get_deeph_ref(Quoll.DeepHBlockNoSpinRealMetadata)
            ref_images = ref_sparsity.images
            ref_ij2images = ref_sparsity.ij2images

            kind = Quoll.Hamiltonian(; source=:ref)
            sparsity = Quoll.BlockRealSparsity(
                Quoll.DeepHBlockNoSpinRealMetadata, pwd(), kind
            )
            images = sparsity.images
            ij2images = sparsity.ij2images

            @test sort(ref_images) == sort(images)
            for i in 1:2, j in 1:2
                @test sort(sparsity.ij2images[(i, j)]) == sort(ref_ij2images[(i, j)])
            end
        end
    end

    @testset "load_data" begin

        @testset "DeepHBlockNoSpinRealMetadata" begin
            setupteardown_tmp() do
                ref_data, _ = write_get_deeph_ref(Quoll.DeepHBlockNoSpinRealMetadata)
                ref_data_body = Quoll.unwrap_data(ref_data)

                kind = Quoll.Hamiltonian(; source=:ref)
                data = Quoll.load_data(Quoll.DeepHBlockNoSpinRealMetadata, pwd(), kind)
                data_body = Quoll.unwrap_data(data)
                
                @test keytype(data_body) <: NTuple{5,Int}
                @test eltype(data_body) <: Matrix{Float64}

                @test sort(keys(data_body)) == sort(keys(ref_data_body))
                for key in keys(ref_data_body)
                    @test data_body[key] == ref_data_body[key]
                end
            end
        end

        @testset "DeepHBlockSpinRealMetadata" begin
            setupteardown_tmp() do
                ref_data, _ = write_get_deeph_ref(Quoll.DeepHBlockSpinRealMetadata)
                ref_data_body = Quoll.unwrap_data(ref_data)

                kind = Quoll.Hamiltonian(; source=:ref, spin=:soc)
                data = Quoll.load_data(Quoll.DeepHBlockSpinRealMetadata, pwd(), kind)
                data_body = Quoll.unwrap_data(data)
                
                @test keytype(data_body) <: NTuple{5,Int}
                @test eltype(data_body) <: Matrix{Complex{Float64}}

                @test sort(keys(data_body)) == sort(keys(ref_data_body))
                for key in keys(ref_data_body)
                    @test data_body[key] == ref_data_body[key]
                end
            end
        end
    end

    @testset "write_orbital_types" begin
        # One line per atom, with the angular momentum of each shell
        orbital_types_dat = """
        0 0 1
        0 1
        """
        ref_orbital_types = [[0, 0, 1], [0, 1]]

        setupteardown_tmp() do
            open("orbital_types.dat", "w") do io
                write(io, orbital_types_dat)
            end
            z1 = ChemicalSpecies(:H)
            z2 = ChemicalSpecies(:Li)
            cell_vectors = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]u"Å"
            atoms = periodic_system(
                [
                    z1 => [0, 0, 0]u"Å"
                    z2 => [0, 0, 0.5]u"Å"
                ],
                cell_vectors,
            )

            source = Quoll.DeepHSource()
            shconv = Quoll.default_shconv(source)
            ij2images = dictionary([(1, 1) => [SA[0, 0, 0]]])
            sparsity = Quoll.BlockRealSparsity(ij2images, [SA[0, 0, 0]], false)

            @testset "No spin" begin
                kind = Quoll.Hamiltonian(; source=:ref)
                basisset = Quoll.BasisSetMetadata(source, pwd(), atoms, kind)
                basic = Quoll.BasicMetadataContainer(
                    kind, source, sparsity, basisset, shconv, atoms
                )
                operator = Quoll.build_operator(Quoll.Operator, Quoll.RealMetadata(basic))

                dir = mkdir("nospin")
                Quoll.write_orbital_types(dir, operator)

                orbital_types = [
                    parse.(Int, split(line)) for
                    line in readlines(joinpath(dir, "orbital_types.dat"))
                ]
                @test orbital_types == ref_orbital_types
            end

            @testset "SOC" begin
                kind = Quoll.Hamiltonian(; source=:ref, spin=:soc)
                basisset = Quoll.BasisSetMetadata(source, pwd(), atoms, kind)
                basic = Quoll.BasicMetadataContainer(
                    kind, source, sparsity, basisset, shconv, atoms
                )
                spins = Quoll.SpinsMetadata(source, kind, basisset)
                operator = Quoll.build_operator(
                    Quoll.Operator, Quoll.SpinRealMetadata(basic, spins)
                )

                dir = mkdir("soc")
                Quoll.write_orbital_types(dir, operator)

                # The basis set is doubled, but each shell is written once
                orbital_types = [
                    parse.(Int, split(line)) for
                    line in readlines(joinpath(dir, "orbital_types.dat"))
                ]
                @test orbital_types == ref_orbital_types
            end
        end
    end
end
