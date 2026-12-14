using Quoll
using LinearAlgebra
using StaticArrays
using Unitful
using AtomsBase

using Test

@testset "check_kpoint_reduction" begin
    #     ┌─────────────────────────────────────────────────┐
    #  0.5│⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⡧⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤⠤│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠂⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠂⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     │⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    # -0.5│⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀│
    #     └─────────────────────────────────────────────────┘
    #     ⠀-0.5⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀0.5⠀

    is_shift = trues(3)
    mesh = [2, 2, 2]
    grid_address = [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [1, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [0, 1, 1],
        [1, 1, 1],
    ]
    k_all_reducible = [[1, 8], [2, 7], [3, 6], [4, 5]]
    #! format: off
    kirreds = [
        [ 1//4,  1//4,  1//4],
        [-1//4,  1//4,  1//4],
        [ 1//4, -1//4,  1//4],
        [-1//4, -1//4,  1//4],
    ]
    #! format: on

    rotations = [SMatrix{3,3}(I(3))]

    time_reversal = true
    @test Quoll.check_kpoint_reduction(
        rotations, time_reversal, is_shift, mesh, grid_address, k_all_reducible, kirreds
    ) == true

    time_reversal = false
    @test Quoll.check_kpoint_reduction(
        rotations, time_reversal, is_shift, mesh, grid_address, k_all_reducible, kirreds
    ) == false

    @testset "Hexagonal lattice" begin
        # Three-fold rotation about the third axis, in fractional coordinates of a
        # hexagonal lattice. K-points transform with the transpose S = W', which takes
        # (k₁, k₂) to (k₂, -k₁ - k₂) and is not among the rotations themselves
        #! format: off
        W = SMatrix{3,3}([
            0 -1  0;
            1 -1  0;
            0  0  1;
        ])
        #! format: on
        rotations = [SMatrix{3,3}(I(3)), W, W * W]
        time_reversal = false

        is_shift = falses(3)
        mesh = [3, 3, 1]
        grid_address = [
            [0, 0, 0],
            [1, 0, 0],
            [2, 0, 0],
            [0, 1, 0],
            [1, 1, 0],
            [2, 1, 0],
            [0, 2, 0],
            [1, 2, 0],
            [2, 2, 0],
        ]
        #! format: off
        kirreds = [
            [0//1, 0//1, 0//1],
            [1//3, 0//1, 0//1],
            [2//3, 0//1, 0//1],
            [1//3, 1//3, 0//1],
            [2//3, 2//3, 0//1],
        ]
        #! format: on

        # (1/3, 0) → (0, 2/3) → (2/3, 1/3), and (2/3, 0) → (0, 1/3) → (1/3, 2/3)
        k_all_reducible = [[1], [2, 7, 6], [3, 4, 8], [5], [9]]
        @test Quoll.check_kpoint_reduction(
            rotations, time_reversal, is_shift, mesh, grid_address, k_all_reducible, kirreds
        ) == true

        # The images under W itself, which takes (k₁, k₂) to (-k₂, k₁ - k₂):
        # (1/3, 0) → (0, 1/3) → (2/3, 2/3), and (2/3, 0) → (0, 2/3) → (1/3, 1/3)
        #! format: off
        kirreds = [
            [0//1, 0//1, 0//1],
            [1//3, 0//1, 0//1],
            [2//3, 0//1, 0//1],
            [2//3, 1//3, 0//1],
            [1//3, 2//3, 0//1],
        ]
        #! format: on
        k_all_reducible = [[1], [2, 4, 9], [3, 7, 5], [6], [8]]
        @test Quoll.check_kpoint_reduction(
            rotations, time_reversal, is_shift, mesh, grid_address, k_all_reducible, kirreds
        ) == false
    end

    @testset "Time reversal without inversion" begin
        # Two-fold rotation about the third axis: S takes (k₁, k₃) to (-k₁, k₃). Time
        # reversal adds -S for every S, here the inversion and (k₁, k₃) → (k₁, -k₃)
        #! format: off
        C2 = SMatrix{3,3}([
            -1  0  0;
             0 -1  0;
             0  0  1;
        ])
        #! format: on
        rotations = [SMatrix{3,3}(I(3)), C2]

        is_shift = falses(3)
        mesh = [3, 1, 3]
        grid_address = [
            [0, 0, 0],
            [1, 0, 0],
            [2, 0, 0],
            [0, 0, 1],
            [1, 0, 1],
            [2, 0, 1],
            [0, 0, 2],
            [1, 0, 2],
            [2, 0, 2],
        ]
        #! format: off
        kirreds = [
            [0//1, 0//1, 0//1],
            [1//3, 0//1, 0//1],
            [0//1, 0//1, 1//3],
            [1//3, 0//1, 1//3],
        ]
        #! format: on

        # (1/3, 1/3) → (2/3, 1/3) by S, (2/3, 2/3) by the inversion and (1/3, 2/3) by -S
        k_all_reducible = [[1], [2, 3], [4, 7], [5, 6, 9, 8]]

        time_reversal = true
        @test Quoll.check_kpoint_reduction(
            rotations, time_reversal, is_shift, mesh, grid_address, k_all_reducible, kirreds
        ) == true

        time_reversal = false
        @test Quoll.check_kpoint_reduction(
            rotations, time_reversal, is_shift, mesh, grid_address, k_all_reducible, kirreds
        ) == false
    end
end

@testset "construct_kgrid" begin
    cellvecs = SA[
        SA[10.0, 0.0, 0.0],
        SA[0.0, 10.0, 0.0],
        SA[0.0, 0.0, 10.0],
    ]u"Å"
    atoms = periodic_system(
        [
            ChemicalSpecies(:H1) => SA[0.00, 0.00, 0.00]u"Å",
            ChemicalSpecies(:H2) => SA[1.00, 1.00, 1.00]u"Å",
        ],
        cellvecs,
    )

    mesh = [2, 2, 2]
    shift = trues(3)

    @testset "No symmetries" begin
        kgrid = construct_kgrid(
            atoms; mesh=mesh, shift=shift, time_reversal=false, crystal_symmetry=false
        )
        @test length(kgrid.kpoints) == 8
        @test sum(kgrid.weights) ≈ 1.0
    end

    @testset "Time reversal" begin
        kgrid = construct_kgrid(
            atoms; mesh=mesh, shift=shift, time_reversal=true, crystal_symmetry=false
        )
        @test length(kgrid.kpoints) == 4
        @test sum(kgrid.weights) ≈ 1.0
    end

    @testset "All symmetries" begin
        kgrid = construct_kgrid(
            atoms; mesh=mesh, shift=shift, time_reversal=true, crystal_symmetry=true
        )
        @test length(kgrid.kpoints) == 2
        @test sum(kgrid.weights) ≈ 1.0
    end

    @testset "Hexagonal cell" begin
        # hcp: the rotations in fractional coordinates differ from their transposes
        a, c = 3.0, 5.0
        cellvecs = SA[
            SA[a, 0.0, 0.0],
            SA[-a / 2, a * sqrt(3) / 2, 0.0],
            SA[0.0, 0.0, c],
        ]u"Å"
        atoms = periodic_system(
            [
                ChemicalSpecies(:Mg) => SA[0.0, 0.0, 0.0]u"Å",
                ChemicalSpecies(:Mg) => SA[a / 2, a / (2 * sqrt(3)), c / 2]u"Å",
            ],
            cellvecs,
        )

        kgrid = construct_kgrid(
            atoms; mesh=[4, 4, 2], time_reversal=true, crystal_symmetry=true
        )
        @test kgrid.crystal_symmetry == true
        @test length(kgrid.kpoints) == 8
        @test sum(kgrid.weights) ≈ 1.0
    end

    @testset "No inversion symmetry" begin
        # Zincblende in its cubic cell: the point group has no inversion, so time
        # reversal makes more k-points equivalent
        a = 5.0
        cellvecs = SA[
            SA[a, 0.0, 0.0],
            SA[0.0, a, 0.0],
            SA[0.0, 0.0, a],
        ]u"Å"
        fcc = [SA[0.0, 0.0, 0.0], SA[0.0, 0.5, 0.5], SA[0.5, 0.0, 0.5], SA[0.5, 0.5, 0.0]]
        atoms = periodic_system(
            vcat(
                [ChemicalSpecies(:Ga) => (a * x)u"Å" for x in fcc],
                [ChemicalSpecies(:As) => (a * (x .+ 0.25))u"Å" for x in fcc],
            ),
            cellvecs,
        )

        kgrid = construct_kgrid(
            atoms; mesh=[4, 4, 4], time_reversal=false, crystal_symmetry=true
        )
        @test kgrid.crystal_symmetry == true
        @test length(kgrid.kpoints) == 11
        @test sum(kgrid.weights) ≈ 1.0

        kgrid = construct_kgrid(
            atoms; mesh=[4, 4, 4], time_reversal=true, crystal_symmetry=true
        )
        @test kgrid.crystal_symmetry == true
        @test kgrid.time_reversal == true
        @test length(kgrid.kpoints) == 10
        @test sum(kgrid.weights) ≈ 1.0
    end

    @testset "Mesh without the symmetry of the cell" begin
        # The rotations of this cell exchange the second and the third axis, and the mesh
        # has different numbers of points along them. Spglib then returns a reduction that
        # does not pass `check_kpoint_reduction`, and the full mesh is used instead
        cellvecs = SA[
            SA[3.0, 0.0, 0.0],
            SA[0.0, 3.0, 0.0],
            SA[0.0, 0.0, 3.0],
        ]u"Å"
        atoms = periodic_system(
            [
                ChemicalSpecies(:Po) => SA[0.0, 0.0, 0.0]u"Å",
                ChemicalSpecies(:Te) => SA[0.0, 1.5, 1.5]u"Å",
            ],
            cellvecs,
        )

        kgrid = @test_logs (:warn,) match_mode = :any construct_kgrid(
            atoms; mesh=[1, 2, 3], time_reversal=true, crystal_symmetry=true
        )
        @test kgrid.crystal_symmetry == false
        @test kgrid.time_reversal == false
        @test length(kgrid.kpoints) == 6
        @test sum(kgrid.weights) ≈ 1.0

        # Equal numbers of points along the two axes: the reduction is kept
        kgrid = construct_kgrid(
            atoms; mesh=[3, 4, 4], time_reversal=true, crystal_symmetry=true
        )
        @test kgrid.crystal_symmetry == true
        @test length(kgrid.kpoints) == 12
        @test sum(kgrid.weights) ≈ 1.0
    end
end

@testset "get_recip_mesh" begin
    real_lattice = 2π * [
        1.0 0.0 0.0;
        0.0 1.0 0.0;
        0.0 0.0 1.0;
    ]
    density = 5
    mesh_ref = [5, 5, 5]
    @test Quoll.get_recip_mesh(real_lattice, density) == mesh_ref
end

@testset "precompute_phases" begin
    ks = [[0, 0, 0], [0, 0, 0.5], [0, 0, -0.5]]
    ts = [[0, 0, 0], [0, 0, 1], [0, 0, -1]]
    phases_ref = [
        exp(2π * im * 0.0) exp(2π * im *  0.0) exp(2π * im *  0.0);
        exp(2π * im * 0.0) exp(2π * im *  0.5) exp(2π * im * -0.5);
        exp(2π * im * 0.0) exp(2π * im * -0.5) exp(2π * im *  0.5);
    ]
    @test Quoll.precompute_phases(ks, ts) ≈ phases_ref
end