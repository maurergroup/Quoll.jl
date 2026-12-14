# The k-grid symmetry check keeps the reductions of spglib that are right.
#
# `construct_kgrid` reduces the grid with spglib and then checks that every grid point is
# an image of its irreducible point k: `S * k` up to an integer vector, for some operation
# S (`check_kpoint_reduction` in src/core/components/kpoints.jl). When the check fails,
# Quoll falls back to the full grid without symmetry.
#
# The operations S that act on k-points are not the rotations W that spglib returns:
#
# (a) W is a rotation in the basis of the real lattice; k-points transform with its
#     transpose. The two sets of matrices are equal when every transpose is itself in the
#     group (orthogonal integer matrices, as in a cubic cell) and differ otherwise
#     (hexagonal axes).
# (b) Under time reversal the grid is reduced with -S for every S, and not with the single
#     operation -I. The two differ for a point group without inversion.
#
# spglib builds exactly this set from the rotations it is given (`get_point_group_reciprocal`
# in its `kpoint.c`). The check once tested `W * k`, with -I for time reversal, and so
# rejected the valid reductions of the cases (a) and (b) below.
#
# The check comes from DFTK (`_check_kpoint_reduction` in its `src/bzmesh.jl`), which tests
# `symop.S * k` with `S = W'` and never asks spglib for time reversal.
#
# The check and its fallback are needed: case (c) below is a reduction that spglib gets
# wrong (spglib issue #101), and there Quoll's fallback is the right result.

using Spglib
using LinearAlgebra

@testset "k-grid symmetry check" begin
    cubic(a) = [SA[a, 0.0, 0.0], SA[0.0, a, 0.0], SA[0.0, 0.0, a]]u"Å"
    kept(atoms, mesh; time_reversal) =
        construct_kgrid(atoms; mesh, time_reversal, crystal_symmetry=true).crystal_symmetry

    # spglib's reduction of a mesh, and three verdicts on it:
    # - `check`: Quoll's check;
    # - `reciprocal`: every grid point is `S * k` of its irreducible point for an operation
    #   that acts on k-points (the transposes, and minus each under time reversal), written
    #   out here independently of Quoll;
    # - `direct`: the same with the rotations as spglib returns them and -I for time
    #   reversal, which is what the check once tested.
    function checks(atoms, mesh; time_reversal)
        cell = Quoll.get_spglib_cell(atoms)
        rotations = Quoll.get_symmetry_rotations(cell; crystal_symmetry=true, symprec=1e-5)
        reduced = Spglib.get_stabilized_reciprocal_mesh(
            rotations, mesh; is_shift=falses(3), is_time_reversal=time_reversal
        )
        table = reduced.ir_mapping_table
        orbits = [findall(isequal(index), table) for index in unique(table)]
        irreducible = [
            Quoll.normalize_kpoint_coordinate(SVector{3}(k)) for
            k in Spglib.eachpoint(reduced)
        ]

        function reproduces(operations)
            return all(zip(orbits, irreducible)) do (orbit, k)
                all(orbit) do index
                    kred = reduced.grid_address[index] .// mesh
                    any(S -> all(isinteger, kred - S * k), operations)
                end
            end
        end
        reciprocal = [SMatrix{3,3,Int}(W') for W in rotations]
        time_reversal && append!(reciprocal, [-S for S in reciprocal])
        direct = [SMatrix{3,3,Int}(W) for W in rotations]
        time_reversal && push!(direct, SMatrix{3,3,Int}(-I))

        return (;
            reduced=length(orbits) < prod(mesh),
            inversion=any(W -> W == -I, rotations),
            transposes_in_group=all(W -> W' in rotations, rotations),
            check=Quoll.check_kpoint_reduction(
                rotations, time_reversal, falses(3), mesh, reduced.grid_address, orbits,
                irreducible,
            ),
            reciprocal=reproduces(reciprocal),
            direct=reproduces(direct),
        )
    end

    # Control: a simple cubic cell keeps its reduction, with and without time reversal.
    polonium = periodic_system([ChemicalSpecies(:Po) => SA[0.0, 0.0, 0.0]u"Å"], cubic(3.0))
    @test kept(polonium, [4, 4, 4]; time_reversal=false)
    @test kept(polonium, [4, 4, 4]; time_reversal=true)

    # (a) A hexagonal cell (hcp, two atoms). Its point group has inversion, so (b) plays no
    # part: the rotations as spglib returns them do not reproduce the grid, with or without
    # time reversal, and their transposes do.
    a, c = 3.0, 5.0
    hcp = periodic_system(
        [
            ChemicalSpecies(:Mg) => SA[0.0, 0.0, 0.0]u"Å",
            ChemicalSpecies(:Mg) => SA[a / 2, a / (2 * sqrt(3)), c / 2]u"Å",
        ],
        [SA[a, 0.0, 0.0], SA[-a / 2, a * sqrt(3) / 2, 0.0], SA[0.0, 0.0, c]]u"Å",
    )
    for time_reversal in (false, true)
        result = checks(hcp, [4, 4, 2]; time_reversal)
        @test result.reduced && result.inversion && !result.transposes_in_group
        @test !result.direct
        @test result.reciprocal
        @test result.check
        @test kept(hcp, [4, 4, 2]; time_reversal)
    end

    # (b) Zincblende in its cubic cell: every transpose is in the group, so (a) plays no
    # part, and the point group has no inversion. Without time reversal the rotations
    # reproduce the grid as they are; with it, -I alone does not, and minus each rotation
    # does.
    fcc = [SA[0.0, 0.0, 0.0], SA[0.0, 0.5, 0.5], SA[0.5, 0.0, 0.5], SA[0.5, 0.5, 0.0]]
    zincblende = periodic_system(
        vcat(
            [ChemicalSpecies(:Ga) => (5.0 * f)u"Å" for f in fcc],
            [ChemicalSpecies(:As) => (5.0 * (f + SA[0.25, 0.25, 0.25]))u"Å" for f in fcc],
        ),
        cubic(5.0),
    )
    without = checks(zincblende, [4, 4, 4]; time_reversal=false)
    @test without.reduced && !without.inversion && without.transposes_in_group
    @test without.direct && without.reciprocal
    @test without.check
    @test kept(zincblende, [4, 4, 4]; time_reversal=false)

    with = checks(zincblende, [4, 4, 4]; time_reversal=true)
    @test !with.direct
    @test with.reciprocal
    @test with.check
    @test kept(zincblende, [4, 4, 4]; time_reversal=true)

    # (c) Not a Quoll bug: a reduction that spglib gets wrong (spglib issue #101). The
    # rotations of this cell exchange the second and third axes. With different mesh
    # numbers along them, spglib maps points to points that are not their images. The
    # point group has inversion and holds every transpose, so the two sets of operations
    # are equal: neither reproduces the grid, the check rejects the reduction, and Quoll
    # rightly returns the full grid, with a warning.
    pair = periodic_system(
        [
            ChemicalSpecies(:Po) => SA[0.0, 0.0, 0.0]u"Å",
            ChemicalSpecies(:Te) => SA[0.0, 1.5, 1.5]u"Å",
        ],
        cubic(3.0),
    )
    for time_reversal in (false, true)
        wrong = checks(pair, [1, 2, 3]; time_reversal)
        @test wrong.reduced && wrong.inversion && wrong.transposes_in_group
        @test !wrong.direct && !wrong.reciprocal
        @test !wrong.check
        fallback = @test_logs (:warn, r"mesh") match_mode = :any construct_kgrid(
            pair; mesh=[1, 2, 3], time_reversal, crystal_symmetry=true
        )
        @test !fallback.crystal_symmetry && !fallback.time_reversal
        @test Quoll.get_nkpoints(fallback) == 6
        # Equal mesh numbers along the two axes: the reduction is valid and is kept.
        right = checks(pair, [3, 4, 4]; time_reversal)
        @test right.reduced && right.direct && right.reciprocal
        @test right.check
        @test kept(pair, [3, 4, 4]; time_reversal)
    end
end
