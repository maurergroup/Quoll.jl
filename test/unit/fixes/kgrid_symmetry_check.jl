# The k-grid symmetry check rejects valid reductions.
#
# `construct_kgrid` reduces the grid with spglib and then checks that every grid point is
# an image of its irreducible point k: `W * k` up to an integer vector, for some rotation W
# (`check_kpoint_reduction` in src/core/components/kpoints.jl). When the check fails, Quoll
# blames spglib and falls back to the full grid without symmetry. The check has two defects:
#
# (a) W is a rotation in the basis of the real lattice; k-points transform with its
#     transpose. The two sets of matrices are equal when every transpose is itself in the
#     group (orthogonal integer matrices, as in a cubic cell) and differ otherwise
#     (hexagonal axes).
# (b) Time reversal is added as the single operation -I. The grid is reduced with -W for
#     every W, so the check fails for a point group without inversion.
#
# spglib's reduction passes the check with the operations that act on k-points: the
# transposes, and minus each of them under time reversal. spglib builds exactly this set
# from the rotations it is given (`get_point_group_reciprocal` in its `kpoint.c`).
#
# The check comes from DFTK (`_check_kpoint_reduction` in its `src/bzmesh.jl`). DFTK tests
# `symop.S * k`, where `S = W'`, and never asks spglib for time reversal; Quoll tests
# `W * k` and adds time reversal.
#
# The check and its fallback are needed: case (c) below is a reduction that spglib gets
# wrong (spglib issue #101), and there Quoll's fallback is the right result.

using Spglib
using LinearAlgebra

@testset "k-grid symmetry check" begin
    cubic(a) = [SA[a, 0.0, 0.0], SA[0.0, a, 0.0], SA[0.0, 0.0, a]]u"Å"
    kept(atoms, mesh; time_reversal) =
        construct_kgrid(atoms; mesh, time_reversal, crystal_symmetry=true).crystal_symmetry

    # The check itself, on spglib's reduction: as Quoll calls it, and with the operations
    # that act on k-points.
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
        check(rotations, time_reversal) = Quoll.check_kpoint_reduction(
            rotations, time_reversal, falses(3), mesh, reduced.grid_address, orbits,
            irreducible,
        )
        reciprocal = [SMatrix{3,3,Int}(W') for W in rotations]
        time_reversal && append!(reciprocal, [-W for W in reciprocal])
        return (;
            reduced=length(orbits) < prod(mesh),
            inversion=any(W -> W == -I, rotations),
            transposes_in_group=all(W -> W' in rotations, rotations),
            as_called=check(rotations, time_reversal),
            reciprocal=check(reciprocal, false),
        )
    end

    # Control: a simple cubic cell keeps its reduction, with and without time reversal.
    polonium = periodic_system([ChemicalSpecies(:Po) => SA[0.0, 0.0, 0.0]u"Å"], cubic(3.0))
    @test kept(polonium, [4, 4, 4]; time_reversal=false)
    @test kept(polonium, [4, 4, 4]; time_reversal=true)

    # (a) A hexagonal cell (hcp, two atoms). Its point group has inversion, so (b) plays no
    # part: the check fails with and without time reversal.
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
        @test !result.as_called
        @test result.reciprocal
        @test !kept(hcp, [4, 4, 2]; time_reversal)
        @test_broken kept(hcp, [4, 4, 2]; time_reversal)
    end

    # (b) Zincblende in its cubic cell: every transpose is in the group, so (a) plays no
    # part, and the point group has no inversion. The check passes without time reversal
    # and fails with it.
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
    @test without.as_called
    @test kept(zincblende, [4, 4, 4]; time_reversal=false)

    with = checks(zincblende, [4, 4, 4]; time_reversal=true)
    @test !with.as_called
    @test with.reciprocal
    @test !kept(zincblende, [4, 4, 4]; time_reversal=true)
    @test_broken kept(zincblende, [4, 4, 4]; time_reversal=true)

    # (c) Not a Quoll bug: a reduction that spglib gets wrong (spglib issue #101). The
    # rotations of this cell exchange the second and third axes. With different mesh
    # numbers along them, spglib maps points to points that are not their images. The
    # point group has inversion and holds every transpose, so both forms of the check
    # agree: they reject the reduction, and Quoll rightly returns the full grid.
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
        @test !wrong.as_called && !wrong.reciprocal
        @test !kept(pair, [1, 2, 3]; time_reversal)
        # Equal mesh numbers along the two axes: the reduction is valid and is kept.
        right = checks(pair, [3, 4, 4]; time_reversal)
        @test right.reduced && right.as_called && right.reciprocal
        @test kept(pair, [3, 4, 4]; time_reversal)
    end
end
