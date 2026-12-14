# The overlap of a spin-polarised calculation has no spin.
#
# `overlaps.h5` of a spin-orbit DeepH directory holds the overlap without spin, in blocks
# of the spatial basis, and FHI-aims writes one `rs_overlap.*` for both channels of a
# collinear calculation. So the spin formats list no overlap, and the overlap is read
# with the format without spin. Asking a spin format for an overlap is an `ArgumentError`
# that says so.
#
# The spin formats once listed overlaps with a spin tag, and loading one threw a
# `MethodError`: `SpinsMetadata(source, kind, basis)` builds the spin layout of a
# Hamiltonian only (src/core/components/spin.jl).

@testset "overlap with a spin tag" begin
    untagged = Quoll.Overlap(; source=:ref)

    # DeepH, spin-orbit.
    mktempdir() do dir
        write_deeph_dir(dir, [[0, 1], [0, 1]]; spinful=true, overlap=true)
        H_kind = Quoll.Hamiltonian(; source=:ref, spin=:soc)
        tagged = Quoll.Overlap(; source=:ref, spin=:soc)

        # The spin format finds the Hamiltonian alone; the format without spin finds the
        # overlap.
        @test find_operatorkinds(M_DEEPH_SPIN, dir) == [H_kind]
        @test untagged in find_operatorkinds(M_DEEPH, dir)

        # The overlap loads without spin, with the blocks of overlaps.h5: four functions
        # per atom (s and p), not eight.
        S = load_operator(Quoll.Operator, M_DEEPH, dir, untagged)
        deeph = Quoll.default_shconv(Quoll.DeepHSource())
        S_canonical = canonical(S; out_shconv=deeph)
        stored = h5open(joinpath(dir, "overlaps.h5"), "r") do file
            Dict(
                (i, j) => permutedims(read(file[string([0, 0, 0, i, j])]), (2, 1)) for
                i in 1:2, j in 1:2
            )
        end
        @test size(stored[(1, 2)]) == (4, 4)
        @test all(block(S_canonical, i, j) == stored[(i, j)] for i in 1:2, j in 1:2)

        # Asking the spin format for an overlap, with the tag or without it.
        for kind in (tagged, untagged)
            load() = load_operator(Quoll.Operator, M_DEEPH_SPIN, dir, kind)
            @test outcome(load) == ArgumentError
            @test_throws "format without spin" load()
        end
    end

    # FHI-aims, collinear.
    mktempdir() do dir
        stored = write_fhiaims_dir(
            dir, SHELLS; files=("rs_overlap.out", "rs_hamiltonian_up.out")
        )
        H_kind = Quoll.Hamiltonian(; source=:ref, spin=:up)
        tagged = Quoll.Overlap(; source=:ref, spin=:up)

        @test find_operatorkinds(M_FHI_SPIN, dir) == [H_kind]
        @test find_operatorkinds(M_FHI, dir) == [untagged]

        # Control: the Hamiltonian of a channel loads.
        @test outcome(() -> load_operator(Quoll.Operator, M_FHI_SPIN, dir, H_kind)) == :ok

        # The overlap loads without spin, with the values of rs_overlap.out: the elements
        # (ib, jb) with ib ≤ jb, column by column.
        S = load_operator(Quoll.Operator, M_FHI, dir, untagged)
        nb = size(stored[R0], 1)
        @test Quoll.unwrap_data(Quoll.op_data(S)) ==
            [stored[R0][ib, jb] for jb in 1:nb for ib in 1:jb]

        for kind in (tagged, untagged)
            load() = load_operator(Quoll.Operator, M_FHI_SPIN, dir, kind)
            @test outcome(load) == ArgumentError
            @test_throws "format without spin" load()
        end
    end

    # An input file with a spin format that asks for an overlap is refused when it is
    # read, and not at the first directory. Without `operators` a spin format reads its
    # Hamiltonians.
    mktempdir() do dir
        for format in ("DeepH-spin", "FHI-aims-spin")
            input(operators...) = Configurations.from_dict(
                Quoll.Parser.InputParams,
                Dict("format" => format, "directory" => dir, operators...),
            )
            @test_throws "asks for an overlap" input("operators" => ["H", "S"])
            @test_throws ArgumentError input("operators" => "S")
            @test outcome(() -> input("operators" => "H")) == :ok
            @test all(kind -> kind isa Quoll.Hamiltonian, input().operators)
        end

        # Control: a format without spin reads the overlap.
        nospin = Configurations.from_dict(
            Quoll.Parser.InputParams,
            Dict("format" => "DeepH", "directory" => dir, "operators" => ["H", "S"]),
        )
        @test untagged in nospin.operators
    end
end
