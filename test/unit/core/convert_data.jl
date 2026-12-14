#! format: off
using Quoll
using StaticArrays
using Dictionaries
using AtomsBase
using Unitful

using Test
using Main.TestFixtures

### convert_data! dispatch ###

@testset "convert_data! dispatch" begin

    @testset "DeepH Op → Canonical KeyedOp (NoKeydata → HasKeydata)" begin
        # Input: DeepH Operator (NoKeydata) with nonzero data
        in_metadata = make_deeph_block_real_metadata(; hermitian=false)
        in_operator = Quoll.build_operator(Quoll.Operator, in_metadata; value=1.0)

        # Output: Canonical KeyedOperator (HasKeydata) with matching metadata
        out_metadata = Quoll.convert_metadata(Quoll.CanonicalBlockRealMetadata, in_metadata)
        out_operator = Quoll.build_operator(Quoll.KeyedOperator, out_metadata)

        # Dispatch should route through (HasKeydata, NoKeydata) → (KDₒᵤₜ, Dₒᵤₜ, Dᵢₙ)
        Quoll.convert_data!(out_operator, in_operator)

        @test out_operator isa Quoll.KeyedOperator
        @test Quoll.trait(Quoll.KeyedTrait, typeof(out_operator)) == Quoll.HasKeydata()
        @test Quoll.op_data(out_operator) isa Quoll.CanonicalBlockRealData
        @test Quoll.op_keydata(out_operator) isa Quoll.CanonicalBlockRealKeyData

        # Data should have been transferred (not all zeros)
        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        has_nonzero = any(block -> any(block .!= 0.0), values(keydata_body))
        @test has_nonzero
    end

    @testset "Canonical KeyedOp → DeepH Op (HasKeydata → NoKeydata)" begin
        # Input: Canonical KeyedOperator (HasKeydata) with nonzero data
        in_metadata = make_canonical_block_real_metadata(; hermitian=false)
        in_operator = Quoll.build_operator(Quoll.KeyedOperator, in_metadata; value=1.0)

        # Output: DeepH Operator (NoKeydata) with matching metadata
        out_metadata = Quoll.convert_metadata(Quoll.DeepHBlockRealMetadata, in_metadata)
        out_operator = Quoll.build_operator(Quoll.Operator, out_metadata)

        # Dispatch should route through (NoKeydata, HasKeydata) → (Dₒᵤₜ, KDᵢₙ, Dᵢₙ)
        Quoll.convert_data!(out_operator, in_operator)

        @test out_operator isa Quoll.Operator
        @test Quoll.trait(Quoll.KeyedTrait, typeof(out_operator)) == Quoll.NoKeydata()
        @test Quoll.op_data(out_operator) isa Quoll.DeepHBlockRealData

        # Data should have been transferred
        data_body = Quoll.unwrap_data(Quoll.op_data(out_operator))
        has_nonzero = any(block -> any(block .!= 0.0), values(data_body))
        @test has_nonzero
    end

    @testset "output data types match metadata" begin
        # DeepH → Canonical: verify data type aliases are correctly resolved by dispatch
        in_metadata = make_deeph_block_real_metadata(; hermitian=false)
        in_op = Quoll.build_operator(Quoll.Operator, in_metadata; value=1.0)

        out_metadata = Quoll.convert_metadata(Quoll.CanonicalBlockRealMetadata, in_metadata)
        out_op = Quoll.build_operator(Quoll.KeyedOperator, out_metadata)
        Quoll.convert_data!(out_op, in_op)

        Mₒᵤₜ = typeof(Quoll.op_metadata(out_op))
        @test typeof(Quoll.op_data(out_op)) <: Quoll.op_data_type(Mₒᵤₜ)
        @test typeof(Quoll.op_keydata(out_op)) <: Quoll.op_keydata_type(Mₒᵤₜ)
    end

end

### convert_operator end-to-end ###

@testset "convert_operator" begin

    @testset "Canonical KeyedOp → DeepH Op" begin
        in_operator = make_canonical_block_real_keyed_operator(; value=1.0)

        out_operator = Quoll.convert_operator(
            Quoll.Operator, Quoll.DeepHBlockRealMetadata, in_operator
        )

        # Verify full pipeline result
        @test out_operator isa Quoll.Operator
        @test Quoll.op_source(out_operator) isa Quoll.DeepHSource
        @test Quoll.op_sparsity(out_operator) isa Quoll.BlockRealSparsity
        @test Quoll.op_shconv(out_operator) == Quoll.default_shconv(Quoll.DeepHSource())
        @test Quoll.op_data(out_operator) isa Quoll.DeepHBlockRealData

        # Data should have been converted
        data_body = Quoll.unwrap_data(Quoll.op_data(out_operator))
        has_nonzero = any(block -> any(block .!= 0.0), values(data_body))
        @test has_nonzero
    end

    @testset "DeepH Op → Canonical KeyedOp" begin
        in_operator = make_deeph_block_real_operator(; value=1.0)

        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator
        )

        @test out_operator isa Quoll.KeyedOperator
        @test Quoll.op_source(out_operator) isa Quoll.CanonicalSource
        @test Quoll.op_sparsity(out_operator) isa Quoll.BlockRealSparsity
        @test Quoll.op_shconv(out_operator) == Quoll.default_shconv(Quoll.CanonicalSource())
        @test Quoll.op_data(out_operator) isa Quoll.CanonicalBlockRealData
        @test Quoll.op_keydata(out_operator) isa Quoll.CanonicalBlockRealKeyData

        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        has_nonzero = any(block -> any(block .!= 0.0), values(keydata_body))
        @test has_nonzero
    end

    @testset "metadata is correctly converted in pipeline" begin
        in_operator = make_deeph_block_real_operator(; value=1.0)

        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator
        )

        # The output metadata should be a proper Canonical metadata
        out_metadata = Quoll.op_metadata(out_operator)
        @test out_metadata isa Quoll.RealMetadata
        @test Quoll.op_source(out_metadata) isa Quoll.CanonicalSource

        # Basisset should be reordered to Canonical SH convention
        H = ChemicalSpecies(:H)
        p_orbs = filter(b -> b.l == 1, Quoll.op_basisset(out_metadata).basis[H])
        @test [b.m for b in p_orbs] == [-1, 0, 1]
    end

    @testset "hermicity preserved through pipeline" begin
        in_operator = make_canonical_block_real_keyed_operator(; hermitian=false, value=1.0)
        out_operator = Quoll.convert_operator(
            Quoll.Operator, Quoll.DeepHBlockRealMetadata, in_operator
        )

        @test Quoll.op_hermicity(out_operator) == false
    end

    @testset "float type preserved through pipeline" begin
        in_metadata = make_canonical_block_real_metadata(; hermitian=false)
        in_operator = Quoll.build_operator(
            Quoll.KeyedOperator, in_metadata; value=Float32(1.0)
        )

        out_operator = Quoll.convert_operator(
            Quoll.Operator, Quoll.DeepHBlockRealMetadata, in_operator
        )

        out_data = Quoll.op_data(out_operator)
        first_block = first(values(Quoll.unwrap_data(out_data)))
        @test eltype(first_block) == Float32
    end

    @testset "explicit hermitian kwarg" begin
        in_operator = make_deeph_block_real_operator(; hermitian=false, value=1.0)

        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator;
            hermitian=true,
        )

        @test Quoll.op_hermicity(out_operator) == true
    end

    @testset "DeepH Op → Canonical KeyedOp, hermitian to nonhermitian" begin
        # Hermitian input: the (1, 2) block is stored, and the (2, 1) block is not
        in_operator = make_deeph_block_real_operator(; hermitian=true)
        in_data_body = Quoll.unwrap_data(Quoll.op_data(in_operator))
        in_data_body[(0, 0, 0, 1, 2)] .= [
            1  5   9  13;
            2  6  10  14;
            3  7  11  15;
            4  8  12  16;
        ]

        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator;
            hermitian=false,
        )

        @test Quoll.op_hermicity(out_operator) == false

        # The basis functions go from [s, p₁, p₋₁, p₀] to [s, p₋₁, p₀, p₁]
        ref = [
            1   9  13  5;
            3  11  15  7;
            4  12  16  8;
            2  10  14  6;
        ]
        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        @test keydata_body[(1, 2)][:, :, 1] == ref

        # The (2, 1) block is filled with the transpose of the (1, 2) block
        @test keydata_body[(2, 1)][:, :, 1] == transpose(ref)
    end

    @testset "DeepH Op → Canonical KeyedOp, hermitian to nonhermitian with images" begin
        # Hermitian input in which the (1, 2) block is stored for two images. H has an s
        # function only, so that the off-site blocks are not square
        atoms = make_test_atoms()
        H = ChemicalSpecies(:H)
        Li = ChemicalSpecies(:Li)
        basis = Base.ImmutableDict(
            H => [
                Quoll.BasisMetadata(H, 1, 0, 0, nothing),    # 1s
            ],
            Li => [
                Quoll.BasisMetadata(Li, 2, 0, 0, nothing),   # 2s
                Quoll.BasisMetadata(Li, 2, 1, 1, nothing),   # 2p_1
                Quoll.BasisMetadata(Li, 2, 1, -1, nothing),  # 2p_{-1}
                Quoll.BasisMetadata(Li, 2, 1, 0, nothing),   # 2p_0
            ],
        )
        basisset = Quoll.BasisSetMetadata(basis, species(atoms, :))

        ij2images = dictionary([
            (1, 1) => [SA[0, 0, 0]],
            (1, 2) => [SA[0, 0, 0], SA[1, 0, 0]],
            (2, 2) => [SA[0, 0, 0]],
        ])
        images = [SA[0, 0, 0], SA[1, 0, 0]]
        sparsity = Quoll.BlockRealSparsity(ij2images, images, true)

        source = Quoll.DeepHSource()
        shconv = Quoll.default_shconv(source)
        kind = Quoll.Hamiltonian(; source=:ref)
        basic = Quoll.BasicMetadataContainer(kind, source, sparsity, basisset, shconv, atoms)
        in_operator = Quoll.build_operator(Quoll.Operator, Quoll.RealMetadata(basic))

        in_data_body = Quoll.unwrap_data(Quoll.op_data(in_operator))
        in_data_body[(0, 0, 0, 1, 2)] .= [1 2 3 4]
        in_data_body[(1, 0, 0, 1, 2)] .= [5 6 7 8]

        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator;
            hermitian=false,
        )

        out_ij2images = Quoll.op_sparsity(out_operator).ij2images
        @test sort(out_ij2images[(1, 2)]) == sort([SA[0, 0, 0], SA[1, 0, 0]])
        @test sort(out_ij2images[(2, 1)]) == sort([SA[0, 0, 0], SA[-1, 0, 0]])

        # The basis functions of Li go from [s, p₁, p₋₁, p₀] to [s, p₋₁, p₀, p₁]
        ref_R0 = [1 3 4 2]
        ref_R1 = [5 7 8 6]

        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        iR0 = findfirst(==(SA[0, 0, 0]), out_ij2images[(1, 2)])
        iR1 = findfirst(==(SA[1, 0, 0]), out_ij2images[(1, 2)])
        @test keydata_body[(1, 2)][:, :, iR0] == ref_R0
        @test keydata_body[(1, 2)][:, :, iR1] == ref_R1

        # The (2, 1) block of the image -R is the transpose of the (1, 2) block of R
        iR0 = findfirst(==(SA[0, 0, 0]), out_ij2images[(2, 1)])
        imR1 = findfirst(==(SA[-1, 0, 0]), out_ij2images[(2, 1)])
        @test keydata_body[(2, 1)][:, :, iR0] == transpose(ref_R0)
        @test keydata_body[(2, 1)][:, :, imR1] == transpose(ref_R1)
    end

    @testset "FHI-aims Op → Canonical KeyedOp" begin
        # The input stores the elements (ib, jb) with ib ≤ jb column by column:
        # (1, 1), (1, 2), (2, 2), (1, 3), ...
        in_operator = make_fhiaims_csc_real_operator()
        in_data_body = Quoll.unwrap_data(Quoll.op_data(in_operator))
        in_data_body .= 1:length(in_data_body)

        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator
        )

        @test out_operator isa Quoll.KeyedOperator
        @test Quoll.op_source(out_operator) isa Quoll.CanonicalSource
        @test Quoll.op_hermicity(out_operator) == true

        # On-site block of H, with the basis functions [s, p₋₁, p₀, p₁]: both triangles are
        # filled, and p₁ changes its sign
        ref_onsite = [
             1   2   4  -7;
             2   3   5  -8;
             4   5   6  -9;
            -7  -8  -9  10;
        ]

        # Off-site block of H and Li: the columns 5 to 8 of the input
        ref_offsite = [
             11   16   22  -29;
             12   17   23  -30;
             13   18   24  -31;
            -14  -19  -25   32;
        ]

        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        @test keydata_body[(1, 1)][:, :, 1] == ref_onsite
        @test keydata_body[(1, 2)][:, :, 1] == ref_offsite
    end

    @testset "FHI-aims Op → Canonical KeyedOp, custom out_shconv" begin
        in_operator = make_fhiaims_csc_real_operator()
        in_data_body = Quoll.unwrap_data(Quoll.op_data(in_operator))
        in_data_body .= 1:length(in_data_body)

        out_shconv = Quoll.default_shconv(Quoll.DeepHSource())
        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator;
            out_shconv=out_shconv,
        )

        @test Quoll.op_shconv(out_operator) == out_shconv

        # The same blocks as in the default convention with the basis functions reordered
        # to [s, p₁, p₋₁, p₀]. An element (ib, jb) with ib ≤ jb of the input, e.g. (p₋₁, p₁),
        # can now lie in the lower triangle of the on-site block
        ref_onsite = [
             1  -7   2   4;
            -7  10  -8  -9;
             2  -8   3   5;
             4  -9   5   6;
        ]
        ref_offsite = [
             11  -29   16   22;
            -14   32  -19  -25;
             12  -30   17   23;
             13  -31   18   24;
        ]

        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        @test keydata_body[(1, 1)][:, :, 1] == ref_onsite
        @test keydata_body[(1, 2)][:, :, 1] == ref_offsite
    end

end

### roundtrip structure preservation ###

@testset "convert_data! roundtrip structure" begin

    @testset "Canonical → DeepH → Canonical preserves structure" begin
        orig = make_canonical_block_real_keyed_operator(; value=2.0)

        # Canonical → DeepH
        mid_metadata = Quoll.convert_metadata(
            Quoll.DeepHBlockRealMetadata, Quoll.op_metadata(orig)
        )
        mid = Quoll.build_operator(Quoll.Operator, mid_metadata)
        Quoll.convert_data!(mid, orig)

        # DeepH → Canonical
        final_metadata = Quoll.convert_metadata(
            Quoll.CanonicalBlockRealMetadata, Quoll.op_metadata(mid)
        )
        final = Quoll.build_operator(Quoll.KeyedOperator, final_metadata)
        Quoll.convert_data!(final, mid)

        # Structure should be preserved
        @test final isa Quoll.KeyedOperator
        @test Quoll.op_source(final) isa Quoll.CanonicalSource
        @test Quoll.op_data(final) isa Quoll.CanonicalBlockRealData
        @test Quoll.op_keydata(final) isa Quoll.CanonicalBlockRealKeyData

        # Data should survive roundtrip (nonzero)
        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(final))
        has_nonzero = any(block -> any(block .!= 0.0), values(keydata_body))
        @test has_nonzero
    end

end
