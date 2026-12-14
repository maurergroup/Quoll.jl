#! format: off
using Quoll
using StaticArrays
using Dictionaries
using AtomsBase
using Unitful

using Test
using Main.TestFixtures

@testset "zero_out_data!" begin

    # CSC sparsity that lacks two of the elements (ib, jb) with ib ≤ jb:
    # (2, 4), which is (p₋₁, p₁) in the on-site block of H, and
    # (2, 8), which is (p₋₁ of H, p₁ of Li) in the off-site block
    sparsity = make_test_csc_sparsity(; keep=(ib, jb) -> (ib, jb) ∉ [(2, 4), (2, 8)])
    in_metadata = make_fhiaims_csc_real_metadata(; sparsity=sparsity)

    @testset "Canonical KeyedOp, CSCRealSparsity" begin
        out_operator = make_canonical_block_real_keyed_operator(; hermitian=true, value=1.0)

        Quoll.zero_out_data!(out_operator, in_metadata)

        # Basis functions [s, p₋₁, p₀, p₁]: in the on-site block the element is zeroed out
        # together with its mirror
        ref_onsite = [
            1  1  1  1;
            1  1  1  0;
            1  1  1  1;
            1  0  1  1;
        ]
        ref_offsite = [
            1  1  1  1;
            1  1  1  0;
            1  1  1  1;
            1  1  1  1;
        ]

        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        @test keydata_body[(1, 1)][:, :, 1] == ref_onsite
        @test keydata_body[(1, 2)][:, :, 1] == ref_offsite

        # The on-site block of Li is part of the sparsity as a whole
        @test all(keydata_body[(2, 2)] .== 1.0)
    end

    @testset "Canonical KeyedOp with a different shconv, CSCRealSparsity" begin
        # Canonical operator that keeps the spherical harmonics convention of DeepH
        in_operator = make_deeph_block_real_operator(; hermitian=true, value=1.0)
        out_operator = Quoll.convert_operator(
            Quoll.KeyedOperator, Quoll.CanonicalBlockRealMetadata, in_operator;
            out_shconv=Quoll.op_shconv(in_operator),
        )

        Quoll.zero_out_data!(out_operator, in_metadata)

        # Basis functions [s, p₁, p₋₁, p₀]: the element (p₋₁, p₁) of the sparsity is now
        # in the lower triangle of the on-site block
        ref_onsite = [
            1  1  1  1;
            1  1  0  1;
            1  0  1  1;
            1  1  1  1;
        ]
        ref_offsite = [
            1  1  1  1;
            1  1  1  1;
            1  0  1  1;
            1  1  1  1;
        ]

        keydata_body = Quoll.unwrap_data(Quoll.op_keydata(out_operator))
        @test keydata_body[(1, 1)][:, :, 1] == ref_onsite
        @test keydata_body[(1, 2)][:, :, 1] == ref_offsite
        @test all(keydata_body[(2, 2)] .== 1.0)
    end

    @testset "Incompatible operator and metadata" begin
        # Only hermitian-to-hermitian zeroing out is implemented for a CSC sparsity
        out_operator = make_canonical_block_real_keyed_operator(; hermitian=false, value=1.0)
        @test_throws ErrorException Quoll.zero_out_data!(out_operator, in_metadata)
    end

end
