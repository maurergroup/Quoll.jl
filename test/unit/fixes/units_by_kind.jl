# Only a kind named Hamiltonian is converted to eV.
#
# The FHI-aims reader multiplies by the Hartree constant when the kind is `:Hamiltonian`
# (`load_data` in src/operators/fhiaims.jl). Another kind with the dimension of an energy,
# added the way Quoll adds kinds (a file name per kind), is returned in Hartree.
#
# This is left as it is for now: FHI-aims writes overlap matrices and Hamiltonians only,
# so no other kind is read from its files today. The `@test_broken` below marks the place
# for the day a kind is added.

const Fock = Quoll.OperatorKind{:Fock}
const FockRef = Tuple{Val{:Fock},Pair{Val{:source},Val{:ref}}}
Quoll.get_avail_filename(::Type{<:M_FHI}, ::FockRef, ::Val{:hdf5}) = "rs_fock.h5"
Quoll.get_avail_filename(::Type{<:M_FHI}, ::FockRef, ::Val{:plain}) = "rs_fock.out"

@testset "unit conversion by kind" begin
    mktempdir() do dir
        # The two files hold the same numbers.
        write_fhiaims_dir(dir, SHELLS; files=("rs_hamiltonian.out", "rs_fock.out"))
        data(kind) = Quoll.unwrap_data(
            Quoll.op_data(load_operator(Quoll.Operator, M_FHI, dir, kind))
        )
        hamiltonian = data(Quoll.Hamiltonian(; source=:ref))
        fock = data(Fock(; source=:ref))

        @test hamiltonian == fock * Quoll.HARTREE_CODATA_2002
        @test_broken fock == hamiltonian
    end
end
