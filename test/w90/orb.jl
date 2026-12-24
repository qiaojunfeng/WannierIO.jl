@testitem "read/write orb" begin
    using LazyArtifacts, LinearAlgebra

    # InP, external pseudo-atomic orbitals (In 5s 4d 5p 5d, P 3s 3p 3d), no spin
    orb = read_orb(artifact"InP/InP.orb")
    @test !orb.spinors
    @test length(orb.orbitals) == 23
    @test [o.species for o in orb.orbitals] == [fill("In", 14); fill("P", 9)]
    # one radial key per shell of an atom, in the order of the projector files
    @test [o.radial for o in orb.orbitals] == [1; fill(2, 5); fill(3, 3); fill(4, 5); 1; fill(2, 3); fill(3, 5)]
    @test [o.l for o in orb.orbitals[[1, 2, 7, 10, 15, 16, 19]]] == [0, 2, 1, 2, 0, 1, 2]
    o = orb.orbitals[3]
    @test o.atom == 1 && o.species == "In" && o.radial == 2 && o.l == 2 && o.label == "m= 2"
    @test o.center ≈ [0, 0, 0]
    # dxz of the ylmr2 harmonics with the i^l factor, in the w90 basis: -dxz
    @test o.coefficients == reshape(ComplexF64[0, -1, 0, 0, 0], 5, 1)
    @test orb.orbitals[23].center ≈ [0.75, 0.75, -0.25]
    @test any(startswith("Atomic projectors"), orb.header)

    # GaAs, spin-orbit |l j m_j> projectors of the UPF
    orb = read_orb(artifact"GaAs_soc/atom_proj/GaAs.orb")
    @test orb.spinors
    @test length(orb.orbitals) == 16
    @test [o.species for o in orb.orbitals] == [fill("Ga", 8); fill("As", 8)]
    # the p shell: the j = 3/2 quartet, then the j = 1/2 doublet, each its own radial function
    @test orb.orbitals[3].label == "j=1.5 m_j=-1.5" && orb.orbitals[3].radial == 4
    o = orb.orbitals[7]
    @test o.l == 1 && o.radial == 5 && o.label == "j=0.5 m_j=-0.5" && size(o.coefficients) == (3, 2)
    @test norm(o.coefficients) ≈ 1
    # every projector is normalized and those of one site are orthonormal
    C = [vec(o.coefficients) for o in orb.orbitals[1:8] if o.l == 1]
    @test [dot(a, b) for a in C, b in C] ≈ I

    for file in (artifact"InP/InP.orb", artifact"GaAs_soc/atom_proj/GaAs.orb")
        original = read_orb(file)
        tmpfile = tempname(; cleanup = true)
        write_orb(tmpfile, original)
        @test read_orb(tmpfile) == original
    end
end
