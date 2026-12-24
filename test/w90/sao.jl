@testitem "atomic overlaps" begin
    S = stack([A' * A for A in (randn(ComplexF64, 5, 3) for _ in 1:2)])
    file = tempname()
    write_sao(file, S; header = "test")
    @test read_sao(file) == (; S, header = "test")
    @test_throws DimensionMismatch write_sao(IOBuffer(), S[:, 1:2, :])
    @test_throws ArgumentError read_sao(IOBuffer("test\n2 1 2\n1 1 1 1 0\n"))
    S[1, 2, 1] += im
    @test_throws ArgumentError write_sao(IOBuffer(), S)
end

@testitem "atomic overlaps of an IBZ run" begin
    using LazyArtifacts, LinearAlgebra
    # InP: 23 projectors at the 29 irreducible kpoints of the 8 x 8 x 8 mesh
    sao = read_sao(artifact"InP/InP.isao")
    S = sao.S
    @test size(S) == (23, 23, 29)
    @test startswith(sao.header, "Created on")
    # a Gram matrix at every kpoint: Hermitian and positive definite
    @test all(S[:, :, ik] ≈ S[:, :, ik]' for ik in axes(S, 3))
    @test all(eigmin(Hermitian(S[:, :, ik])) > 0 for ik in axes(S, 3))
    # the projectors are not orthonormal: neighbouring atoms overlap
    @test maximum(abs, S[:, :, 1] - I) > 0.5

    tmpfile = tempname(; cleanup = true)
    write_sao(tmpfile, S; header = sao.header)
    @test read_sao(tmpfile).S ≈ S
end
