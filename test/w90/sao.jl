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
