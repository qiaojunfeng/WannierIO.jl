export read_sao, write_sao

function _check_sao(S)
    size(S, 1) == size(S, 2) || throw(DimensionMismatch("expected square atomic overlaps"))
    for (k, M) in enumerate(eachslice(S; dims = 3))
        all(isfinite, M) && isapprox(M, M') ||
            throw(ArgumentError("invalid atomic overlap at kpoint $k"))
    end
end

"""
    read_sao(file)

Read raw atomic orbital overlaps from a text `.sao` or `.isao` file or IO.
Return `(; S, header)` with `S[i, j, k] = ⟨φᵢₖ|Ŝ|φⱼₖ⟩` in the projector
order of the companion raw `.amn` or `.iamn`.
"""
function read_sao(io::IO)
    header = strip(readline(io))
    n, nk, m = parse.(Int, split(readline(io)))
    n == m && n > 0 && nk > 0 || throw(DimensionMismatch("invalid sao dimensions"))
    S = fill(complex(NaN, NaN), n, n, nk)
    for line in eachline(io)
        fields = split(line)
        i, j, k = parse.(Int, fields[1:3])
        isnan(S[i, j, k]) || throw(ArgumentError("duplicate sao entry ($i, $j, $k)"))
        S[i, j, k] = complex(parse(Float64, fields[4]), parse(Float64, fields[5]))
    end
    _check_sao(S)
    return (; S, header)
end
read_sao(file::AbstractString) = open(read_sao, file)

"""
    write_sao(file, S; header = default_header())

Write a Hermitian `n_projectors × n_projectors × n_kpoints` array to a text
file or IO in the full, indexed format of [`read_sao`](@ref).
"""
function write_sao(io::IO, S::AbstractArray{<:Number, 3}; header = default_header())
    _check_sao(S)
    n, _, nk = size(S)
    println(io, header)
    println(io, "$n $nk $n")
    for k in 1:nk, j in 1:n, i in 1:n
        a = S[i, j, k]
        @printf(io, "%10d%10d%10d %25.16e %25.16e\n", i, j, k, real(a), imag(a))
    end
    return nothing
end
function write_sao(file::AbstractString, S; kwargs...)
    open(io -> write_sao(io, S; kwargs...), file, "w")
end
