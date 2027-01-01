module TwoQubitWeylChamber

export D_PE,
    canonical_gate,
    cartan_decomposition,
    gate_concurrence,
    in_weyl_chamber,
    local_invariants,
    unitarity,
    weyl_chamber_coordinates,
    weyl_chamber_region


using LinearAlgebra


const 𝕚 = 1im

const Q_magic = [
    1  0  0  𝕚
    0  𝕚  1  0
    0  𝕚 -1  0
    1  0  0 -𝕚
]

const SxSx = ComplexF64[
    0  0  0  1
    0  0  1  0
    0  1  0  0
    1  0  0  0
]

const SySy = ComplexF64[
     0  0  0 -1
     0  0  1  0
     0  1  0  0
    -1  0  0  0
]


const SzSz = ComplexF64[
    1  0  0  0
    0 -1  0  0
    0  0 -1  0
    0  0  0  1
]


"""Calculate the local invariants g₁, g₂, g₃ for a two-qubit gate.

```julia
g₁, g₂, g₃ = local_invariants(U)
```
"""
function local_invariants(U)
    Q = Q_magic
    UB = Q' * U * Q  # "to-magic"
    detU = det(UB)
    m = transpose(UB) * UB
    g₁₂ = tr(m)^2 / 16detU
    g₁ = real(g₁₂)
    g₂ = imag(g₁₂)
    g₃ = real((tr(m)^2 - tr(m * m)) / 4detU)
    return g₁, g₂, g₃
end


"""Calculate the Weyl chamber coordinates c₁, c₂, c₃ for a two-qubit gate.

```julia
c₁, c₂, c₃ = weyl_chamber_coordinates(U)
```

calculates the Weyl chamber coordinates using the algorithm described in
[ChildsPRA2003](@citet).

On the base of the Weyl chamber, ``c₃ = 0``, the points ``(c₁, c₂, 0)`` and
``(1 - c₁, c₂, 0)`` are equivalent. The result is always the point with
``c₁ ≤ 1/2``.

# Reference

* [ChildsPRA2003](@cite) Childs *et al.*. Phys. Rev. A 68, 052311 (2003)
"""
function weyl_chamber_coordinates(U)

    @assert size(U) == (4, 4)
    detU = Complex(det(U))
    Ũ = SySy * transpose(U) * SySy
    two_S = [angle(z) / π for z in eigvals(U * Ũ / √detU)]

    # Check whether the argument of the eigenvalues are on correct branch. If
    # not, put them on correct branch: `angle` returns values in (-π,π] whereas
    # we need values on the branch (-π/2,3π/2]. This implies that those
    # arguments which are between -π and -π/2 need to be shifted by 2π. The
    # tolerance puts all arguments that are at -π/2 up to rounding errors (SWAP)
    # on the same side of the branch cut. It also guarantees n ≥ 0, below.
    two_S = [(ϕⱼ + 0.5 < 1e-10 ? ϕⱼ + 2 : ϕⱼ) for ϕⱼ ∈ two_S]

    p = sortperm(two_S, rev = true)  # Zygote can't handle a direct `sort`
    S = [two_S[p[1]] / 2, two_S[p[2]] / 2, two_S[p[3]] / 2, two_S[p[4]] / 2]
    n = Int(round(sum(S)))  # number of ϕⱼ ≤ -π/4
    @assert n ≥ 0
    if n > 0
        S = [j <= n ? ϕⱼ - 1.0 : ϕⱼ for (j, ϕⱼ) in enumerate(S)]
        S = circshift(S, -n)
    end
    c₁ = S[1] + S[2]
    c₂ = S[1] + S[3]
    c₃ = S[2] + S[3]
    if c₃ < 0
        c₁ = 1 - c₁
        c₃ = -c₃
    end
    if c₃ < 1e-12 && c₁ > 0.5  # equivalent points on the base
        c₁ = max(1 - c₁, c₂)  # c₂ ≤ c₁, despite rounding errors
    end
    return c₁, c₂, c₃

end


"""Calculate the maximum gate concurrence.

```julia
C = gate_concurrence(U)
C = gate_concurrence(c₁, c₂, c₃)
```

calculates that maximum concurrence ``C ∈ [0, 1]`` that the two two-qubit gate `U`,
respectively the gate described by the Weyl chamber coordinates `c₁`, `c₂`,
`c₃` (see [`weyl_chamber_coordinates`](@ref)) can generate.

# Reference

* [KrausPRA2001](@cite) Kraus and Cirac, Phys. Rev. A 63, 062309 (2001)
"""
function gate_concurrence(c₁, c₂, c₃)
    if (c₁ + c₂ ≥ 0.5) && (c₁ - c₂ ≤ 0.5) && (c₂ + c₃ ≤ 0.5)
        # If we're inside the perfect-entangler polyhedron in the Weyl chamber
        # the concurrence is 1 by definition. The "regular" formula gives wrong
        # results in this case.
        C = 1.0
    else
        # Outside of the polyhedron, the Formula of Eq (21) in PRA 63, 062309
        # is valid
        return max(
            abs(sin(π * (c₁ + c₃))),
            abs(sin(π * (c₂ + c₁))),
            abs(sin(π * (c₃ + c₂))),
            abs(sin(π * (c₁ - c₃))),
            abs(sin(π * (c₂ - c₁))),
            abs(sin(π * (c₃ - c₂))),
        )
    end
end

gate_concurrence(U) = gate_concurrence(weyl_chamber_coordinates(U)...)



@doc raw"""Construct the canonical gate for the given Weyl chamber coordinates.

```julia
Û = canonical_gate(c₁, c₂, c₃)
```

constructs the two qubit gate ``Û`` as

```math
Û = \exp\left[i\frac{π}{2} (c_1 σ̂_x σ̂_x + c_2 σ̂_y σ̂_y + c_3 σ̂_z σ̂_z)\right]
```

where ``σ̂_{x,y,z}`` are the Pauli matrices.
"""
function canonical_gate(c₁, c₂, c₃)
    return exp(𝕚 * π / 2 * (c₁ * SxSx + c₂ * SySy + c₃ * SzSz))
end


@doc raw"""Calculate the Cartan decomposition of a two-qubit gate.

```julia
k₁, A, k₂ = cartan_decomposition(U)
```

returns the 4×4 matrices `k₁`, `A`, and `k₂` so that

```math
Û = e^{i α} k̂_1 Â k̂_2
```

with a global phase ``α``. The matrices `k₁` and `k₂` are local gates, i.e.,
tensor products of two single-qubit gates in SU(2), and `A` is the
[`canonical_gate`](@ref) for the Weyl chamber coordinates of `U`.

# Arguments

* `U`: The two-qubit gate, as a unitary 4×4 matrix. For a logical subspace with
  population loss, find the closest unitary matrix first. An `ArgumentError` is
  thrown if `U` deviates from a unitary matrix by more than `1e-8`. For smaller
  deviations, the result is the decomposition of the closest unitary matrix.

# Global phase

The global phase is not part of the result. It can be calculated from the
product of the three matrices:

```jldoctest
julia> using LinearAlgebra

julia> U = [1 0 0 0; 0 1 0 0; 0 0 0 1; 0 0 1 0];  # CNOT

julia> k₁, A, k₂ = cartan_decomposition(U);

julia> phase_factor = tr((k₁ * A * k₂)' * U) / 4;

julia> norm(phase_factor * k₁ * A * k₂ - U) < 1e-13
true
```

The phase factor ``e^{i α}`` is one of the four values of
``(\det Û)^{1/4}``, but not necessarily the principal one.

# Method

In the magic basis, a local gate is a real orthogonal matrix with determinant 1
[ZhangPRA2003](@cite). The gate has the form ``Û_B = e^{i α} Ô_1 F̂ Ô_2``, with
the orthogonal matrices ``Ô_1``, ``Ô_2`` corresponding to ``k̂_1``, ``k̂_2``, and
the diagonal matrix ``F̂`` corresponding to ``Â``. Thus, ``Ô_2`` contains the
eigenvectors of ``m̂ = Û_B^T Û_B`` [BullockPRA2003](@cite). To obtain real
eigenvectors even if eigenvalues are degenerate or nearly degenerate (CNOT,
iSWAP, SWAP, …), the function diagonalizes the real part of ``e^{-i φ} m̂`` for a
suitable angle ``φ``.

The matrices `k₁` and `k₂` are not unique. The matrix `A` is the canonical gate
for the same point in the Weyl chamber that [`weyl_chamber_coordinates`](@ref)
returns, with ``c_1 ≤ 1/2`` for ``c_3 = 0``.
"""
function cartan_decomposition(U)
    size(U) == (4, 4) || throw(ArgumentError("U must be a 4×4 matrix"))
    V = Matrix{ComplexF64}(U)
    norm(V' * V - I) < 1e-8 || throw(ArgumentError("U must be unitary"))
    W = svd(V)
    V = W.U * W.Vt  # closest unitary matrix

    Q = Q_magic / √2
    UB = Q' * V * Q  # = O₁ Diagonal(exp(𝕚 θ)) O₂
    m = transpose(UB) * UB
    O₂ = _real_eigenbasis(m)
    θ = angle.(diag(O₂ * m * O₂')) ./ 2
    O₁ = real.(UB * O₂' * Diagonal(cis.(-θ)))
    # An orthogonal matrix with determinant -1 is a local gate times SWAP
    if det(O₁) < 0
        θ[1] += π
        O₁[:, 1] .*= -1
    end

    k₁ = Q * O₁ * Q'
    k₂ = Q * O₂ * Q'
    c = ([θ[1] + θ[2], θ[2] + θ[4], θ[1] + θ[4]] .- sum(θ) / 2) ./ π
    _move_to_weyl_chamber!(k₁, c, k₂)
    return k₁, canonical_gate(c...), k₂
end


# Find a real orthogonal matrix O with determinant 1 for which O m Oᵀ is
# diagonal, for a unitary and symmetric matrix m.
#
# The eigenvectors of Re[exp(-𝕚φ) m] are also eigenvectors of m, unless two
# different eigenvalues of exp(-𝕚φ) m have the same real part. Each of the six
# pairs of eigenvalues excludes one value of φ (modulo π). Thus, for at least
# one of seven equidistant values, the eigenvalues are as well separated as
# those of m, up to a factor sin(π/14). This also holds if eigenvalues of m are
# nearly degenerate, which a general eigensolver for m cannot handle.
function _real_eigenbasis(m)
    O = zeros(4, 4)
    smallest_error = Inf
    for φ in (0:6) .* (π / 7)
        V = eigvecs(Symmetric(real.(cis(-φ) * m)))
        D = V' * m * V
        error = norm(D - Diagonal(D))
        if error < smallest_error
            smallest_error = error
            O = Matrix(V')
        end
    end
    if det(O) < 0
        O[1, :] .*= -1
    end
    return O
end


# Move the coordinates c into the Weyl chamber (with c₁ ≤ 1/2 for c₃ = 0), and
# multiply k₁ and k₂ with local gates so that k₁ A(c) k₂ is unchanged up to a
# global phase.
function _move_to_weyl_chamber!(k₁, c, k₂; tol = 1e-12)

    σ = ([0 1; 1 0], [0 -𝕚; 𝕚 0], [1 0; 0 -1])

    # add the integer n to c[i]
    function shift!(i, n)
        c[i] += n
        if isodd(n)
            k₂ .= kron(𝕚 * σ[i], 𝕚 * σ[i]) * k₂
        end
    end

    function conjugate!(V)
        k₁ .= k₁ * V
        k₂ .= V' * k₂
    end

    # reverse the signs of c[i] and c[j]
    function flip!(i, j)
        conjugate!(kron(𝕚 * σ[6-i-j], I(2)))
        c[i], c[j] = -c[i], -c[j]
    end

    function sort_descending!()
        for (i, j) in ((1, 2), (2, 3), (1, 2))
            if c[i] < c[j]
                R = (I + 𝕚 * σ[6-i-j]) / √2
                conjugate!(kron(R, R))
                c[i], c[j] = c[j], c[i]
            end
        end
    end

    for i = 1:3
        shift!(i, -floor(Int, c[i] + tol))
    end
    sort_descending!()
    if c[1] + c[2] > 1 + tol
        flip!(1, 2)
        shift!(1, 1)
        shift!(2, 1)
        sort_descending!()
    end
    if c[3] < tol && c[1] > 0.5 + tol
        flip!(1, 3)
        shift!(1, 1)
        sort_descending!()
    end
    return nothing

end


"""Identify which region of the Weyl chamber a given gate is located in.

```julia
region = weyl_chamber_region(U; tol=1e-12)
region = weyl_chamber_region(c₁, c₂, c₃; tol=1e-12)
```

identifies which region of the Weyl chamber the given two-qubit gate `U`,
respectively the gate identified by the Weyl chamber coordinates `c₁`, `c₂`,
`c₃` (see [`weyl_chamber_coordinates`](@ref)) is in, as a string. Possible
outputs are:

* `"PE"`: gate is in the polyhedron of perfect entanglers.
* `"W0"`: gate is between the identity and the perfect entanglers.
* `"W0*"`: gate is between CPHASE(2π) and the perfect entanglers.
* `"W1"`: gate is between SWAP and the perfect entanglers.

For invalid Weyl chamber coordinates, an empty string is returned.

All conditions have a tolerance `tol` for numerical errors in the coordinates.
Points on the surface of the Weyl chamber are inside the Weyl chamber, and
points on the surface of the polyhedron of perfect entanglers are perfect
entanglers. The default value accounts for rounding errors. Use a larger value
for a gate with a lower accuracy, e.g., from a numerical simulation.
"""
function weyl_chamber_region(c₁, c₂, c₃; tol = 1e-12)
    in_weyl_chamber = (-tol ≤ c₃ ≤ c₂ + tol) && (c₂ ≤ min(c₁, 1 - c₁) + tol)
    if in_weyl_chamber
        if (c₁ + c₂ ≥ 0.5 - tol) && (c₁ - c₂ ≤ 0.5 + tol) && (c₂ + c₃ ≤ 0.5 + tol)
            return "PE"
        elseif (c₁ + c₂) < 0.5
            return "W0"
        elseif (c₁ - c₂) > 0.5
            return "W0*"
        elseif (c₂ + c₃) > 0.5
            return "W1"
        else
            throw(ErrorException("Internal Error: ($c₁, $c₂, $c₃) not handled"))
        end
    else
        return ""
    end
end

function weyl_chamber_region(U; tol = 1e-12)
    return weyl_chamber_region(weyl_chamber_coordinates(U)...; tol)
end


"""Check whether a given gate is in (a specific region of) the Weyl chamber.

```
in_weyl_chamber(c₁, c₂, c₃; tol=1e-12)
```

checks whether `c₁`, `c₂`, `c₃` are valid Weyl chamber coordinates.

```
in_weyl_chamber(U; region="PE", tol=1e-12)
in_weyl_chamber(c₁, c₂, c₃; region="PE", tol=1e-12)
```

checks whether the two-qubit gate `U`, respectively the gate described by the
Weyl chamber coordinates `c₁`, `c₂`, `c₃` (see
[`weyl_chamber_coordinates`](@ref)) is a perfect entangler. The `region` can be
any other of the regions returned by [`weyl_chamber_region`](@ref), which also
describes the tolerance `tol`.
"""
function in_weyl_chamber(c₁, c₂, c₃; region = "W", tol = 1e-12)
    regions = ["W", "PE", "W0", "W0*", "W1"]
    if region ∉ regions
        throw(ArgumentError("Invalid region $(repr(region)), must be one of $regions"))
    end
    found_region = weyl_chamber_region(c₁, c₂, c₃; tol)
    if region == "W"
        return found_region ≠ ""
    else
        return found_region == region
    end
end


function in_weyl_chamber(U; region, tol = 1e-12)
    return in_weyl_chamber(weyl_chamber_coordinates(U)...; region, tol)
end


@doc raw"""Unitarity of a matrix.

```
pop_loss = 1 - unitarity(U)
```

measures the loss of population from the subspace described by
`U`. E.g., for a two-qubit gate, `U` is a 4×4 matrix. The `unitarity` is
defined as ``\Re[\tr(Û^†Û) / N]`` where ``N`` is the dimension of ``Û``.
"""
function unitarity(U)
    N = size(U)[1]
    return real(tr(U' * U) / N)
end


@doc raw"""Perfect-entanglers distance measure.

```julia
D = D_PE(U; unitarity_weight=0.0, absolute_square=false)
```

For a given two-qubit gate ``Û``, this is defined via the
[`local_invariants`](@ref) ``g_1``, ``g_2``, ``g_3`` as

```math
D = g_3 \sqrt{g_1^2 + g_2^2} - g_1
```

This describes the geometric distance of the quantum gate from the polyhedron
of perfect entanglers in the Weyl chamber.

This equation is only meaningful under the assumption that ``Û`` is unitary. If
the two-qubit level are a logical subspace embedded in a larger physical
Hilbert space, loss of population from the logical subspace may lead to a
non-unitary ``Û``. In this case, the [`unitarity`](@ref) measure can be added
to the functional by giving a `unitary_weight` ∈ [0, 1) that specifies the
relative proportion of the ``D`` term and the unitarity term.

By specifying `absolute_square=true`, the functional is modified as ``D →
|D|²``, optimizing specifically for the *boundary* of the perfect entanglers
polyhedron. This accounts for the fact that ``D`` can take negative values
inside the polyhedron, as well as the `W1` region of the Weyl chamber (the one
adjacent to SWAP). This may be especially useful in a system with population
loss (`unitarity_weight` > 0), as it avoids situations where the optimization
goes deeper into the perfect entanglers while *increasing* population loss.

!!! warning

    The functional does not check which region of the Weyl chamber the quantum
    gate is in. When using this for an optimization where the guess leads to a
    point in the `W1` region of the Weyl chamber (close to SWAP), the sign of
    the functional must be flipped, or else it will optimize for SWAP.
    Alternatively, use `absolute_square=true`.

!!! tip

    The functional can be converted into the correct form for an optimization
    that uses one trajectory for each logical basis state by using
    `QuantumControl.Functionals.gate_functional`.
"""
function D_PE(U; unitarity_weight = 0.0, absolute_square = false)
    w::Float64 = clamp(1.0 - unitarity_weight, 0.0001, 1.0)
    N = 4
    @assert size(U) == (N, N)
    g₁, g₂, g₃ = local_invariants(U)
    if absolute_square
        D = abs2(g₃ * sqrt(g₁^2 + g₂^2) - g₁)
    else
        D = g₃ * sqrt(g₁^2 + g₂^2) - g₁
    end
    pop_loss = 1 - unitarity(U)
    return w * D + (1 - w) * pop_loss
end

end
