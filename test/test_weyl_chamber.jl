using Test
using LinearAlgebra
using QuantumControl: QuantumControl, Trajectory
using QuantumControl.Functionals
using QuantumControlTestUtils.RandomObjects: random_matrix, random_state_vector
using FiniteDifferences
using Zygote

QuantumControl.set_default_ad_framework(Zygote)

using TwoQubitWeylChamber

⊗ = kron
const 𝕚 = 1im

function ket(i::Int64; N)
    Ψ = zeros(ComplexF64, N)
    Ψ[i+1] = 1
    return Ψ
end

function ket(i::Int64; N)
    Ψ = zeros(ComplexF64, N)
    Ψ[i+1] = 1
    return Ψ
end

function ket(indices::Int64...; N)
    Ψ = ket(indices[1]; N = N)
    for i in indices[2:end]
        Ψ = Ψ ⊗ ket(i; N = N)
    end
    return Ψ
end

function ket(label::AbstractString; N)
    indices = [parse(Int64, digit) for digit in label]
    return ket(indices...; N = N)
end

const CNOT = [
    1  0  0  0
    0  1  0  0
    0  0  0  1
    0  0  1  0
]

const CPHASE8 = [
    1  0  0  0
    0  1  0  0
    0  0  1  0
    0  0  0  exp(𝕚 * π / 8)
]

const sqrt_SWAP = [
    1      0        0      0
    0   1/2-𝕚/2  1/2+𝕚/2   0
    0   1/2+𝕚/2  1/2-𝕚/2   0
    0      0        0      1
]

const SWAP = sqrt_SWAP^2

# Tensor product of two random single-qubit gates, with a random global phase
function random_local_gate()
    random_unitary(N) = exp(𝕚 * 10 * random_matrix(N; hermitian = true))
    return random_unitary(2) ⊗ random_unitary(2)
end

@testset "find-gate" begin

    # This was originally going to test a find_gate routine, but that routine
    # turned out to be a very intuitive one-liner, so it was better not to
    # define it. Still, it's a good idea to test out the pattern of obtaining
    # transformed basis states and reconstructing the gate from the transformed
    # basis states.
    #
    # In particular, getting the transformed basis states is actually a little
    # bit un-intuitive: it is a matrix-vector product with the transpose gate!

    N = 10
    basis = [ket("00"; N), ket("01"; N), ket("10"; N), ket("11"; N)]

    #! format: off
    U = [
        #  00 01 10 11 :j
        1  0  0  0  # i: 00
        0  0  𝕚  0  # i: 01   # =  𝕚 |01⟩⟨10|  # U_01_10 = ⟨01|U|10⟩
        0 -𝕚  0  0  # i: 10   # = -𝕚 |10⟩⟨01|
        0  0  0  1  # i: 11
        # columns are image vectors
    ]
    #! format: on
    @test norm(U * U' - I) < 1e-15
    U_basis = [ket("00"; N), -𝕚 * ket("10"; N), 𝕚 * ket("01"; N), ket("11"; N)]
    U_basis2 = transpose(U) * basis
    @test maximum(norm.(U_basis - U_basis2)) < 1e-15
    gate = [basis[i] ⋅ U_basis[j] for i = 1:4, j = 1:4]
    @test norm(gate - U) < 1e-14

    U = exp(1im * random_matrix(4; hermitian = true))
    U_basis = transpose(U) * basis
    gate = [basis[i] ⋅ U_basis[j] for i = 1:4, j = 1:4]
    @test norm(gate - U) < 1e-14

end

@testset "Local Invariants" begin

    g1, g2, g3 = local_invariants(CNOT)
    @test g1 ≈ 0 atol = 1e-15
    @test g2 ≈ 0 atol = 1e-15
    @test g3 ≈ 1 atol = 1e-15

    g1, g2, g3 = local_invariants(CPHASE8)
    @test g1 ≈ cos(0.5 * π / 8)^2 atol = 1e-15
    @test g2 ≈ 0 atol = 1e-15
    @test g3 ≈ (1 + 2 * g1) atol = 1e-15

    g1, g2, g3 = local_invariants(sqrt_SWAP)
    @test g1 ≈ 0 atol = 1e-15
    @test g2 ≈ (1 / 4) atol = 1e-15
    @test g3 ≈ 0 atol = 1e-15

    g1, g2, g3 = local_invariants(sqrt_SWAP')
    @test g1 ≈ 0 atol = 1e-15
    @test g2 ≈ (-1 / 4) atol = 1e-15
    @test g3 ≈ 0 atol = 1e-15

    g1, g2, g3 = local_invariants(SWAP)
    @test g1 ≈ -1 atol = 1e-15
    @test g2 ≈ 0 atol = 1e-15
    @test g3 ≈ -3 atol = 1e-15

end


@testset "Weyl Chamber Coordinates" begin

    c1, c2, c3 = weyl_chamber_coordinates(CNOT)
    @test c1 ≈ 0.5 atol = 1e-15
    @test c2 ≈ 0 atol = 1e-15
    @test c3 ≈ 0 atol = 1e-15
    Uc = canonical_gate(c1, c2, c3)
    @test norm(collect(weyl_chamber_coordinates(Uc)) - [c1, c2, c3]) < 1e-14

    c1, c2, c3 = weyl_chamber_coordinates(CPHASE8)
    @test c1 ≈ (1 / 16) atol = 1e-15  #  = γ / 2   for   γ = π/8
    @test c2 ≈ 0 atol = 1e-15
    @test c3 ≈ 0 atol = 1e-15
    Uc = canonical_gate(c1, c2, c3)
    @test norm(collect(weyl_chamber_coordinates(Uc)) - [c1, c2, c3]) < 1e-14

    c1, c2, c3 = weyl_chamber_coordinates(sqrt_SWAP)
    @test c1 ≈ (1 / 4) atol = 1e-15
    @test c2 ≈ (1 / 4) atol = 1e-15
    @test c3 ≈ (1 / 4) atol = 1e-15
    Uc = canonical_gate(c1, c2, c3)
    @test norm(collect(weyl_chamber_coordinates(Uc)) - [c1, c2, c3]) < 1e-14

    c1, c2, c3 = weyl_chamber_coordinates(sqrt_SWAP')
    @test c1 ≈ (3 / 4) atol = 1e-15
    @test c2 ≈ (1 / 4) atol = 1e-15
    @test c3 ≈ (1 / 4) atol = 1e-15
    Uc = canonical_gate(c1, c2, c3)
    @test norm(collect(weyl_chamber_coordinates(Uc)) - [c1, c2, c3]) < 1e-14

    c1, c2, c3 = weyl_chamber_coordinates(SWAP)
    @test c1 ≈ (1 / 2) atol = 1e-15
    @test c2 ≈ (1 / 2) atol = 1e-15
    @test c3 ≈ (1 / 2) atol = 1e-15
    Uc = canonical_gate(c1, c2, c3)
    @test norm(collect(weyl_chamber_coordinates(Uc)) - [c1, c2, c3]) < 1e-14

end


@testset "Unique Weyl Chamber Coordinates" begin

    # The result must not depend on the local factors
    for (c, expected) in [
        (0.0, 0.0, 0.0) => (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0) => (0.0, 0.0, 0.0),
        (0.3, 0.2, 0.0) => (0.3, 0.2, 0.0),
        (0.7, 0.2, 0.0) => (0.3, 0.2, 0.0),
        (0.75, 0.25, 0.0) => (0.25, 0.25, 0.0),
        (0.5, 0.0, 0.0) => (0.5, 0.0, 0.0),
        (0.5, 0.5, 0.0) => (0.5, 0.5, 0.0),
        # only the points with c₃ = 0 have an equivalent mirror image
        (0.7, 0.2, 0.1) => (0.7, 0.2, 0.1),
        (0.7, 0.2, 1e-9) => (0.7, 0.2, 1e-9),
        (0.75, 0.25, 0.25) => (0.75, 0.25, 0.25),
    ]
        for _ = 1:50
            U = random_local_gate() * canonical_gate(c...) * random_local_gate()
            @test norm(weyl_chamber_coordinates(U) .- expected) < 1e-13
        end
    end

    # CPHASE(γ) and CPHASE(2π-γ) are equivalent
    for γ in range(0, 2π; length = 20)
        c = weyl_chamber_coordinates(Diagonal([1, 1, 1, cis(γ)]))
        @test norm(c .- (min(γ, 2π - γ) / 2π, 0, 0)) < 1e-13
    end

end


@testset "Weyl Chamber Coordinates of SWAP" begin
    # All four eigenvalues are at the branch cut
    for _ = 1:100
        U = random_local_gate() * SWAP * random_local_gate()
        @test norm(weyl_chamber_coordinates(U) .- (0.5, 0.5, 0.5)) < 1e-13
    end
end


@testset "Gate Concurrence" begin
    @test gate_concurrence(CNOT) ≈ 1.0
    @test gate_concurrence(sqrt_SWAP) ≈ 1.0
    @test gate_concurrence(sqrt_SWAP') ≈ 1.0
    @test gate_concurrence(CPHASE8) ≈ abs(sin(0.5 * π / 8))
    @test gate_concurrence(SWAP) ≈ 0.0 atol = 1e-15

    @test gate_concurrence(0.2, 0.1, 0.1) < 1.0
    @test gate_concurrence(0.8, 0.1, 0.1) < 1.0
    @test gate_concurrence(0.5, 0.4, 0.1) ≈ 1.0
    @test gate_concurrence(0.5, 0.4, 0.2) < 1.0

end


@testset "PE Evaluation" begin

    @test D_PE(CNOT) ≈ 0.0
    @test D_PE(SWAP) ≈ -2.0
    @test D_PE(SWAP; absolute_square = true) ≈ 4.0
    @test D_PE(I(4)) ≈ 2.0
    @test D_PE(I(4); absolute_square = true) ≈ 4.0

end


@testset "Weyl Chamber Region" begin

    @test in_weyl_chamber(CNOT; region = "W")
    @test in_weyl_chamber(CNOT; region = "PE")
    @test weyl_chamber_region(CNOT) == "PE"
    @test !in_weyl_chamber(CNOT; region = "W0")
    @test !in_weyl_chamber(CNOT; region = "W0*")
    @test !in_weyl_chamber(CNOT; region = "W1")

    @test in_weyl_chamber(I(4); region = "W0")

    @test in_weyl_chamber(SWAP; region = "W1")
    @test weyl_chamber_region(SWAP) == "W1"

    @test in_weyl_chamber(CPHASE8; region = "W0")

    @test in_weyl_chamber(0.2, 0.1, 0.1)
    @test in_weyl_chamber(0.2, 0.1, 0.1; region = "W0")
    @test !in_weyl_chamber(0.2, 0.1, 0.1; region = "W1")

    @test in_weyl_chamber(0.8, 0.1, 0.1; region = "W0*")

    @test in_weyl_chamber(0.5, 0.4, 0.4; region = "W1")

    @test !in_weyl_chamber(1.1, 0.0, 0.0)
    @test !in_weyl_chamber(0.0, 0.6, 0.0)
    @test !in_weyl_chamber(0.0, 0.0, 0.6)
    @test !in_weyl_chamber(-0.1, 0.0, 0.0)
    @test !in_weyl_chamber(0.0, -0.1, 0.0)
    @test !in_weyl_chamber(0.0, 0.0, -0.1)
    @test !in_weyl_chamber(1.0, 0.1, 0.0)
    @test !in_weyl_chamber(0.6, 0.45, 0.0)
    @test !in_weyl_chamber(0.5, 0.0, 0.1)

    @test weyl_chamber_region(0.0, 0.0, -0.1) == ""

end


@testset "Weyl Chamber Region on a surface" begin

    # Rounding errors must not put these points outside of the Weyl chamber, or
    # in the wrong region
    for ((c₁, c₂, c₃), region) in [
        # surface of the Weyl chamber
        (0.0, 0.0, 0.0) => "W0",
        (0.1, 0.0, 0.0) => "W0",
        (0.2, 0.1, 0.1) => "W0",
        (0.2, 0.2, 0.1) => "W0",
        (0.9, 0.1, 0.05) => "W0*",
        (0.8, 0.1, 0.1) => "W0*",
        (0.4, 0.4, 0.2) => "W1",
        (0.6, 0.4, 0.3) => "W1",
        (0.5, 0.5, 0.5) => "W1",
        # surface of the perfect entanglers
        (0.5, 0.0, 0.0) => "PE",
        (0.5, 0.5, 0.0) => "PE",
        (0.25, 0.25, 0.0) => "PE",
        (0.25, 0.25, 0.25) => "PE",
        (0.75, 0.25, 0.25) => "PE",
        (0.3, 0.2, 0.1) => "PE",
        (0.7, 0.2, 0.1) => "PE",
        (0.5, 0.3, 0.2) => "PE",
    ]
        @test weyl_chamber_region(c₁, c₂, c₃) == region
        for _ = 1:50
            U = random_local_gate() * canonical_gate(c₁, c₂, c₃) * random_local_gate()
            @test weyl_chamber_region(U) == region
            @test in_weyl_chamber(U; region = "W")
        end
    end

    # The tolerance is only for rounding errors
    δ = 1e-10
    @test weyl_chamber_region(0.2, 0.1, -δ) == ""
    @test weyl_chamber_region(0.2, 0.1, 0.1 + δ) == ""
    @test weyl_chamber_region(0.2, 0.2 + δ, 0.1) == ""
    @test weyl_chamber_region(0.8, 0.2 + δ, 0.1) == ""
    @test weyl_chamber_region(-δ, 0.0, 0.0) == ""
    @test weyl_chamber_region(1 + δ, 0.0, 0.0) == ""
    @test weyl_chamber_region(0.3 - δ, 0.2, 0.1) == "W0"
    @test weyl_chamber_region(0.7 + δ, 0.2, 0.1) == "W0*"
    @test weyl_chamber_region(0.5, 0.3, 0.2 + δ) == "W1"
    @test weyl_chamber_region(NaN, NaN, NaN) == ""

end


@testset "Weyl Chamber Region with a custom tolerance" begin

    # outside of the Weyl chamber by 1e-9
    c = (0.2, 0.1, 0.1 + 1e-9)
    @test weyl_chamber_region(c...) == ""
    @test weyl_chamber_region(c...; tol = 1e-8) == "W0"
    @test !in_weyl_chamber(c...)
    @test in_weyl_chamber(c...; tol = 1e-8)

    # exact comparison
    @test weyl_chamber_region(0.9, 0.1, 0.05; tol = 0) == ""  # 1 - 0.9 < 0.1
    @test weyl_chamber_region(0.75, 0.25, 0.25; tol = 0) == "PE"

    # slightly less than a perfect entangler
    for _ = 1:50
        U = random_local_gate() * canonical_gate(0.5 - 1e-9, 0, 0) * random_local_gate()
        @test weyl_chamber_region(U) == "W0"
        @test weyl_chamber_region(U; tol = 1e-8) == "PE"
        @test !in_weyl_chamber(U; region = "PE")
        @test in_weyl_chamber(U; region = "PE", tol = 1e-8)
    end

end


@testset "PE chi states" begin

    Ψ1 = random_state_vector(4)
    Ψ2 = random_state_vector(4)
    Ψ3 = random_state_vector(4)
    Ψ4 = random_state_vector(4)

    trajectories = [
        Trajectory(ket(lbl; N = 2), random_matrix(4; hermitian = true, complex = false)) for lbl in ("00", "01", "10", "11")
    ]

    J_T = gate_functional(D_PE; unitarity_weight = 0.0)
    chi_pe = make_chi(J_T, trajectories)
    Ψ = [Ψ1, Ψ2, Ψ3, Ψ4]
    χ_zygote = chi_pe(Ψ, trajectories)

    gate_chi_pe = make_gate_chi(D_PE, trajectories; unitarity_weight = 0.0)
    χ_gate_zygote = gate_chi_pe(Ψ, trajectories)

    gate_chi_pe_fd = make_gate_chi(
        D_PE,
        trajectories;
        automatic = FiniteDifferences,
        unitarity_weight = 0.0
    )
    χ_gate_fd = gate_chi_pe_fd(Ψ, trajectories)

    vec_angle(v⃗, w⃗) = acos((v⃗ ⋅ w⃗) / (norm(v⃗) * norm(w⃗)))

    # Does Zygote gate gradient and FD gate gradient match?
    @test norm(χ_gate_zygote[1] - χ_gate_fd[1]) < 1e-8
    @test norm(χ_gate_zygote[2] - χ_gate_fd[2]) < 1e-8
    @test norm(χ_gate_zygote[3] - χ_gate_fd[3]) < 1e-8
    @test norm(χ_gate_zygote[4] - χ_gate_fd[4]) < 1e-8

    # Does the Zygote gate gradient and Zygote full gradient match?
    @test norm(χ_gate_zygote[1] - χ_zygote[1]) < 1e-8
    @test norm(χ_gate_zygote[2] - χ_zygote[2]) < 1e-8
    @test norm(χ_gate_zygote[3] - χ_zygote[3]) < 1e-8
    @test norm(χ_gate_zygote[4] - χ_zygote[4]) < 1e-8

    # Does the Zygote full gradient and the FD gate gradient match?
    @test norm(χ_zygote[1] - χ_gate_fd[1]) < 1e-8
    @test norm(χ_zygote[2] - χ_gate_fd[2]) < 1e-8
    @test norm(χ_zygote[3] - χ_gate_fd[3]) < 1e-8
    @test norm(χ_zygote[4] - χ_gate_fd[4]) < 1e-8

end


@testset "Concurrence-chi ($region)" for region in ("W0", "W0*", "W1")

    # Note: the χ states are known to fail for the PE region (but they'd be
    # zero anyway)

    J_T_val = 0.0
    local J_T_U
    local J_T
    local Ψ

    basis = [ket(lbl; N = 2) for lbl in ("00", "01", "10", "11")]
    H = random_matrix(4; hermitian = true, complex = false)

    trajectories = [Trajectory(Ψ, H) for Ψ in basis]

    c1, c2, c3 = rand(3) .* [1, 0.5, 0.5]
    while !in_weyl_chamber(c1, c2, c3; region)
        c1, c2, c3 = rand(3) .* [1, 0.5, 0.5]
    end

    U = canonical_gate(c1, c2, c3)
    Ψ = U' * basis

    J_T_U = U -> 1 - gate_concurrence(U)
    J_T = gate_functional(J_T_U)

    gate_chi_pe = make_gate_chi(J_T_U, trajectories)
    χ_gate_zygote = gate_chi_pe(Ψ, trajectories)

    gate_chi_pe_fd = make_gate_chi(J_T_U, trajectories; automatic = FiniteDifferences)
    χ_gate_fd = gate_chi_pe_fd(Ψ, trajectories)

    # Does Zygote gate gradient and FD gate gradient match?
    @test norm(χ_gate_zygote[1] - χ_gate_fd[1]) < 1e-8
    @test norm(χ_gate_zygote[2] - χ_gate_fd[2]) < 1e-8
    @test norm(χ_gate_zygote[3] - χ_gate_fd[3]) < 1e-8
    @test norm(χ_gate_zygote[4] - χ_gate_fd[4]) < 1e-8

end
