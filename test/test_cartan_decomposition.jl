using Test
using LinearAlgebra
using QuantumControlTestUtils.RandomObjects: random_matrix

using TwoQubitWeylChamber
using TwoQubitWeylChamber: Q_magic

const 𝕚 = 1im

# For most of these gates, the eigenvalues that determine the decomposition are
# degenerate
const SPECIAL_POINTS = [
    "identity" => [0, 0, 0],
    "CNOT" => [1 / 2, 0, 0],
    "B gate" => [1 / 2, 1 / 4, 0],
    "iSWAP" => [1 / 2, 1 / 2, 0],
    "SWAP" => [1 / 2, 1 / 2, 1 / 2],
    "√iSWAP" => [1 / 4, 1 / 4, 0],
    "√SWAP" => [1 / 4, 1 / 4, 1 / 4],
    "inverse √SWAP" => [3 / 4, 1 / 4, 1 / 4],
    "weak CPHASE" => [0.01, 0, 0],
]

random_unitary(N) = exp(𝕚 * 10 * random_matrix(N; hermitian = true))

random_local_gate() = kron(random_unitary(2), random_unitary(2))

# Distance of k from SU(2)⊗SU(2). Checking for a zero gate concurrence would not
# be sufficient, since it does not distinguish local gates from SWAP.
function nonlocality(k)
    # k is a tensor product if and only if R has rank 1
    R = reshape(permutedims(reshape(k, 2, 2, 2, 2), (1, 3, 2, 4)), 4, 4)
    Δ = norm(svdvals(R) - [2, 0, 0, 0])
    # without a phase factor, k is real in the magic basis
    return max(Δ, norm(imag.(Q_magic' * k * Q_magic / 2)))
end

# Error in U = exp(𝕚α) k₁ A k₂, for the best value of the phase factor exp(𝕚α)
function reconstruction_error(U, k₁, A, k₂)
    V = k₁ * A * k₂
    phase_factor = tr(V' * U) / 4
    return max(norm(phase_factor * V - U), abs(abs(phase_factor) - 1))
end


@testset "Random gates" begin
    for _ = 1:200
        U = random_unitary(4)
        k₁, A, k₂ = cartan_decomposition(U)
        @test reconstruction_error(U, k₁, A, k₂) < 1e-13
        @test nonlocality(k₁) < 1e-13
        @test nonlocality(k₂) < 1e-13
        @test norm(A - canonical_gate(weyl_chamber_coordinates(U)...)) < 1e-12
    end
end


@testset "Special gates ($name)" for (name, c) in SPECIAL_POINTS
    for _ = 1:50
        U = random_local_gate() * canonical_gate(c...) * random_local_gate()
        k₁, A, k₂ = cartan_decomposition(U)
        @test reconstruction_error(U, k₁, A, k₂) < 1e-13
        @test nonlocality(k₁) < 1e-13
        @test nonlocality(k₂) < 1e-13
        @test norm(A - canonical_gate(c...)) < 1e-12
        @test norm(A - canonical_gate(weyl_chamber_coordinates(U)...)) < 1e-12
    end
end


@testset "Nearly degenerate eigenvalues ($name)" for (name, c) in SPECIAL_POINTS
    for n = 2:16
        A₀ = canonical_gate((c + 10.0^(-n) * (2 * rand(3) .- 1))...)
        U = random_local_gate() * A₀ * random_local_gate()
        k₁, A, k₂ = cartan_decomposition(U)
        @test reconstruction_error(U, k₁, A, k₂) < 1e-13
        @test nonlocality(k₁) < 1e-13
        @test nonlocality(k₂) < 1e-13
    end
end


@testset "Base of the Weyl chamber" begin
    # (c₁, c₂, 0) and (1-c₁, c₂, 0) are equivalent
    for _ = 1:50
        U = random_local_gate() * canonical_gate(0.7, 0.2, 0) * random_local_gate()
        k₁, A, k₂ = cartan_decomposition(U)
        @test reconstruction_error(U, k₁, A, k₂) < 1e-13
        @test norm(A - canonical_gate(0.3, 0.2, 0)) < 1e-12
        @test norm(A - canonical_gate(weyl_chamber_coordinates(U)...)) < 1e-12
    end
end


@testset "Gates without local factors" begin
    CNOT = [1 0 0 0; 0 1 0 0; 0 0 0 1; 0 0 1 0]
    iSWAP = [1 0 0 0; 0 0 𝕚 0; 0 𝕚 0 0; 0 0 0 1]
    SWAP = [1 0 0 0; 0 0 1 0; 0 1 0 0; 0 0 0 1]
    for U in (CNOT, iSWAP, SWAP, -𝕚 * SWAP, I(4), Diagonal([1, 1, 1, -1]))
        k₁, A, k₂ = cartan_decomposition(U)
        @test reconstruction_error(U, k₁, A, k₂) < 1e-13
        @test nonlocality(k₁) < 1e-13
        @test nonlocality(k₂) < 1e-13
    end
end


@testset "Deviation from unitarity" begin
    U = random_unitary(4)
    k₁, A, k₂ = cartan_decomposition(U + 1e-10 * random_matrix(4))
    @test reconstruction_error(U, k₁, A, k₂) < 1e-9
    @test nonlocality(k₁) < 1e-13
    @test nonlocality(k₂) < 1e-13

    @test_throws ArgumentError("U must be unitary") cartan_decomposition(0.9 * U)
    @test_throws ArgumentError("U must be unitary") cartan_decomposition(fill(NaN, 4, 4))
    @test_throws ArgumentError("U must be a 4×4 matrix") cartan_decomposition(I(2))
end
