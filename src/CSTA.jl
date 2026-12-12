"""
    CliffordGeometry.CSTA

Conformal spacetime and twistors in the conformal spacetime algebra Cl(2,4)
(basis `t, e₊, x, y, z, e₋` with `t² = e₊² = 1`, `x² = y² = z² = e₋² = -1`; `e∞ = e₋ + e₊`,
`e₀ = (e₋ - e₊)/2`; units with `c = 1`).

Events of (compactified) Minkowski space are null vectors `X = x + ½x² e∞ + e₀`, where `x²` is
the Minkowski square; `X ⋅ Y = -½(x - y)²`, so lightlike separated events are orthogonal. The
conformal group of spacetime acts by rotors (spin group Spin(2,4) ≅ SU(2,2)):
Lorentz transformations, translations, dilations and special conformal transformations.

Twistors (Penrose) are the spinors of Cl(2,4): the four-dimensional complex representation
space of SU(2,2), with an invariant Hermitian form of signature (2,2). Following Arcaute,
Lasenby and Doran (*Twistors in Geometric Algebra*, 2008), an event `X` and a twistor `Z` are
incident when `X Z = 0`. A null twistor (`⟨Z, Z⟩ = 0`) is incident with the events of one light
ray, and two null twistors are orthogonal exactly when their light rays meet.

Objects:
- [`Event`](@ref CliffordGeometry.CSTA.Event): a spacetime event.
- [`Versor`](@ref CliffordGeometry.CSTA.Versor): a conformal transformation: lifted Lorentz
  transformations of [`STA`](@ref CliffordGeometry.STA), [`translation`](@ref CliffordGeometry.CSTA.translation),
  [`dilation`](@ref CliffordGeometry.CSTA.dilation), [`special_conformal`](@ref CliffordGeometry.CSTA.special_conformal)
  and the [`inversion`](@ref CliffordGeometry.CSTA.inversion) `x ↦ x/x²`.
- [`Twistor`](@ref CliffordGeometry.CSTA.Twistor): a twistor, with components in a fixed basis of
  the spin representation.

```julia
using CliffordGeometry.CSTA
p, q = Event(0, 0, 0, 0), Event(1, 1, 0, 0)     # lightlike separated
Z = twistor(p, q)                              # the twistor of the light ray through p and q
isnull(Z), incident(Z, Event(2, 2, 0, 0))      # (true, true)
lightray(Z)                                    # (origin = Event(...), direction = FourVector(1, 1, 0, 0))
V = translation(0, 0, 1, 0) * Versor(CliffordGeometry.STA.boost(0.5, 0, 0))
incident(V(Z), V(p))                           # true: transformations act on events and twistors alike
```
"""
module CSTA

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation, STA
using ..CliffordGeometry: _gradeblock, _evenblock, _oddblock, _relayout, _coef, _numtype, _tol, _unpack
using ..CliffordGeometry: _s, _tuple
import ..CliffordGeometry: multivector, coordinates, weight, inversion
import LinearAlgebra
import LinearAlgebra: normalize, dot

export Event, Versor, Twistor
export multivector, coordinates, weight, normalize, fourvector
export interval, islightlike, istimelike, isspacelike
export translation, dilation, special_conformal, inversion
export twistor, incident, isnull, inner, lightray

"The algebra Cl(2,4) used by this frontend."
const ALGEBRA = CliffordAlgebra(2, 4, 0, (:t, :e₊, :x, :y, :z, :e₋))
const CA = typeof(ALGEBRA)
const _GENS = (ALGEBRA.t, ALGEBRA.e₊, ALGEBRA.x, ALGEBRA.y, ALGEBRA.z, ALGEBRA.e₋)
const _t, _ep, _x, _y, _z, _em = _GENS
const _SPACETIME = (_t, _x, _y, _z)
const _ei = _em + _ep
const _eo = (_em - _ep) / 2
const _E = _ei ∧ _eo
const _G1 = _gradeblock(CA, 1)
const _EV, _OD = _evenblock(CA), _oddblock(CA)
const _NV = length(_EV)

const VecMV{T} = MultiVector{CA,T,_G1,6}

_dot(a, b) = scalar(a ⋅ b)
_mink(a, b) = a[1] * b[1] - a[2] * b[2] - a[3] * b[3] - a[4] * b[4]

"""
    Event(t, x, y, z)
    Event(v::AbstractVector), Event(t::Tuple), Event(a::STA.FourVector)
    Event(mv::MultiVector)

The event `(t, x, y, z)`, embedded as the null vector `x + ½x² e∞ + e₀` with the Minkowski
square `x² = t² - x² - y² - z²`.
"""
struct Event{T<:Real} <: GeometricObject
    mv::VecMV{T}
    Event{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Event(mv::MultiVector{CA,T}) where {T} = Event{T}(_relayout(VecMV{T}, mv))
function Event(t::Real, x::Real, y::Real, z::Real)
    T = _numtype(t, x, y, z)
    v = (T(t), T(x), T(y), T(z))
    Event(sum(c * e for (c, e) in zip(v, _SPACETIME)) + (_mink(v, v) / 2) * _ei + _eo)
end
Event(v::Union{AbstractVector,Tuple}) = Event(_unpack(v, Val(4))...)
Event(a::STA.FourVector) = Event(coordinates(a)...)

"""
    weight(X::Event)

The coefficient of `e₀`; zero for events at infinity (the conformal boundary).
"""
weight(X::Event) = -_dot(X.mv, _ei)
normalize(X::Event) = (w = weight(X); iszero(w) ? X : Event(X.mv / w))

"""
    coordinates(X::Event)

The coordinates `(t, x, y, z)` of a finite event.
"""
function coordinates(X::Event)
    w = weight(X)
    iszero(w) && throw(DomainError(X, "an event at infinity has no coordinates"))
    map(e -> _coef(X.mv, e) / w, _SPACETIME)
end
fourvector(X::Event) = STA.FourVector(coordinates(X)...)

"""
    interval(a::Event, b::Event)

The squared interval `(a - b)² = Δt² - Δx² - Δy² - Δz²` between two events: positive for
timelike, zero for lightlike and negative for spacelike separation.
"""
interval(a::Event, b::Event) = -2 * _dot(normalize(a).mv, normalize(b).mv)
_sep(a, b) = (s = interval(a, b); tol = _tol(typeof(s)) * (1 + sum(abs2, coordinates(a)) + sum(abs2, coordinates(b))); (s, tol))
islightlike(a::Event, b::Event) = ((s, tol) = _sep(a, b); abs(s) <= tol)
istimelike(a::Event, b::Event) = ((s, tol) = _sep(a, b); s > tol)
isspacelike(a::Event, b::Event) = ((s, tol) = _sep(a, b); s < -tol)

# ---------------------------------------------------------------------------------------
# Conformal transformations

"""
    Versor

A conformal transformation of spacetime, acting on events by the sandwich product and on
twistors (even versors only) through the spin representation. Compose with `*`; apply by
calling, `V(X)`, `V(Z)`. Lorentz transformations of [`STA`](@ref CliffordGeometry.STA) lift
with `Versor(L)`.
"""
struct Versor{P,T<:Real,M<:MultiVector{CA,T}} <: Transformation
    mv::M
    function Versor{P}(mv::MultiVector{CA,T}) where {P,T<:Real}
        P in (:even, :odd) || throw(ArgumentError("versor parity must be :even or :odd"))
        m = _relayout(MultiVector{CA,T,P === :even ? _EV : _OD,_NV}, mv)
        new{P,T,typeof(m)}(m)
    end
end
Versor() = Versor{:even}(MultiVector(CA, 1.0))

# Cl(1,3) embeds into Cl(2,4) by mapping the generators t, x, y, z.
function _embed(m::MultiVector)
    B = CliffordAlgebras._basis(typeof(algebra(m)))
    sum(c * prod((_SPACETIME[g] for g in B.blades[i]); init = MultiVector(CA, 1.0))
        for (i, c) in zip(baseindices(m), coefficients(m)))
end
Versor(L::STA.Lorentz) = Versor{:even}(_embed(multivector(L)))

(V::Versor)(X::Event) = Event(V.mv ≀ X.mv)
_odd(P, Q) = (P === :odd) ⊻ (Q === :odd) ? :odd : :even
Base.:*(V::Versor{P}, W::Versor{Q}) where {P,Q} = Versor{_odd(P, Q)}(V.mv * W.mv)
Base.inv(V::Versor{P}) where {P} = Versor{P}(reverse(V.mv) / scalar(V.mv * reverse(V.mv)))
Base.one(::Versor) = Versor()
CliffordGeometry._unoriented(::Versor) = true
function normalize(V::Versor{P}) where {P}
    s = scalar(V.mv * reverse(V.mv))
    iszero(s) && throw(DomainError(V, "cannot be normalized"))
    Versor{P}(V.mv / sqrt(abs(s)))
end

"""
    translation(t, x, y, z)

Translation by the four-vector `(t, x, y, z)`.
"""
function translation(t::Real, x::Real, y::Real, z::Real)
    T = _numtype(t, x, y, z)
    a = sum(T(c) * e for (c, e) in zip((t, x, y, z), _SPACETIME))
    Versor{:even}(one(T) - a * _ei / 2)
end

"""
    dilation(k)

Scaling `x ↦ k x` by the positive factor `k`.
"""
function dilation(k::Real)
    k > 0 || throw(DomainError(k, "the scale factor must be positive"))
    λ = log(float(k))
    Versor{:even}(cosh(λ / 2) - sinh(λ / 2) * _E)
end

"""
    special_conformal(t, x, y, z)

The special conformal transformation `x ↦ (x - b x²) / (1 - 2 b⋅x + b² x²)` with the
four-vector `b = (t, x, y, z)` (a translation conjugated by the inversion).
"""
function special_conformal(t::Real, x::Real, y::Real, z::Real)
    T = _numtype(t, x, y, z)
    b = sum(T(c) * e for (c, e) in zip((t, x, y, z), _SPACETIME))
    Versor{:even}(one(T) + b * _eo)
end

"""
    inversion()

The inversion `x ↦ x / x²` in the unit hyperboloid (with the Minkowski square `x²`).
"""
inversion() = Versor{:odd}(1.0 * _ep)

# ---------------------------------------------------------------------------------------
# Twistors: the spin representation of Cl(2,4) on ℂ⁸ = ℂ⁴ ⊕ ℂ⁴ (twistors ⊕ dual twistors).

# Six anticommuting 8×8 gamma matrices with the squares of the generators.
const _GAMMA = let
    s0 = ComplexF64[1 0; 0 1]
    s1 = ComplexF64[0 1; 1 0]
    s2 = ComplexF64[0 -im; im 0]
    s3 = ComplexF64[1 0; 0 -1]
    k(a, b, c) = kron(a, kron(b, c))
    E = (k(s1, s0, s0), k(s2, s0, s0), k(s3, s1, s0), k(s3, s2, s0), k(s3, s3, s1), k(s3, s3, s2))
    Tuple(scalar(g * g) > 0 ? E[i] : im * E[i] for (i, g) in enumerate(_GENS))
end

# The matrix of a multivector: each basis blade is the product of its generators.
function _rho(m::MultiVector)
    B = CliffordAlgebras._basis(CA)
    M = zeros(ComplexF64, 8, 8)
    for (i, c) in zip(baseindices(m), coefficients(m))
        M .+= c .* prod((_GAMMA[g] for g in B.blades[i]); init = Matrix{ComplexF64}(LinearAlgebra.I, 8, 8))
    end
    M
end

# Chirality: even elements commute with it, vectors anticommute. Its ±1 eigenspaces are
# twistor space and dual twistor space.
const _CHI = let P = prod(_GAMMA)
    (P * P)[1, 1] ≈ 1 ? P : im * P
end
const _UP = LinearAlgebra.nullspace(_CHI - LinearAlgebra.I)
const _UM = LinearAlgebra.nullspace(_CHI + LinearAlgebra.I)

_rho_plus(m::MultiVector) = _UP' * _rho(m) * _UP          # even elements on twistors
_rho_mixed(m::MultiVector) = _UM' * _rho(m) * _UP         # vectors: twistors to dual twistors

# The Hermitian form preserved by Spin(2,4): A ρ(B) + ρ(B)ᴴ A = 0 for all bivectors B.
const _FORM = let
    blocks = map(_gradeblock(CA, 2)) do i
        M = _rho_plus(basevector(CA, i))
        kron(transpose(M), Matrix{ComplexF64}(LinearAlgebra.I, 4, 4)) + kron(Matrix{ComplexF64}(LinearAlgebra.I, 4, 4), M')
    end
    N = LinearAlgebra.nullspace(reduce(vcat, blocks))
    size(N, 2) == 1 || error("internal error: the invariant Hermitian form is not unique")
    A = reshape(N[:, 1], 4, 4)
    k = argmax(abs.(A))
    A = A * (abs(A[k]) / A[k])                             # remove the arbitrary phase …
    A = (A + A') / 2
    A ./ maximum(abs, LinearAlgebra.eigvals(LinearAlgebra.Hermitian(A)))
end

"""
    Twistor(z₁, z₂, z₃, z₄)
    Twistor(v::AbstractVector)

A twistor with the given complex components in a fixed basis of the spin representation of
Cl(2,4). Twistors are projective: `Z` and `λ Z` describe the same geometry. Use
[`twistor`](@ref CliffordGeometry.CSTA.twistor) to construct the twistor of a light ray.
"""
struct Twistor
    z::NTuple{4,ComplexF64}
end
Twistor(z1::Number, z2::Number, z3::Number, z4::Number) = Twistor(ComplexF64.((z1, z2, z3, z4)))
Twistor(v::AbstractVector) = Twistor(_unpack(v, Val(4))...)
coordinates(Z::Twistor) = Z.z
_cv(Z::Twistor) = collect(Z.z)

"""
    inner(Z::Twistor, W::Twistor)

The Hermitian twistor inner product `⟨Z, W⟩` of signature (2,2), invariant under conformal
transformations. Null twistors (`⟨Z, Z⟩ = 0`) describe light rays, and two null twistors are
orthogonal if and only if their light rays meet (possibly at infinity).
"""
inner(Z::Twistor, W::Twistor) = LinearAlgebra.dot(_cv(Z), _FORM, _cv(W))

"""
    isnull(Z::Twistor; rtol)

Whether `⟨Z, Z⟩ = 0`, i.e. `Z` describes a light ray.
"""
isnull(Z::Twistor; rtol::Real = sqrt(eps())) = abs(inner(Z, Z)) <= rtol * sum(abs2, Z.z)

"""
    incident(Z::Twistor, X::Event; rtol)

Whether the twistor `Z` and the event `X` are incident, `X Z = 0`.
"""
function incident(Z::Twistor, X::Event; rtol::Real = sqrt(eps()))
    M = _rho_mixed(normalize(X).mv)
    LinearAlgebra.norm(M * _cv(Z)) <= rtol * LinearAlgebra.opnorm(M) * LinearAlgebra.norm(_cv(Z))
end

"""
    twistor(p::Event, q::Event)

The twistor incident with two distinct lightlike separated events: the light ray through
them. Throws a `DomainError` if the events are not lightlike separated.
"""
function twistor(p::Event, q::Event)
    N = LinearAlgebra.nullspace(vcat(_rho_mixed(normalize(p).mv), _rho_mixed(normalize(q).mv));
                                rtol = sqrt(eps()))
    size(N, 2) == 1 || throw(DomainError((p, q), "the events must be distinct and lightlike separated"))
    v = N[:, 1]
    Twistor(v / v[argmax(abs.(v))])
end

"""
    lightray(Z::Twistor) -> (origin = Event, direction = FourVector)

The light ray of a null twistor: the events `origin + λ direction`, with a null `direction`
normalized to unit time component and the `origin` at time `t = 0`. Throws a `DomainError` for twistors that are not null
(they are incident with complex events only) and for light rays at infinity.
"""
function lightray(Z::Twistor)
    cols = [_rho_mixed(1.0 * g) * _cv(Z) for g in _GENS]
    A = vcat(reduce(hcat, real.(cols)), reduce(hcat, imag.(cols)))
    N = LinearAlgebra.nullspace(A; rtol = sqrt(eps()))
    size(N, 2) == 2 || throw(DomainError(Z, "only null twistors describe (real) light rays"))
    mv(x) = sum(x[i] * _GENS[i] for i in 1:6)
    w = [-_dot(mv(N[:, j]), _ei) for j in 1:2]
    j = argmax(abs.(w))
    abs(w[j]) <= sqrt(eps()) && throw(DomainError(Z, "the light ray lies at infinity"))
    origin = Event(mv(N[:, j]) / w[j])
    # the combination with zero weight is the point at infinity of the ray: its spacetime part
    # is the null direction
    at∞ = mv(N[:, 3-j] - (w[3-j] / w[j]) * N[:, j])
    d = map(e -> _coef(at∞, e), _SPACETIME)
    d = d ./ d[1]
    # the event of the ray at time t = 0
    x = coordinates(origin)
    (origin = Event((x .- x[1] .* d)...), direction = STA.FourVector(d...))
end

"""
    V(Z::Twistor)

Applies an even conformal transformation to a twistor through the spin representation
(odd transformations map twistors to dual twistors and are not supported).
"""
(V::Versor{:even})(Z::Twistor) = Twistor(_rho_plus(V.mv) * _cv(Z))
(V::Versor{:odd})(Z::Twistor) = throw(ArgumentError("odd transformations map twistors to dual twistors"))

Base.:(==)(Z::Twistor, W::Twistor) = Z.z == W.z
Base.hash(Z::Twistor, h::UInt) = hash(Z.z, hash(:Twistor, h))

"""
    Z ≈ W

Projective equality: `Z` and `W` are complex multiples of each other.
"""
function Base.isapprox(Z::Twistor, W::Twistor; rtol::Real = sqrt(eps()))
    z, w = _cv(Z), _cv(W)
    abs(abs(LinearAlgebra.dot(z, w)) - LinearAlgebra.norm(z) * LinearAlgebra.norm(w)) <= rtol * LinearAlgebra.norm(z) * LinearAlgebra.norm(w)
end

# ---------------------------------------------------------------------------------------
# Display

function Base.show(io::IO, X::Event)
    iszero(weight(X)) && return print(io, "Event(at infinity)")
    print(io, "Event("); _tuple(io, coordinates(X)); print(io, ")")
end
Base.show(io::IO, Z::Twistor) = (print(io, "Twistor"); show(IOContext(io, :compact => true), Z.z))
Base.show(io::IO, V::Versor{P}) where {P} = (print(io, "Versor{:", P, "}("); show_multivector(io, V.mv); print(io, ")"))

end
