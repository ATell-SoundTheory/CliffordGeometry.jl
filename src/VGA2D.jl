"""
    CliffordGeometry.VGA2D

Vectors and rotations of the Euclidean plane in the vector algebra Cl(2)
(`CliffordAlgebra(:Cl2)` with basis `e1, e2`).

Objects:
- [`Vector2`](@ref CliffordGeometry.VGA2D.Vector2): a vector `x e1 + y e2`.
- [`Rotor`](@ref CliffordGeometry.VGA2D.Rotor): a rotation, acting by `R v R̃`. Plane rotors
  are unit complex numbers `cos(θ/2) - sin(θ/2) e12` (the bivector `e12` squares to `-1`);
  they compose with `*`, interpolate with `R^t` and convert to and from rotation matrices
  and complex numbers.

The outer product `u ∧ v` of two plane vectors is a multiple of the unit bivector `e12`; it
is returned as the number `u × v`, the signed area of the parallelogram spanned by `u` and
`v`.

```julia
using CliffordGeometry.VGA2D
u, v = Vector2(1, 0), Vector2(1, 1)
u ∧ v                     # 1.0: signed area
signed_angle(u, v)        # π/4
R = rotation(π / 2)
R(u)                      # Vector2(0.0, 1.0)
rotor(u => v)             # rotation taking the direction of u to that of v
```
"""
module VGA2D

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation
using ..CliffordGeometry: _gradeblock, _evenblock, _relayout, _coef, _numtype, _tol, _normalize_by, _vec, _unpack
using ..CliffordGeometry: _s, _tuple, Primitive, ArrowPrim
import ..CliffordGeometry: multivector, coordinates, project, reject, reflect, perpendicular, signed_angle,
                           interpolate, primitives, ∧
import LinearAlgebra
import LinearAlgebra: normalize, dot, cross

export draw, draw!
export Vector2, Rotor
export multivector, coordinates, project, reject, reflect, perpendicular, signed_angle, interpolate, normalize, ∧
export dot, cross, norm, rotation, rotor, rotation_matrix

"The algebra Cl(2) used by this frontend."
const ALGEBRA = CliffordAlgebra(:Cl2)
const CA = typeof(ALGEBRA)
const _e1, _e2 = ALGEBRA.e1, ALGEBRA.e2
const _E12 = _e1 * _e2
const _G1 = _gradeblock(CA, 1)
const _EV = _evenblock(CA)

const VecMV{T} = MultiVector{CA,T,_G1,2}
const RotMV{T} = MultiVector{CA,T,_EV,2}

"""
    Vector2(x, y)
    Vector2(v::AbstractVector), Vector2(t::Tuple), Vector2(z::Complex)
    Vector2(mv::MultiVector)

A vector of the Euclidean plane; from a complex number `x + iy`, the vector `(x, y)`.
"""
struct Vector2{T<:Real} <: LinearObject
    mv::VecMV{T}
    Vector2{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Vector2(mv::MultiVector{CA,T}) where {T} = Vector2{T}(_relayout(VecMV{T}, mv))
function Vector2(x::Real, y::Real)
    T = _numtype(x, y)
    Vector2(T(x) * _e1 + T(y) * _e2)
end
Vector2(v::Union{AbstractVector,Tuple}) = Vector2(_unpack(v, Val(2))...)
Vector2(z::Complex) = Vector2(real(z), imag(z))

"""
    Rotor

A rotation of the plane, represented by a unit even multivector `R = cos(θ/2) - sin(θ/2) e12`
acting by `R v R̃`. Create rotors with [`rotation`](@ref CliffordGeometry.VGA2D.rotation),
[`rotor`](@ref CliffordGeometry.VGA2D.rotor), from a 2×2 rotation matrix with `Rotor(M)`, or
from a complex number `Rotor(z)` (the rotation by `angle(z)`); apply them by calling, `R(v)`;
compose with `*`; invert with `inv`. `Rotor()` is the identity.
"""
struct Rotor{T<:Real} <: Transformation
    mv::RotMV{T}
    Rotor{T}(mv::RotMV{T}) where {T<:Real} = new{T}(mv)
end
Rotor(mv::MultiVector{CA,T}) where {T} = Rotor{T}(_relayout(RotMV{T}, mv))
Rotor(a::Real) = Rotor(MultiVector(CA, a))
Rotor() = Rotor(1.0)
Rotor(z::Complex) = rotation(angle(z))
Base.one(::Type{Rotor{T}}) where {T} = Rotor(MultiVector(CA, one(T)))
Base.one(R::Rotor) = one(typeof(R))

coordinates(v::Vector2) = (_coef(v.mv, _e1), _coef(v.mv, _e2))
Base.getindex(v::Vector2, i::Integer) = coordinates(v)[i]
Base.Tuple(v::Vector2) = coordinates(v)

"""
    complex(v::Vector2)

The complex number `x + iy` of the vector `(x, y)`.
"""
Base.complex(v::Vector2) = complex(coordinates(v)...)

# ---------------------------------------------------------------------------------------
# Vector algebra

dot(u::Vector2, v::Vector2) = scalar(u.mv ⋅ v.mv)

"""
    cross(u::Vector2, v::Vector2)
    u ∧ v

The signed area `x₁y₂ - y₁x₂` of the parallelogram spanned by `u` and `v`: the coefficient of
the bivector `u ∧ v` along `e12`. Positive if `v` lies counterclockwise from `u`.
"""
cross(u::Vector2, v::Vector2) = _coef(u.mv ∧ v.mv, _E12)
∧(u::Vector2, v::Vector2) = cross(u, v)

LinearAlgebra.norm(v::Vector2) = sqrt(sum(abs2, coordinates(v)))
normalize(v::Vector2) = _normalize_by(v, LinearAlgebra.norm(v))
normalize(R::Rotor) = _normalize_by(R, sqrt(scalar(R.mv * reverse(R.mv))))

"""
    angle(u::Vector2, v::Vector2)

Unsigned angle in `[0, π]` between two vectors; see also [`signed_angle`](@ref CliffordGeometry.signed_angle).
"""
Base.angle(u::Vector2, v::Vector2) = abs(signed_angle(u, v))

"""
    signed_angle(u::Vector2, v::Vector2)

Angle in `(-π, π]` from `u` to `v`, positive counterclockwise.
"""
signed_angle(u::Vector2, v::Vector2) = atan(cross(u, v), dot(u, v))

"""
    perpendicular(v::Vector2)

`v` rotated counterclockwise by a quarter turn, `(-y, x)`.
"""
perpendicular(v::Vector2) = Vector2(v.mv * _E12)

project(u::Vector2, v::Vector2) = (dot(u, v) / dot(v, v)) * v
reject(u::Vector2, v::Vector2) = u - project(u, v)

"""
    reflect(u::Vector2, n::Vector2)

Reflection of `u` in the line through the origin with normal `n`.
"""
reflect(u::Vector2, n::Vector2) = Vector2(-(n.mv * u.mv * n.mv) / dot(n, n))

# ---------------------------------------------------------------------------------------
# Rotors

"""
    rotation(θ)

Counterclockwise rotation by `θ` radians.
"""
function rotation(θ::Real)
    s, c = sincos(θ / 2)
    Rotor(c - s * _E12)
end

"""
    rotor(u::Vector2 => v::Vector2)

The rotation that turns the direction of `u` into that of `v`.
"""
rotor(p::Pair{<:Vector2,<:Vector2}) = rotation(signed_angle(p.first, p.second))

(R::Rotor)(v::Vector2) = Vector2(R.mv ≀ v.mv)
Base.:*(R::Rotor, S::Rotor) = Rotor(R.mv * S.mv)
Base.inv(R::Rotor) = Rotor(reverse(R.mv) / scalar(R.mv * reverse(R.mv)))

"""
    angle(R::Rotor)

Rotation angle of `R` in `(-π, π]`, positive counterclockwise.
"""
function Base.angle(R::Rotor)
    m = normalize(R).mv
    rem2pi(2 * atan(-_coef(m, _E12), scalar(m)), RoundNearest)
end

"""
    complex(R::Rotor)

The unit complex number `exp(iθ)` of the rotation by `θ`, so that `complex(R(v)) ≈
complex(R) * complex(v)`.
"""
Base.complex(R::Rotor) = cis(angle(R))

"""
    R^t

Fractional power: the rotation by `t` times the angle of `R`.
"""
Base.:^(R::Rotor, t::Real) = rotation(t * angle(R))

"""
    interpolate(R1::Rotor, R2::Rotor, t)

Interpolation between two rotations along the shorter arc.
"""
interpolate(R1::Rotor, R2::Rotor, t::Real) = R1 * (inv(R1) * R2)^t

"""
    rotation_matrix(R::Rotor)

The 2×2 rotation matrix `[cos θ -sin θ; sin θ cos θ]` of `R`.
"""
function rotation_matrix(R::Rotor)
    s, c = sincos(angle(R))
    [c -s; s c]
end

"""
    Rotor(M::AbstractMatrix)

The rotor of a 2×2 rotation matrix.
"""
function Rotor(M::AbstractMatrix{<:Real})
    size(M) == (2, 2) || throw(DimensionMismatch("expected a 2×2 rotation matrix"))
    rotation(atan(M[2, 1] - M[1, 2], M[1, 1] + M[2, 2]))
end

# ---------------------------------------------------------------------------------------
# Display and plotting

Base.show(io::IO, v::Vector2) = (print(io, "Vector2("); _tuple(io, coordinates(v)); print(io, ")"))
function Base.show(io::IO, R::Rotor)
    θ = angle(R)
    iszero(θ) && return print(io, "Rotor()")
    print(io, "rotation("); _s(io, θ); print(io, ")")
end

primitives(v::Vector2) = Primitive[ArrowPrim(zeros(2), _vec(coordinates(v)))]

end
