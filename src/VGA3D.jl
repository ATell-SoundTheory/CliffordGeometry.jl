"""
    CliffordGeometry.VGA3D

Vectors, oriented planes and rotations of Euclidean 3-space in the vector algebra Cl(3)
(`CliffordAlgebra(:Cl3)` with basis `e1, e2, e3`).

Objects:
- [`Vector3`](@ref CliffordGeometry.VGA3D.Vector3): a vector `x e1 + y e2 + z e3`.
- [`Bivector3`](@ref CliffordGeometry.VGA3D.Bivector3): an oriented plane element (area and orientation), e.g. `u ∧ v`. Its
  coordinates `(yz, zx, xy)` are those of its normal vector, so `u ∧ v` and `u × v` share
  coordinates.
- [`Rotor`](@ref CliffordGeometry.VGA3D.Rotor): a rotation, acting by `R v R̃`. Rotors compose with `*`, interpolate smoothly
  (`R^t`, [`interpolate`](@ref CliffordGeometry.interpolate)) and convert to and from rotation matrices.

Vectors and bivectors form vector spaces: they support `+`, `-` and scalar multiples, and
`≈` compares them exactly (not up to scale).

```julia
using CliffordGeometry.VGA3D
u, v = Vector3(1, 0, 0), Vector3(0, 1, 0)
u ∧ v                          # Bivector3(0.0, 0.0, 1.0): the xy plane
R = rotation(Vector3(0, 0, 1), π / 2)
R(u)                           # Vector3(0.0, 1.0, 0.0)
rotor(u => Vector3(0, 0, 1))   # shortest rotation taking u to the z axis
rotation_matrix(R)
```
"""
module VGA3D

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation
using ..CliffordGeometry: _gradeblock, _evenblock, _relayout, _coef, _numtype, _tol, _normalize_by, _vec
using ..CliffordGeometry: _s, _tuple, Primitive, ArrowPrim, BivectorPrim
import ..CliffordGeometry: multivector, coordinates, project, reject, reflect, normal, interpolate, primitives, ∧
import LinearAlgebra
import LinearAlgebra: normalize, dot, cross

export draw, draw!
export Vector3, Bivector3, Rotor
export multivector, coordinates, project, reject, reflect, normal, interpolate, normalize, ∧
export dot, cross, norm, rotation, rotor, axis, rotation_matrix

"The algebra Cl(3) used by this frontend."
const ALGEBRA = CliffordAlgebra(:Cl3)
const CA = typeof(ALGEBRA)
const _e1, _e2, _e3 = ALGEBRA.e1, ALGEBRA.e2, ALGEBRA.e3
const _E23, _E31, _E12 = _e2 * _e3, _e3 * _e1, _e1 * _e2
const _E123 = _e1 * _e2 * _e3
const _G1, _G2 = _gradeblock(CA, 1), _gradeblock(CA, 2)
const _EV = _evenblock(CA)

const VecMV{T} = MultiVector{CA,T,_G1,3}
const BivMV{T} = MultiVector{CA,T,_G2,3}
const RotMV{T} = MultiVector{CA,T,_EV,4}

"""
    Vector3(x, y, z)
    Vector3(mv::MultiVector)

A vector of Euclidean 3-space.
"""
struct Vector3{T<:Real} <: LinearObject
    mv::VecMV{T}
    Vector3{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
Vector3(mv::MultiVector{CA,T}) where {T} = Vector3{T}(_relayout(VecMV{T}, mv))
function Vector3(x::Real, y::Real, z::Real)
    T = _numtype(x, y, z)
    Vector3(T(x) * _e1 + T(y) * _e2 + T(z) * _e3)
end

"""
    Bivector3(yz, zx, xy)
    Bivector3(u::Vector3, v::Vector3)
    Bivector3(mv::MultiVector)

An oriented plane element `yz e23 + zx e31 + xy e12`, or the plane spanned by `u` and `v`
(`u ∧ v`, oriented from `u` towards `v`). Its coordinates are those of its normal
[`normal`](@ref CliffordGeometry.normal)`(B)`, the cross product `u × v`.
"""
struct Bivector3{T<:Real} <: LinearObject
    mv::BivMV{T}
    Bivector3{T}(mv::BivMV{T}) where {T<:Real} = new{T}(mv)
end
Bivector3(mv::MultiVector{CA,T}) where {T} = Bivector3{T}(_relayout(BivMV{T}, mv))
function Bivector3(yz::Real, zx::Real, xy::Real)
    T = _numtype(yz, zx, xy)
    Bivector3(T(yz) * _E23 + T(zx) * _E31 + T(xy) * _E12)
end
Bivector3(u::Vector3, v::Vector3) = u ∧ v

"""
    Rotor

A rotation of 3-space, represented by a unit even multivector `R` (a unit quaternion)
acting by `R v R̃`. Create rotors with [`rotation`](@ref CliffordGeometry.VGA3D.rotation), [`rotor`](@ref CliffordGeometry.VGA3D.rotor) or from a rotation
matrix with `Rotor(M)`; apply them by calling, `R(v)`; compose with `*`; invert with `inv`.
`Rotor()` is the identity.
"""
struct Rotor{T<:Real} <: Transformation
    mv::RotMV{T}
    Rotor{T}(mv::RotMV{T}) where {T<:Real} = new{T}(mv)
end
Rotor(mv::MultiVector{CA,T}) where {T} = Rotor{T}(_relayout(RotMV{T}, mv))
Rotor(a::Real) = Rotor(MultiVector(CA, a))
Rotor() = Rotor(1.0)
Base.one(::Type{Rotor{T}}) where {T} = Rotor(MultiVector(CA, one(T)))
Base.one(R::Rotor) = one(typeof(R))

coordinates(v::Vector3) = (_coef(v.mv, _e1), _coef(v.mv, _e2), _coef(v.mv, _e3))
coordinates(B::Bivector3) = (_coef(B.mv, _E23), _coef(B.mv, _E31), _coef(B.mv, _E12))
Base.getindex(v::Union{Vector3,Bivector3}, i::Integer) = coordinates(v)[i]
Base.Tuple(v::Union{Vector3,Bivector3}) = coordinates(v)

# ---------------------------------------------------------------------------------------
# Vector algebra

dot(u::Vector3, v::Vector3) = scalar(u.mv ⋅ v.mv)
cross(u::Vector3, v::Vector3) = Vector3(coordinates(u ∧ v)...)

"""
    u ∧ v

The bivector spanned by `u` and `v`, oriented from `u` towards `v`.
"""
∧(u::Vector3, v::Vector3) = Bivector3(u.mv ∧ v.mv)

"""
    norm(v::Vector3)
    norm(B::Bivector3)

Length of a vector or area of a plane element.
"""
LinearAlgebra.norm(x::Union{Vector3,Bivector3}) = sqrt(sum(abs2, coordinates(x)))
normalize(x::Union{Vector3,Bivector3}) = _normalize_by(x, LinearAlgebra.norm(x))
normalize(R::Rotor) = _normalize_by(R, sqrt(scalar(R.mv * reverse(R.mv))))

"""
    normal(B::Bivector3)

The normal vector of a plane element, with length equal to its area (right-hand rule:
`normal(u ∧ v) == u × v`).
"""
normal(B::Bivector3) = Vector3(coordinates(B)...)

"""
    angle(u::Vector3, v::Vector3)
    angle(A::Bivector3, B::Bivector3)

Angle in `[0, π]` between two vectors or between the normals of two planes.
"""
Base.angle(u::Vector3, v::Vector3) = atan(LinearAlgebra.norm(cross(u, v)), dot(u, v))
Base.angle(A::Bivector3, B::Bivector3) = angle(normal(A), normal(B))

"""
    project(u::Vector3, v::Vector3)
    project(u::Vector3, B::Bivector3)

Component of `u` along the vector `v`, or in the plane `B`.
"""
project(u::Vector3, v::Vector3) = (dot(u, v) / dot(v, v)) * v
project(u::Vector3, B::Bivector3) = Vector3((u.mv ⨼ B.mv) * inv(B.mv))

"""
    reject(u::Vector3, v::Vector3)
    reject(u::Vector3, B::Bivector3)

Component of `u` perpendicular to the vector `v`, or to the plane `B`:
`u == project(u, x) + reject(u, x)`.
"""
reject(u::Vector3, x::Union{Vector3,Bivector3}) = u - project(u, x)

"""
    reflect(u::Vector3, n::Vector3)
    reflect(u::Vector3, B::Bivector3)

Reflection of `u` in the plane with normal `n`, or in the plane `B`.
"""
reflect(u::Vector3, n::Vector3) = Vector3(-(n.mv * u.mv * n.mv) / dot(n, n))
reflect(u::Vector3, B::Bivector3) = reflect(u, normal(B))

# ---------------------------------------------------------------------------------------
# Rotors

"""
    rotation(axis::Vector3, θ)
    rotation(B::Bivector3, θ)

Rotation by `θ` radians about `axis` (right-hand rule), or in the plane `B` in the sense
of its orientation (for `B = u ∧ v`: from `u` towards `v`).
"""
rotation(axis::Vector3, θ::Real) = rotation(Bivector3(normalize(axis).mv * _E123), θ)
function rotation(B::Bivector3, θ::Real)
    s, c = sincos(θ / 2)
    Rotor(c - s * normalize(B).mv)
end

"""
    rotor(u::Vector3 => v::Vector3)

The rotation by the smallest angle that turns the direction of `u` into that of `v`.
"""
function rotor(p::Pair{<:Vector3,<:Vector3})
    u, v = normalize(p.first), normalize(p.second)
    m = 1 + v.mv * u.mv
    n = sqrt(scalar(m * reverse(m)))
    if n <= _tol(typeof(n))
        # antiparallel: half turn about any perpendicular axis
        x, y, z = coordinates(u)
        w = abs(x) < 0.9 ? Vector3(1, 0, 0) : Vector3(0, 1, 0)
        return rotation(cross(u, w), π)
    end
    Rotor(m / n)
end

(R::Rotor)(v::Vector3) = Vector3(R.mv ≀ v.mv)
(R::Rotor)(B::Bivector3) = Bivector3(R.mv ≀ B.mv)
Base.:*(R::Rotor, S::Rotor) = Rotor(R.mv * S.mv)
Base.inv(R::Rotor) = Rotor(reverse(R.mv) / scalar(R.mv * reverse(R.mv)))

# (half angle φ ∈ [0, π/2], unit bivector B̂) with R = ±(cos φ + sin φ B̂); B̂ = 0 for identity.
function _polar(R::Rotor)
    m = normalize(R).mv
    s = scalar(m)
    if s < 0
        m, s = -m, -s
    end
    B = Bivector3(m)
    b = LinearAlgebra.norm(B)
    iszero(b) && return (zero(s), B)
    (atan(b, s), B / b)
end

"""
    R^t

Fractional power of a rotor: the rotation about the same axis by `t` times the angle.
"""
function Base.:^(R::Rotor, t::Real)
    φ, B = _polar(R)
    s, c = sincos(t * φ)
    Rotor(c + s * B.mv)
end

"""
    interpolate(R1::Rotor, R2::Rotor, t)

Spherical linear interpolation (slerp) between two rotations.
"""
interpolate(R1::Rotor, R2::Rotor, t::Real) = R1 * (inv(R1) * R2)^t

"""
    angle(R::Rotor)

Rotation angle of a rotor in `[0, π]`.
"""
Base.angle(R::Rotor) = 2 * _polar(R)[1]

"""
    axis(R::Rotor)

Unit rotation axis of a rotor (right-hand rule with `angle(R)`); the
zero vector for the identity.
"""
function axis(R::Rotor)
    φ, B = _polar(R)
    -normal(B)
end

"""
    rotation_matrix(R::Rotor)

The 3×3 rotation matrix of `R`, so that `rotation_matrix(R) * collect(coordinates(v)) ≈
collect(coordinates(R(v)))`.
"""
function rotation_matrix(R::Rotor)
    cols = (coordinates(R(Vector3(1, 0, 0))), coordinates(R(Vector3(0, 1, 0))), coordinates(R(Vector3(0, 0, 1))))
    [cols[j][i] for i in 1:3, j in 1:3]
end

"""
    Rotor(M::AbstractMatrix)

The rotor of a 3×3 rotation matrix.
"""
function Rotor(M::AbstractMatrix{<:Real})
    size(M) == (3, 3) || throw(DimensionMismatch("expected a 3×3 rotation matrix"))
    # unit quaternion (w, x, y, z) by Shepperd's method; the rotor is w - x e23 - y e31 - z e12
    t = M[1, 1] + M[2, 2] + M[3, 3]
    if t > 0
        s = 2 * sqrt(t + 1)
        w, x, y, z = s / 4, (M[3, 2] - M[2, 3]) / s, (M[1, 3] - M[3, 1]) / s, (M[2, 1] - M[1, 2]) / s
    elseif M[1, 1] > M[2, 2] && M[1, 1] > M[3, 3]
        s = 2 * sqrt(1 + M[1, 1] - M[2, 2] - M[3, 3])
        w, x, y, z = (M[3, 2] - M[2, 3]) / s, s / 4, (M[1, 2] + M[2, 1]) / s, (M[1, 3] + M[3, 1]) / s
    elseif M[2, 2] > M[3, 3]
        s = 2 * sqrt(1 + M[2, 2] - M[1, 1] - M[3, 3])
        w, x, y, z = (M[1, 3] - M[3, 1]) / s, (M[1, 2] + M[2, 1]) / s, s / 4, (M[2, 3] + M[3, 2]) / s
    else
        s = 2 * sqrt(1 + M[3, 3] - M[1, 1] - M[2, 2])
        w, x, y, z = (M[2, 1] - M[1, 2]) / s, (M[1, 3] + M[3, 1]) / s, (M[2, 3] + M[3, 2]) / s, s / 4
    end
    normalize(Rotor(w - x * _E23 - y * _E31 - z * _E12))
end

# ---------------------------------------------------------------------------------------
# Display and plotting

Base.show(io::IO, v::Vector3) = (print(io, "Vector3("); _tuple(io, coordinates(v)); print(io, ")"))
Base.show(io::IO, B::Bivector3) = (print(io, "Bivector3("); _tuple(io, coordinates(B)); print(io, ")"))
function Base.show(io::IO, R::Rotor)
    θ = angle(R)
    iszero(θ) && return print(io, "Rotor()")
    print(io, "rotation("); show(io, axis(R)); print(io, ", "); _s(io, θ); print(io, ")")
end

primitives(v::Vector3) = Primitive[ArrowPrim(zeros(3), _vec(coordinates(v)))]
function primitives(B::Bivector3)
    n = _vec(coordinates(B))
    a = sqrt(sum(abs2, n))
    iszero(a) && return Primitive[]
    m = n / a
    w = abs(m[1]) < 0.9 ? [1.0, 0, 0] : [0, 1.0, 0]
    u = w - (w' * m) * m
    u /= sqrt(sum(abs2, u))
    v = [m[2] * u[3] - m[3] * u[2], m[3] * u[1] - m[1] * u[3], m[1] * u[2] - m[2] * u[1]]
    # a square with the area of B, oriented so that u × v ∥ normal(B)
    Primitive[BivectorPrim(-(u + v) * sqrt(a) / 2, u * sqrt(a), v * sqrt(a))]
end

end
