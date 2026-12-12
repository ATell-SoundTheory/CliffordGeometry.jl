"""
    CliffordGeometry.STA

Special relativity in the spacetime algebra Cl(1,3) (`CliffordAlgebra(:STA)` with basis
`t, x, y, z`, `t² = 1`, `x² = y² = z² = -1`; units with `c = 1`).

Objects:
- [`FourVector`](@ref CliffordGeometry.STA.FourVector): events, displacements, four-velocities and four-momenta. `dot` is the
  Minkowski product `a⋅b = aₜbₜ - a⃗⋅b⃗`.
- [`Field`](@ref CliffordGeometry.STA.Field): an electromagnetic field `F = E + I B`, a bivector with relative vectors
  `σₖ = γₖγ₀`.
- [`Lorentz`](@ref CliffordGeometry.STA.Lorentz): a proper Lorentz transformation (boosts, rotations and their products) acting
  by `L x L̃`.

```julia
using CliffordGeometry.STA
u = fourvelocity(0.6, 0, 0)      # FourVector(1.25, 0.75, 0.0, 0.0)
L = boost(-0.6, 0, 0)
L(u)                              # FourVector(1.0, 0.0, 0.0, 0.0): the rest frame
F = Field((0, 0, 0), (0, 0, 1))   # magnetic field along z
lorentz_force(F, u)               # q (E + v × B) γ = (0, 0, -0.75, 0)
L(F)                              # the same field seen from the moving frame
```
"""
module STA

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..CliffordGeometry: Transformation
using ..CliffordGeometry: _gradeblock, _evenblock, _relayout, _coef, _numtype, _tol, _normalize_by
using ..CliffordGeometry: _s, _tuple, _unpack
import ..CliffordGeometry: multivector, coordinates
import LinearAlgebra
import LinearAlgebra: normalize, dot

export FourVector, Field, Lorentz
export multivector, coordinates, normalize, dot
export interval, proper_time, istimelike, isspacelike, islightlike
export fourvelocity, velocity, lorentz_factor, rapidity
export electric, magnetic, invariants, lorentz_force
export boost, rotation, lorentz

"The algebra Cl(1,3) used by this frontend."
const ALGEBRA = CliffordAlgebra(:STA)
const CA = typeof(ALGEBRA)
const _t, _x, _y, _z = ALGEBRA.t, ALGEBRA.x, ALGEBRA.y, ALGEBRA.z
const _σ = (_x * _t, _y * _t, _z * _t)
const _I = _t * _x * _y * _z
const _G1, _G2 = _gradeblock(CA, 1), _gradeblock(CA, 2)
const _EV = _evenblock(CA)

const VecMV{T} = MultiVector{CA,T,_G1,4}
const BivMV{T} = MultiVector{CA,T,_G2,6}
const EvenMV{T} = MultiVector{CA,T,_EV,8}

"""
    FourVector(t, x, y, z)
    FourVector(mv::MultiVector)

A spacetime vector `t γ₀ + x γ₁ + y γ₂ + z γ₃`.
"""
struct FourVector{T<:Real} <: LinearObject
    mv::VecMV{T}
    FourVector{T}(mv::VecMV{T}) where {T<:Real} = new{T}(mv)
end
FourVector(mv::MultiVector{CA,T}) where {T} = FourVector{T}(_relayout(VecMV{T}, mv))
function FourVector(t::Real, x::Real, y::Real, z::Real)
    T = _numtype(t, x, y, z)
    FourVector(T(t) * _t + T(x) * _x + T(y) * _y + T(z) * _z)
end
FourVector(v::Union{AbstractVector,Tuple}) = FourVector(_unpack(v, Val(4))...)

"""
    Field(E, B)
    Field(mv::MultiVector)

The electromagnetic field bivector `F = E + I B` for electric and magnetic field vectors
`E = (Ex, Ey, Ez)` and `B = (Bx, By, Bz)` in the frame of the observer `t`.
"""
struct Field{T<:Real} <: LinearObject
    mv::BivMV{T}
    Field{T}(mv::BivMV{T}) where {T<:Real} = new{T}(mv)
end
Field(mv::MultiVector{CA,T}) where {T} = Field{T}(_relayout(BivMV{T}, mv))
function Field(E::NTuple{3,Real}, B::NTuple{3,Real})
    T = _numtype(E..., B...)
    e = sum(T(E[k]) * _σ[k] for k in 1:3)
    b = sum(T(B[k]) * _σ[k] for k in 1:3)
    Field(e + _I * b)
end

"""
    Lorentz

A proper orthochronous Lorentz transformation, represented by a unit even multivector `L`
acting by `L x L̃`. Create it with [`boost`](@ref CliffordGeometry.STA.boost), [`rotation`](@ref CliffordGeometry.STA.rotation) or [`lorentz`](@ref CliffordGeometry.STA.lorentz);
apply it by calling, `L(x)`; compose with `*`; invert with `inv`. `Lorentz()` is the
identity.
"""
struct Lorentz{T<:Real} <: Transformation
    mv::EvenMV{T}
    Lorentz{T}(mv::EvenMV{T}) where {T<:Real} = new{T}(mv)
end
Lorentz(mv::MultiVector{CA,T}) where {T} = Lorentz{T}(_relayout(EvenMV{T}, mv))
Lorentz(a::Real) = Lorentz(MultiVector(CA, a))
Lorentz() = Lorentz(1.0)

normalize(L::Lorentz) = _normalize_by(L, sqrt(abs(scalar(L.mv * reverse(L.mv)))))

# ---------------------------------------------------------------------------------------
# Four-vectors

"""
    coordinates(a::FourVector; observer = nothing)

`(t, x, y, z)`, or the coordinates in the rest frame of the four-velocity `observer` (whose
axes are related to the lab axes by a pure boost).
"""
function coordinates(a::FourVector; observer::Union{Nothing,FourVector} = nothing)
    observer === nothing || return coordinates(lorentz(observer => FourVector(1, 0, 0, 0))(a))
    (_coef(a.mv, _t), _coef(a.mv, _x), _coef(a.mv, _y), _coef(a.mv, _z))
end

"""
    dot(a::FourVector, b::FourVector)

Minkowski product `aₜbₜ - aₓbₓ - a_yb_y - a_zb_z`.
"""
dot(a::FourVector, b::FourVector) = scalar(a.mv ⋅ b.mv)

"""
    interval(a::FourVector, b::FourVector)

Squared spacetime interval `(b - a)⋅(b - a)` between two events: positive for timelike,
negative for spacelike and zero for lightlike separation.
"""
interval(a::FourVector, b::FourVector) = (d = b - a; dot(d, d))

_square(a::FourVector) = dot(a, a)
istimelike(a::FourVector) = _square(a) > _tol(eltype(a)) * _scale(a)
isspacelike(a::FourVector) = _square(a) < -_tol(eltype(a)) * _scale(a)
islightlike(a::FourVector) = !istimelike(a) && !isspacelike(a)
_scale(a::FourVector) = sum(abs2, coordinates(a))

"""
    proper_time(a::FourVector, b::FourVector)

Proper time between two timelike-separated events.
"""
function proper_time(a::FourVector, b::FourVector)
    s = interval(a, b)
    s < 0 && throw(DomainError(s, "the events are spacelike separated"))
    sqrt(s)
end

"""
    normalize(u::FourVector)

Scales a timelike or spacelike vector to `|u⋅u| = 1`, e.g. a four-momentum to a
four-velocity.
"""
normalize(a::FourVector) = _normalize_by(a, sqrt(abs(_square(a))))

"""
    fourvelocity(vx, vy, vz)

The four-velocity `γ (1, v)` of a particle with three-velocity `v` (`|v| < 1`).
"""
function fourvelocity(vx::Real, vy::Real, vz::Real)
    v2 = vx^2 + vy^2 + vz^2
    v2 < 1 || throw(DomainError(sqrt(v2), "speeds must be below the speed of light"))
    γ = 1 / sqrt(1 - v2)
    FourVector(γ, γ * vx, γ * vy, γ * vz)
end

"""
    velocity(u::FourVector)

Three-velocity `(x, y, z) / t` of a four-velocity (or of any timelike vector).
"""
velocity(u::FourVector) = ((t, x, y, z) = coordinates(u); (x / t, y / t, z / t))

"""
    lorentz_factor(u::FourVector)

`γ = uₜ / |u|` of a timelike vector.
"""
lorentz_factor(u::FourVector) = coordinates(u)[1] / sqrt(_square(u))

"""
    rapidity(u::FourVector)

Rapidity `φ = acosh(γ)` of a timelike vector relative to the observer `t`.
"""
rapidity(u::FourVector) = acosh(max(lorentz_factor(u), one(eltype(u))))

# ---------------------------------------------------------------------------------------
# Electromagnetic fields

"""
    electric(F::Field)

The electric field vector of `F` in the frame of the observer `t`. Use
`electric(L(F))` for the field seen by an observer related to `t` by `inv(L)`.
"""
electric(F::Field) = ntuple(k -> scalar(F.mv * _σ[k]), 3)

"""
    magnetic(F::Field)

The magnetic field vector of `F` in the frame of the observer `t`.
"""
magnetic(F::Field) = ntuple(k -> scalar((-_I * F.mv) * _σ[k]), 3)

"""
    invariants(F::Field)

The Lorentz invariants `(E² - B², E⋅B)` of a field, from `F² = (E² - B²) + 2 (E⋅B) I`.
"""
function invariants(F::Field)
    F2 = F.mv * F.mv
    (scalar(F2), scalar(-_I * F2) / 2)
end

"""
    lorentz_force(F::Field, u::FourVector; q = 1)

Force four-vector `q F⋅u` on a charge `q` with four-velocity `u` (`m du/dτ` in the
equation of motion). Its spatial part is `q γ (E + v × B)`.
"""
lorentz_force(F::Field, u::FourVector; q::Real = 1) = FourVector(q * (F.mv * u.mv))

# ---------------------------------------------------------------------------------------
# Lorentz transformations

_relvec(v) = sum(v[k] * _σ[k] for k in 1:3)

"""
    boost(vx, vy, vz)
    boost(n, φ)

Pure boost to a frame moving with velocity `(vx, vy, vz)`, i.e. the transformation that
takes the rest frame `t` to the four-velocity `fourvelocity(vx, vy, vz)`; or the boost
with rapidity `φ` in direction `n = (nx, ny, nz)`.
"""
function boost(vx::Real, vy::Real, vz::Real)
    v = sqrt(vx^2 + vy^2 + vz^2)
    v < 1 || throw(DomainError(v, "speeds must be below the speed of light"))
    iszero(v) && return Lorentz()
    boost((vx, vy, vz), atanh(v))
end
function boost(n::NTuple{3,Real}, φ::Real)
    m = sqrt(sum(abs2, n))
    Lorentz(cosh(φ / 2) + sinh(φ / 2) * _relvec(n ./ m))
end

"""
    rotation(axis, θ)

Spatial rotation by `θ` about the direction `axis = (nx, ny, nz)` (right-hand rule).
"""
function rotation(n::NTuple{3,Real}, θ::Real)
    m = sqrt(sum(abs2, n))
    s, c = sincos(θ / 2)
    Lorentz(c - s * (_I * _relvec(n ./ m)))
end

"""
    lorentz(u::FourVector => v::FourVector)

The pure boost that takes the direction of the timelike vector `u` to that of `v`, e.g.
from one observer's four-velocity to another's.
"""
function lorentz(p::Pair{<:FourVector,<:FourVector})
    u, v = normalize(p.first), normalize(p.second)
    (istimelike(u) && istimelike(v)) || throw(DomainError(p, "expected timelike vectors"))
    m = 1 + v.mv * u.mv
    Lorentz(m / sqrt(2 * (1 + dot(u, v))))
end

(L::Lorentz)(a::FourVector) = FourVector(L.mv ≀ a.mv)
(L::Lorentz)(F::Field) = Field(L.mv ≀ F.mv)
Base.:*(L::Lorentz, M::Lorentz) = Lorentz(L.mv * M.mv)
Base.inv(L::Lorentz) = Lorentz(reverse(L.mv) / scalar(L.mv * reverse(L.mv)))

# ---------------------------------------------------------------------------------------
# Display

Base.show(io::IO, a::FourVector) = (print(io, "FourVector("); _tuple(io, coordinates(a)); print(io, ")"))
function Base.show(io::IO, F::Field)
    print(io, "Field(("); _tuple(io, electric(F)); print(io, "), ("); _tuple(io, magnetic(F)); print(io, "))")
end
Base.show(io::IO, L::Lorentz) = (print(io, "Lorentz("); show_multivector(io, L.mv); print(io, ")"))

end
