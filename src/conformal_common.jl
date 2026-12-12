# Code shared by the conformal frontends (CGA2D and CGA3D), included into each module.
#
# The including module defines: `CA`, the basis vectors `_EUCLID` (tuple of e1, e2, ...),
# `_ei`, `_eo`, `_E = _ei ∧ _eo`, `_I` (pseudoscalar), the even/odd layouts `_EV`, `_OD` and
# their length `_NV`, and the types `Point` (vector layout) and `PointPair`.

const _DIM = length(_EUCLID)

_dot(a, b) = scalar(a ⋅ b)

# Converts between the inner (dual) representation used for all objects and the outer one.
# Since the pseudoscalar squares to -1, both directions are a multiplication by it (up to an
# irrelevant sign).
_outer(x::MultiVector) = x * _I
_inner(x::MultiVector) = x * _I

_up(xs) = sum(x * e for (x, e) in zip(xs, _EUCLID)) + (sum(abs2, xs) / 2) * _ei + _eo

"""
    Infinity()

The point at infinity `e∞`, which lies on every flat object (line, plane).
"""
Infinity() = Point(1.0 * _ei)

weight(p::Point) = -_dot(p.mv, _ei)
isideal(p::Point) = iszero(weight(p))
_finite(p::Point) = isideal(p) ? throw(DomainError(p, "expected a finite point")) : p

function coordinates(p::Point)
    w = weight(p)
    iszero(w) && throw(DomainError(p, "the point at infinity has no coordinates"))
    ntuple(i -> _coef(p.mv, _EUCLID[i]) / w, Val(_DIM))
end

# Euclidean coordinates of the center of a (possibly non-null) vector `x + ... e∞ + w e₀`.
_centercoords(v::MultiVector) = (w = -_dot(v, _ei); ntuple(i -> _coef(v, _EUCLID[i]) / w, Val(_DIM)))

function normalize(p::Point)
    w = weight(p)
    _normalize_by(p, iszero(w) ? -_dot(p.mv, _eo) : w)
end
normalize(pp::PointPair) = _normalize_by(pp, sqrt(sum(abs2, coefficients(pp.mv))))

# From coordinates rather than as √(-2 p⋅q), which loses half the significant digits for
# nearby points.
distance(p::Point, q::Point) = sqrt(sum(abs2, coordinates(p) .- coordinates(q)))

# ---------------------------------------------------------------------------------------
# Rounds and flats in the outer representation

# True if the outer blade `X` contains the point at infinity.
function _isflat(X::MultiVector)
    c = coefficients(_ei ∧ X)
    sum(abs2, c) <= _tol(eltype(c))^2 * sum(abs2, coefficients(X))
end

# True if the dual round (circle or sphere vector) `v` is flat: its weight -v⋅e∞ vanishes
# relative to its coefficients (exact zeros do not survive rounding, e.g. for P̂ - Q̂).
function _isflat_vector(v::MultiVector)
    c = coefficients(v)
    abs(_dot(v, _ei)) <= _tol(eltype(c)) * sqrt(sum(abs2, c))
end

# Squared radius of an outer round `X` of grade k, ρ² = X X̂ / (e∞ ⌋ X)² (X̂ = (-1)^k X):
# positive for real rounds, negative for imaginary ones.
function _radius2(X::MultiVector, k::Integer)
    d = _ei ⨼ X
    (-1)^k * scalar(X * X) / scalar(d * d)
end

_center(X::MultiVector) = _centercoords(Λᵏ(X * _ei * X, 1))

PointPair(p::Point, q::Point) = p ∨ q
Base.join(p::Point, q::Point) = PointPair(_inner(p.mv ∧ q.mv))
∨(p::Point, q::Point) = join(p, q)

"""
    isflat(pp::PointPair)

True if the point pair contains the point at infinity (e.g. where a line crosses a plane).
"""
isflat(pp::PointPair) = _isflat(_outer(pp.mv))
isimaginary(pp::PointPair) = !isflat(pp) && _radius2(_outer(pp.mv), 2) < 0

"""
    points(pp::PointPair)

The two points of a point pair; for a flat pair the finite point and `Infinity()`.
Throws a `DomainError` for imaginary pairs.
"""
function points(pp::PointPair)
    T = _outer(pp.mv)
    if _isflat(T)
        x = _eo ⨼ T
        return (Point(_centercoords(x)...), Infinity())
    end
    t2 = scalar(T * T)
    t2 < 0 && throw(DomainError(pp, "an imaginary point pair has no real points"))
    r = sqrt(t2)
    d = _ei ⨼ T
    # ordered so that points(p ∨ q) == (p, q)
    (Point((T + r) * d), Point((T - r) * d))
end

"""
    center(pp::PointPair)

The midpoint of a point pair (also of an imaginary one).
"""
center(pp::PointPair) = Point(_center(_outer(pp.mv))...)

function radius(pp::PointPair)
    isflat(pp) && throw(DomainError(pp, "a flat point pair has no radius"))
    r2 = _radius2(_outer(pp.mv), 2)
    r2 < 0 && throw(DomainError(pp, "an imaginary point pair has an imaginary radius $(sqrt(-r2))im"))
    sqrt(r2)
end

# ---------------------------------------------------------------------------------------
# Versors

"""
    Versor{P}

A conformal transformation, represented by an even (`P = :even`: translations, rotations,
dilations) or odd (`P = :odd`: inversions, reflections) versor `V`. Apply it by calling,
`V(x)`; compose with `*` (the parity of a composition follows from the parities of its
factors, so compositions are type stable); invert with `inv`. `Versor()` is the identity.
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

function normalize(V::Versor{P}) where {P}
    s = scalar(V.mv * reverse(V.mv))
    iszero(s) && throw(DomainError(V, "cannot be normalized"))
    Versor{P}(V.mv / sqrt(abs(s)))
end

_odd(P, Q) = (P === :odd) ⊻ (Q === :odd) ? :odd : :even
Base.:*(V::Versor{P}, W::Versor{Q}) where {P,Q} = Versor{_odd(P, Q)}(V.mv * W.mv)
Base.inv(V::Versor{P}) where {P} = Versor{P}(reverse(V.mv) / scalar(V.mv * reverse(V.mv)))
Base.one(::Versor) = Versor()

"""
    translation(d...)

Translation by the vector `d` (two components in 2D, three in 3D).
"""
function translation(d::Vararg{Real,_DIM})
    T = _numtype(d...)
    Versor{:even}(one(T) - sum(T(x) * e for (x, e) in zip(d, _EUCLID)) * _ei / 2)
end
_translator(p::Point) = translation(coordinates(p)...)

"""
    dilation(center::Point, k)
    dilation(k)

Scaling by the positive factor `k` about `center` (default: the origin).
"""
function dilation(c::Point, k::Real)
    k > 0 || throw(DomainError(k, "the scale factor must be positive"))
    λ = log(k)
    t = _translator(c)
    t * Versor{:even}(cosh(λ / 2) - sinh(λ / 2) * _E) * inv(t)
end
dilation(k::Real) = dilation(Point(ntuple(_ -> 0, Val(_DIM))...), k)

# ---------------------------------------------------------------------------------------
# Display

function Base.show(io::IO, p::Point)
    isideal(p) && return print(io, "Infinity()")
    print(io, "Point("); _tuple(io, coordinates(p)); print(io, ")")
end

function Base.show(io::IO, pp::PointPair)
    if isimaginary(pp)
        print(io, "PointPair(imaginary, center = "); show(io, center(pp)); print(io, ", radius = ")
        _s(io, sqrt(-_radius2(_outer(pp.mv), 2))); print(io, "im)")
    else
        p, q = points(pp)
        print(io, "PointPair("); show(io, p); print(io, ", "); show(io, q); print(io, ")")
    end
end

function Base.show(io::IO, V::Versor{P}) where {P}
    print(io, "Versor{:", P, "}("); show_multivector(io, V.mv); print(io, ")")
end

primitives(p::Point) = isideal(p) ? Primitive[] : Primitive[PointPrim(_vec(coordinates(p)))]
function primitives(pp::PointPair)
    isimaginary(pp) && return Primitive[]
    reduce(vcat, primitives.(points(pp)))
end
