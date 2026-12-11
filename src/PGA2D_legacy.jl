"""
    CliffordGeometry.PGA2D.Legacy

The API of the former PGA2D.jl package, kept as deprecated aliases and re-exported from
[`PGA2D`](@ref CliffordGeometry.PGA2D). Where an old function had different semantics from its new
counterpart, the old behaviour is preserved. See the migration guide for the new names.
"""
module Legacy

using CliffordAlgebras
using CliffordAlgebras: MultiVector
using ..CliffordGeometry
using ..PGA2D
using ..PGA2D: ALGEBRA, CA, _e0, _e1, _e2, _E01, _E12, _E20, _dir


export pga2d, PGA2DT, PGA2DMV, e0, e1, e2, e01, e12, e20, e012, 𝐈
export point, line, is_point, is_direction, is_line, is_motor
export point_coordinates, direction_coordinates, line_coordinates
export try_point_coordinates, try_direction_coordinates, try_line_coordinates
export angle_ll, angle_dl, angle_dl_signed, dist_ll, d_ortho_l, line_pd
export motor_pa, motor_ll, move_pa, move_ll, move_m
export try_incenter_ppp, try_circumcenter_ppp, try_orthocenter_ppp

"Legacy alias of [`ALGEBRA`](@ref CliffordGeometry.PGA2D.ALGEBRA)."
const pga2d = ALGEBRA
const PGA2DT = CA
const PGA2DMV = MultiVector{CA}
const e0, e1, e2 = _e0, _e1, _e2
const e01, e12, e20 = _E01, _E12, _E20
const e012 = _e1 * _e2 * _e0
const 𝐈 = e012

_dep(old, new) = Base.depwarn("`$old` is deprecated, use `$new` instead.", old)

point(x::Real, y::Real) = (_dep(:point, :Point); Point(x, y))
point(t::Tuple{Real,Real}) = point(t...)
line(a::Real, b::Real, c::Real) = (_dep(:line, :Line); Line(a, b, c))
line(t::Tuple{Real,Real,Real}) = line(t...)
function CliffordGeometry.direction(x::Real, y::Real)
    _dep(:direction, :Direction)
    Direction(x, y)
end
CliffordGeometry.direction(t::Tuple{Real,Real}) = direction(t...)

is_point(x) = x isa Point && !isideal(x)
is_direction(x) = x isa Point && isideal(x) && !iszero(x)
is_line(x) = x isa Line && !isideal(x)
is_motor(x) = x isa Motor && !iszero(x)

try_point_coordinates(x) = is_point(x) ? coordinates(x) : nothing
try_direction_coordinates(x) = is_direction(x) ? coordinates(x; homogeneous = true)[1:2] : nothing
try_line_coordinates(x) = is_line(x) ? coordinates(x) : nothing
for (f, g, what) in ((:point_coordinates, :try_point_coordinates, "a point"),
                     (:direction_coordinates, :try_direction_coordinates, "a direction"),
                     (:line_coordinates, :try_line_coordinates, "a line"))
    @eval function $f(x)
        _dep($(QuoteNode(f)), :coordinates)
        c = $g(x)
        c === nothing && throw(DomainError(x, $(" is not " * what * ".")))
        c
    end
end

Base.@deprecate join_pp(p, q) join(p, q)
Base.@deprecate meet_ll(l, m) meet(l, m)
Base.@deprecate l_ortho_lp(l, p) perpendicular(l, p)
Base.@deprecate p_proj_lp(l, p) project(p, l)
Base.@deprecate l_para_lp(l, p) parallel(l, p)
Base.@deprecate dist_pp(p, q) distance(p, q)
Base.@deprecate dist_lp(l, p) distance(l, p)
Base.@deprecate dist_orient_lp(l, p) signed_distance(l, p)
Base.@deprecate angle_dd(d1, d2) angle(d1, d2)
Base.@deprecate angle_dd_signed(d1, d2) signed_angle(d1, d2)
Base.@deprecate angle_ll_signed(l1, l2) signed_angle(l1, l2)
Base.@deprecate l_bisect_ll(l1, l2) bisectors(l1, l2)
Base.@deprecate l_bisect_pp(p, q) bisector(p, q)
Base.@deprecate p_bisect_pp(p, q) midpoint(p, q)
Base.@deprecate reflect_l(x, l) reflect(x, l)
Base.@deprecate area_ppp(p1, p2, p3) area(p1, p2, p3)
Base.@deprecate area_loop(points) area(collect(points))
Base.@deprecate length_loop(points) perimeter(collect(points))
Base.@deprecate incenter_ppp(p1, p2, p3) incenter(p1, p2, p3)
Base.@deprecate circumcenter_ppp(p1, p2, p3) circumcenter(p1, p2, p3)
Base.@deprecate orthocenter_ppp(p1, p2, p3) orthocenter(p1, p2, p3)
Base.@deprecate incircle_ppp(p1, p2, p3) incircle(p1, p2, p3)
Base.@deprecate circumcircle_ppp(p1, p2, p3) circumcircle(p1, p2, p3)

# Old semantics differ from the new functions:

"Deprecated. Unoriented angle between two lines in `[0, π/2]`; see `angle` for oriented lines."
function angle_ll(l1::Line, l2::Line)
    _dep(:angle_ll, :angle)
    asin(clamp(norm((l1 ∧ l2).mv) / (norm(l1.mv) * norm(l2.mv)), -1, 1))
end

"Deprecated. Unoriented angle in `[0, π/2]` between a direction and a line."
function angle_dl(d::Point, l::Line)
    _dep(:angle_dl, :angle)
    θ = angle(d, l)
    min(θ, π - θ)
end

"Deprecated. Signed angle from a direction to the tangent of a line, choosing the tangent orientation closest to the direction."
function angle_dl_signed(d::Point, l::Line)
    _dep(:angle_dl_signed, :signed_angle)
    (dx, dy), (a, b, _) = _dir(d), coordinates(l)
    tx, ty = b, -a
    if dx * tx + dy * ty < 0
        tx, ty = -tx, -ty
    end
    atan(dx * ty - dy * tx, dx * tx + dy * ty)
end

"Deprecated. Offset between parallel lines, scaled by the cosine of their angle otherwise; see `distance`."
function dist_ll(l1::Line, l2::Line)
    _dep(:dist_ll, :distance)
    norm(dual((l1 ∧ l2).mv)) / (norm(l1.mv) * norm(l2.mv))
end

"Deprecated. Direction orthogonal to a line; see `normal`."
d_ortho_l(l::Line) = (_dep(:d_ortho_l, :normal); Point(l.mv * 𝐈))

"Deprecated. Line through `P` with direction `d`; see `join(P, d)`."
line_pd(d::Point, p::Point) = (_dep(:line_pd, :join); p ∨ d)

"Deprecated. Old rotation convention (clockwise for positive `α`) or translation for a direction; see `rotation` and `translation`."
function motor_pa(p::Point, α::Real)
    _dep(:motor_pa, :rotation)
    if isideal(p)
        x, y, _ = coordinates(p; homogeneous = true)
        return Motor(1 + α / (2 * hypot(x, y)) * p.mv)
    end
    s, c = sincos(α / 2)
    Motor(c + s * (p.mv / norm(p.mv)))
end

"Deprecated. Motor mapping `l1` to `l2`; see `motor(l1 => l2)`."
motor_ll(l1::Line, l2::Line) = (_dep(:motor_ll, :motor); motor(l1 => l2))

move_pa(x, p::Point, α::Real) = (_dep(:move_pa, :rotation); motor_pa(p, α)(x))
move_ll(x, l1::Line, l2::Line) = (_dep(:move_ll, :motor); motor_ll(l1, l2)(x))
move_m(x, m::Motor) = (_dep(:move_m, "m(x)"); m(x))

function _try_point(f, ps...)
    x = try
        f(ps...)
    catch e
        e isa DomainError || rethrow()
        nothing
    end
    x isa Point && !isideal(x) ? x : nothing
end
try_incenter_ppp(p1, p2, p3) = (_dep(:try_incenter_ppp, :incenter); _try_point(incenter, p1, p2, p3))
try_circumcenter_ppp(p1, p2, p3) = (_dep(:try_circumcenter_ppp, :circumcenter); _try_point(circumcenter, p1, p2, p3))
try_orthocenter_ppp(p1, p2, p3) = (_dep(:try_orthocenter_ppp, :orthocenter); _try_point(orthocenter, p1, p2, p3))

end

using .Legacy
eval(Expr(:export, filter(n -> n !== :Legacy, names(Legacy))...))
