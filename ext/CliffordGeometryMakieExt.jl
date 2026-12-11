module CliffordGeometryMakieExt

using CliffordGeometry
using CliffordGeometry: GeometricObject, Primitive, PointPrim, LinePrim, CirclePrim, PlanePrim, SpherePrim,
    ArrowPrim, BivectorPrim, primitives
using Makie

_dim(p::PointPrim) = length(p.p)
_dim(p::LinePrim) = length(p.p)
_dim(p::CirclePrim) = isempty(p.n) ? 2 : 3
_dim(::Union{PlanePrim,SpherePrim}) = 3
_dim(p::ArrowPrim) = length(p.o)
_dim(p::BivectorPrim) = length(p.o)

# Size of the region in which infinite lines and planes are drawn: a margin around all
# finite primitives.
function _extent(prims)
    r = 1.0
    for p in prims
        if p isa PointPrim
            r = max(r, maximum(abs, p.p))
        elseif p isa Union{CirclePrim,SpherePrim}
            r = max(r, maximum(abs, p.c) + p.r)
        elseif p isa ArrowPrim
            r = max(r, maximum(abs, p.o .+ p.v))
        elseif p isa BivectorPrim
            r = max(r, maximum(abs, p.o .+ p.u .+ p.v))
        end
    end
    1.5r
end

_pt(v) = length(v) == 2 ? Point2f(v[1], v[2]) : Point3f(v[1], v[2], v[3])

function _frame(n)
    n = n ./ sqrt(sum(abs2, n))
    w = abs(n[1]) < 0.9 ? [1.0, 0, 0] : [0, 1.0, 0]
    u = w .- (w' * n) .* n
    u ./= sqrt(sum(abs2, u))
    v = [n[2] * u[3] - n[3] * u[2], n[3] * u[1] - n[1] * u[3], n[1] * u[2] - n[2] * u[1]]
    u, v
end

_kw(color, kw) = color === nothing ? (; kw...) : (; color, kw...)
_fill(color, alpha) = color === nothing ? (; alpha) : (; color = (color, alpha))

function _draw!(ax, p::PointPrim, ext; color, linewidth, markersize, alpha, kw...)
    scatter!(ax, [_pt(p.p)]; markersize, _kw(color, kw)...)
end
function _draw!(ax, p::LinePrim, ext; color, linewidth, markersize, alpha, kw...)
    if length(p.p) == 2
        # infinite 2D lines follow the axis limits
        abs(p.d[1]) < 1e-12 && return vlines!(ax, p.p[1]; linewidth, _kw(color, kw)...)
        slope = p.d[2] / p.d[1]
        return ablines!(ax, p.p[2] - slope * p.p[1], slope; linewidth, _kw(color, kw)...)
    end
    lines!(ax, [_pt(p.p .- ext .* p.d), _pt(p.p .+ ext .* p.d)]; linewidth, _kw(color, kw)...)
end
function _draw!(ax, p::CirclePrim, ext; color, linewidth, markersize, alpha, kw...)
    θ = range(0, 2π; length = 181)
    pts = if isempty(p.n)
        [Point2f(p.c[1] + p.r * cos(t), p.c[2] + p.r * sin(t)) for t in θ]
    else
        u, v = _frame(p.n)
        [_pt(p.c .+ p.r .* (cos(t) .* u .+ sin(t) .* v)) for t in θ]
    end
    lines!(ax, pts; linewidth, _kw(color, kw)...)
end
function _draw!(ax, p::PlanePrim, ext; color, linewidth, markersize, alpha, kw...)
    u, v = _frame(p.n)
    corners = [_pt(p.p .+ ext .* (s .* u .+ t .* v)) for (s, t) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    mesh!(ax, corners, [1 2 3; 1 3 4]; transparency = true, _fill(color, alpha)...)
end
function _draw!(ax, p::SpherePrim, ext; color, linewidth, markersize, alpha, kw...)
    mesh!(ax, Makie.Sphere(_pt(p.c), Float32(p.r)); transparency = true, _fill(color, alpha)...)
end
function _draw!(ax, p::ArrowPrim, ext; color, linewidth, markersize, alpha, kw...)
    if length(p.o) == 2 && isdefined(Makie, :arrows2d!)
        Makie.arrows2d!(ax, [_pt(p.o)], [_pt(p.v)]; _kw(color, kw)...)
    elseif length(p.o) == 3 && isdefined(Makie, :arrows3d!)
        L = sqrt(sum(abs2, p.v))
        sizes = (; markerscale = 1.0, tiplength = 0.15L, tipradius = 0.04L, shaftradius = 0.012L, minshaftlength = 0.0)
        Makie.arrows3d!(ax, [_pt(p.o)], [_pt(p.v)]; merge(sizes, _kw(color, kw))...)
    else
        Makie.arrows!(ax, [_pt(p.o)], [_pt(p.v)]; linewidth, _kw(color, kw)...)
    end
end
function _draw!(ax, p::BivectorPrim, ext; color, linewidth, markersize, alpha, kw...)
    c = [_pt(p.o), _pt(p.o .+ p.u), _pt(p.o .+ p.u .+ p.v), _pt(p.o .+ p.v)]
    mesh!(ax, c, [1 2 3; 1 3 4]; transparency = true, _fill(color, alpha)...)
    lines!(ax, [c; c[1:1]]; linewidth, _kw(color, kw)...)
end

function CliffordGeometry.draw!(ax::Union{Makie.AbstractAxis,Makie.LScene}, objects...;
                                color = nothing, linewidth = 2, markersize = 12, alpha = 0.25,
                                extent = nothing, kw...)
    prims = primitives(collect(Any, objects))
    ext = extent === nothing ? _extent(prims) : extent
    plots = Any[]
    for p in prims
        push!(plots, _draw!(ax, p, ext; color, linewidth, markersize, alpha, kw...))
    end
    plots
end
CliffordGeometry.draw!(objects::Union{GeometricObject,AbstractArray,Tuple}...; kw...) =
    CliffordGeometry.draw!(current_axis(), objects...; kw...)

function CliffordGeometry.draw(objects...; figure = (;), axis = (;), kw...)
    prims = primitives(collect(Any, objects))
    dims = map(_dim, prims)
    fig = Figure(; figure...)
    ax = any(==(3), dims) ? Axis3(fig[1, 1]; aspect = :data, axis...) : Axis(fig[1, 1]; aspect = DataAspect(), axis...)
    CliffordGeometry.draw!(ax, objects...; kw...)
    fig
end

end
