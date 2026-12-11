module CliffordGeometryRecipesBaseExt

using CliffordGeometry
using CliffordGeometry: GeometricObject, PointPrim, LinePrim, CirclePrim, PlanePrim, SpherePrim, ArrowPrim,
    BivectorPrim, primitives
using RecipesBase

# Half-size of the region in which infinite 3D lines and planes are drawn (2D lines use the
# :straightline series type, which spans the axis limits). Surfaces are drawn as wireframes,
# which every Plots backend renders without occluding other objects.
const EXTENT = 3.0

function _frame(n)
    n = n ./ sqrt(sum(abs2, n))
    w = abs(n[1]) < 0.9 ? [1.0, 0, 0] : [0, 1.0, 0]
    u = w .- (w' * n) .* n
    u ./= sqrt(sum(abs2, u))
    v = [n[2] * u[3] - n[3] * u[2], n[3] * u[1] - n[1] * u[3], n[1] * u[2] - n[2] * u[1]]
    u, v
end

_cols(pts) = Tuple([q[i] for q in pts] for i in eachindex(first(pts)))

# The grid lines of a parametric surface X[a, b, i] as one NaN-separated 3D path.
function _gridpath(X)
    xs = (Float64[], Float64[], Float64[])
    for line in (eachslice(X; dims = 1)..., eachslice(X; dims = 2)...)
        for k in axes(line, 1)
            foreach(i -> push!(xs[i], line[k, i]), 1:3)
        end
        foreach(i -> push!(xs[i], NaN), 1:3)
    end
    xs
end

@recipe function f(x::GeometricObject)
    label --> ""
    aspect_ratio --> :equal
    for p in primitives(x)
        if p isa PointPrim
            @series begin
                seriestype := :scatter
                _cols([p.p])
            end
        elseif p isa LinePrim && length(p.p) == 2
            @series begin
                seriestype := :straightline
                _cols([p.p, p.p .+ p.d])
            end
        elseif p isa LinePrim
            @series begin
                seriestype := :path
                _cols([p.p .- EXTENT .* p.d, p.p .+ EXTENT .* p.d])
            end
        elseif p isa CirclePrim
            θ = range(0, 2π; length = 181)
            pts = if isempty(p.n)
                [p.c .+ p.r .* [cos(t), sin(t)] for t in θ]
            else
                u, v = _frame(p.n)
                [p.c .+ p.r .* (cos(t) .* u .+ sin(t) .* v) for t in θ]
            end
            @series begin
                seriestype := :path
                _cols(pts)
            end
        elseif p isa PlanePrim
            u, v = _frame(p.n)
            s = range(-EXTENT, EXTENT; length = 9)
            X = [p.p[i] + a * u[i] + b * v[i] for a in s, b in s, i in 1:3]
            @series begin
                seriestype := :path
                _gridpath(X)
            end
        elseif p isa SpherePrim
            θ, φ = range(0, π; length = 13), range(0, 2π; length = 25)
            X = [p.c[i] + p.r * (sin(a) * cos(b), sin(a) * sin(b), cos(a))[i] for a in θ, b in φ, i in 1:3]
            @series begin
                seriestype := :path
                _gridpath(X)
            end
        elseif p isa ArrowPrim
            @series begin
                seriestype := :path
                arrow := true
                _cols([p.o, p.o .+ p.v])
            end
        elseif p isa BivectorPrim
            c = [p.o, p.o .+ p.u, p.o .+ p.u .+ p.v, p.o .+ p.v, p.o]
            @series begin
                seriestype := length(p.o) == 2 ? :shape : :path
                _cols(c)
            end
        end
    end
end

@recipe function f(xs::AbstractVector{<:GeometricObject})
    for x in xs
        @series begin
            x
        end
    end
end

# plot(a, b, c, ...) draws each object instead of reading the arguments as x, y, z data.
@recipe function f(x::Union{GeometricObject,AbstractVector{<:GeometricObject}},
                   y::Union{GeometricObject,AbstractVector{<:GeometricObject}},
                   rest::Union{GeometricObject,AbstractVector{<:GeometricObject}}...)
    for o in (x, y, rest...)
        @series begin
            o
        end
    end
end

end
