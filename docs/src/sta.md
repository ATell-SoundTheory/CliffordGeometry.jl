# STA: special relativity

```@docs
CliffordGeometry.STA
```

## Four-vectors

```@example sta
using CliffordGeometry.STA

u = fourvelocity(0.6, 0, 0)
(u = u, γ = lorentz_factor(u), rapidity = rapidity(u), velocity = velocity(u), u² = dot(u, u))
```

```@example sta
a, b = FourVector(0, 0, 0, 0), FourVector(5, 3, 0, 0)
interval(a, b), proper_time(a, b), istimelike(b - a), islightlike(FourVector(1, 1, 0, 0))
```

## Lorentz transformations

Boosts and rotations are [`Lorentz`](@ref CliffordGeometry.STA.Lorentz) transformations; they act on four-vectors and fields alike.
Composing two collinear boosts adds velocities relativistically:

```@example sta
t = FourVector(1, 0, 0, 0)
v = velocity((boost(0.6, 0, 0) * boost(0.6, 0, 0))(t))
v[1], (0.6 + 0.6) / (1 + 0.6 * 0.6)
```

Non-collinear boosts compose to a boost and a rotation (Thomas–Wigner rotation):

```@example sta
L = boost(0.6, 0, 0) * boost(0, 0.6, 0)
u = L(t)
pure = lorentz(t => u)          # the pure boost with the same effect on t
W = inv(pure) * L               # what remains is a spatial rotation
W(t) ≈ t, W(FourVector(0, 1, 0, 0))
```

Coordinates in a moving observer's rest frame:

```@example sta
event = FourVector(2, 1, 0, 0)
coordinates(event; observer = fourvelocity(0.5, 0, 0))
```

## Electromagnetic fields

A [`Field`](@ref CliffordGeometry.STA.Field) `F = E + I B` combines the electric and magnetic fields into one bivector. The Lorentz force on a charge is `q F⋅u`:

```@example sta
F = Field((0, 0, 0), (0, 0, 1))         # magnetic field along z
lorentz_force(F, fourvelocity(0.6, 0, 0))
```

What is purely magnetic in one frame has an electric part in another, while `E² - B²` and
`E⋅B` are invariant:

```@example sta
F′ = boost(-0.6, 0, 0)(F)
(E = electric(F′), B = magnetic(F′), invariants = invariants(F′))
```

## Reference

```@autodocs
Modules = [CliffordGeometry.STA]
Order = [:constant, :type, :function]
```
