# CSTA: conformal spacetime and twistors

```@docs
CliffordGeometry.CSTA
```

## Events and conformal transformations

Events are null vectors of Cl(2,4); the inner product of two events is minus half their
squared interval, so the causal relation between events is read off directly:

```@example csta
using CliffordGeometry.CSTA

o = Event(0, 0, 0, 0)
(timelike = interval(o, Event(2, 1, 0, 0)), lightlike = islightlike(o, Event(1, 0, 1, 0)),
 spacelike = isspacelike(o, Event(0, 1, 0, 0)))
```

The conformal group of spacetime acts by versors. Besides the Lorentz transformations of
[`STA`](@ref CliffordGeometry.STA) and translations it contains dilations and special conformal
transformations, which preserve lightlike separation (the light cones) but not intervals:

```@example csta
using CliffordGeometry: STA

V = translation(1, 0, 0, 0) * Versor(STA.boost(0.6, 0, 0)) * special_conformal(0.1, 0, 0.2, 0)
p, q = Event(0, 0, 0, 0), Event(1, 0, 1, 0)
V(p), V(q), islightlike(V(p), V(q))
```

## Twistors

Twistors are the spinors of Cl(2,4) (Penrose's twistor space ℂ⁴ with the conformal group
acting as SU(2,2)); see E. Arcaute, A. Lasenby and C. Doran, *Twistors in Geometric Algebra*,
Advances in Applied Clifford Algebras (2008). An event `X` and a twistor `Z` are incident when
`X Z = 0`; the events incident with a null twistor form a light ray:

```@example csta
Z = twistor(o, Event(1, 1, 0, 0))            # the light ray through two lightlike separated events
isnull(Z), incident(Z, Event(3, 3, 0, 0)), lightray(Z)
```

The twistor inner product has signature (2,2) and is preserved by all conformal
transformations. Two null twistors are orthogonal exactly when their light rays meet:

```@example csta
Z2 = twistor(o, Event(1, 0, 1, 0))           # another ray through the origin
Z3 = twistor(Event(0, 0, 0, 1), Event(1, 0, 1, 1))   # a ray that misses the first one
abs(inner(Z, Z2)) < 1e-12, abs(inner(Z, Z3)) > 0.1
```

Conformal transformations act on twistors through the spin representation, compatibly with
their action on events:

```@example csta
W = V(Z)
incident(W, V(o)), inner(W, V(Z3)) ≈ inner(Z, Z3)
```

The components of a twistor refer to a fixed basis of the spin representation; the geometric
statements above (incidence, the inner product, light rays) do not depend on that choice.

## Reference

```@autodocs
Modules = [CliffordGeometry.CSTA]
Order = [:constant, :type, :function]
```
