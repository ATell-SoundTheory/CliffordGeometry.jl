module CliffordGeometryRotationsExt

# Conversions from rotors to Rotations.jl types. The other direction needs no extension:
# Rotations.jl rotations are matrices, so `Rotor(r)` uses the rotation-matrix constructors.

using CliffordGeometry: VGA2D, VGA3D
import Rotations

Rotations.QuatRotation(R::VGA3D.Rotor) = Rotations.QuatRotation(VGA3D.quaternion(R)...)
Rotations.RotMatrix(R::VGA3D.Rotor) = Rotations.RotMatrix{3}(VGA3D.rotation_matrix(R))
Rotations.RotMatrix(R::VGA2D.Rotor) = Rotations.RotMatrix{2}(VGA2D.rotation_matrix(R))
Rotations.Angle2d(R::VGA2D.Rotor) = Rotations.Angle2d(angle(R))

end
