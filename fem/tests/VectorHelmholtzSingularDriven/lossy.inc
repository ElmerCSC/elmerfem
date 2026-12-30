! J = (i omega epsilon - sigma) E with omega = 1.7.
Body Force 1
  Current Density 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "-2.68 * (0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Current Density Im 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "2.05 * (0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Current Density 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "-2.68 * (-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Current Density Im 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "2.05 * (-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Current Density 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "-2.68 * (0.5 - 0.4*tx(0) + 0.2*tx(1))"
  Current Density Im 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "2.05 * (0.5 - 0.4*tx(0) + 0.2*tx(1))"
End
Material 1
  Relative Permittivity = Real 1.5
  Relative Permittivity Im = Real 0.4
  Electric Conductivity = Real 2.0
  Electric Conductivity Im = Real 0.5
  Relative Reluctivity = Real 1.0
End
