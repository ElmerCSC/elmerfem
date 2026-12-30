! The boundary load is E + n x curl E with curl E = (0.4, 0.8, -0.6).
Boundary Condition 1
  Target Boundaries(1) = 1
  Electric Robin Coefficient = Real 1.0
  E re {n} = Real 0.0
  E im {n} = Real 0.0
  Magnetic Boundary Load 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Magnetic Boundary Load 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.6) + (-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Magnetic Boundary Load 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.8) + (0.5 - 0.4*tx(0) + 0.2*tx(1))"
End
Boundary Condition 2
  Target Boundaries(1) = 2
  Electric Robin Coefficient = Real 1.0
  E re {n} = Real 0.0
  E im {n} = Real 0.0
  Magnetic Boundary Load 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Magnetic Boundary Load 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.6) + (-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Magnetic Boundary Load 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.8) + (0.5 - 0.4*tx(0) + 0.2*tx(1))"
End
Boundary Condition 3
  Target Boundaries(1) = 3
  Electric Robin Coefficient = Real 1.0
  E re {n} = Real 0.0
  E im {n} = Real 0.0
  Magnetic Boundary Load 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.6) + (0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Magnetic Boundary Load 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Magnetic Boundary Load 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.4) + (0.5 - 0.4*tx(0) + 0.2*tx(1))"
End
Boundary Condition 4
  Target Boundaries(1) = 4
  Electric Robin Coefficient = Real 1.0
  E re {n} = Real 0.0
  E im {n} = Real 0.0
  Magnetic Boundary Load 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.6) + (0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Magnetic Boundary Load 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Magnetic Boundary Load 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.4) + (0.5 - 0.4*tx(0) + 0.2*tx(1))"
End
Boundary Condition 5
  Target Boundaries(1) = 5
  Electric Robin Coefficient = Real 1.0
  E re {n} = Real 0.0
  E im {n} = Real 0.0
  Magnetic Boundary Load 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.8) + (0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Magnetic Boundary Load 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.4) + (-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Magnetic Boundary Load 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.5 - 0.4*tx(0) + 0.2*tx(1))"
End
Boundary Condition 6
  Target Boundaries(1) = 6
  Electric Robin Coefficient = Real 1.0
  E re {n} = Real 0.0
  E im {n} = Real 0.0
  Magnetic Boundary Load 1 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.8) + (0.3 + 0.3*tx(1) + 0.4*tx(2))"
  Magnetic Boundary Load 2 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(-0.4) + (-0.2 - 0.3*tx(0) - 0.2*tx(2))"
  Magnetic Boundary Load 3 = Variable Coordinate 1, Coordinate 2, Coordinate 3
    Real MATC "(0.5 - 0.4*tx(0) + 0.2*tx(1))"
End
