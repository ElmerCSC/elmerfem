Singular edge enrichment in VectorHelmholtz
==========================================

The six tetrahedra in tinycube.msh share the diagonal from node 1 to node 8.
The line "E 1 8" in singular_features.txt marks that edge for enrichment.
The cube has no physical wedge on the diagonal. This small example tests
assembly and the first positive eigenvalue, not the accuracy of a wedge model.

Solver settings
---------------

Use quadratic first-family Nédélec elements with the Piola transform on a
mesh of four-node tetrahedra. Keep bubbles in the global system and leave
Gradient Basis Functions off. Add these settings to the solver section.

  Singular Edge Basis Order = 1
  Singular Features File = "singular_features.txt"
  Singularity Exponent = Real 0.6666666666666666

The enrichment order can be 1, 2 or 3. Omitting the order disables the
singular functions.

Feature records use global node tags. Write "V i" for a vertex or "E i j"
for an edge. A final number on either record overrides the default exponent
of 2/3. The exponent must lie strictly between zero and one. For example,
"E 1 8 0.5" gives a field proportional to the inverse square root of the
distance to the edge. For a squared tangential trace at this exponent the
surface integral depends on a physical cutoff. Set Surface Participation
Cutoff on the boundary in mesh length units. The default is 1e-9.

Quadrature and checks
---------------------

Singular Quadrature Scheme defaults to "exact", which integrates products
of basis functions by feature class. This case selects "smoothstep" to
exercise the graded Duffy rule. Singular Quadrature Points defaults to 12.

Run ctest -R VectorHelmholtzSingular from the build directory. The refined
cube cases compare the first positive eigenvalue with 2*pi^2. The quadrature
check compares individual integrals with analytic moments and reference values.

Method: Elkin et al., https://arxiv.org/abs/2606.18140
