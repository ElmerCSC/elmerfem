# Turing pattern

A generic Turing reaction-diffusion system, solved by the user-defined
solver in `Turing.f90`.

The case loads the solver from a shared object, so build it first:

```
elmerf90 -o Turing.so Turing.f90
ElmerSolver turing.sif
```

The mesh is shipped in `square/`. `makeframes` is an ElmerPost script that
saves every timestep of `turing.ep` as a `frameN.ppm` image.
