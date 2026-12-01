// Minimal unstructured tetrahedral mesh of the unit cube for the FCT tests.
// Boundaries are numbered as in the prism mesh (prism.grd):
//   1: y=0, 2: x=1, 3: y=1, 4: x=0, 5: z=0 (bottom), 6: z=1 (top)
//
// Usage:
//   gmsh -3 cube.geo -o cube.msh
//   ElmerGrid 14 2 cube.msh -autoclean

SetFactory("OpenCASCADE");

Box(1) = {0, 0, 0, 1, 1, 1};

// Coarse mesh: about 200 nodes and 700 tetrahedra
h = 0.2;
Mesh.MeshSizeMin = h;
Mesh.MeshSizeMax = h;
Mesh.ElementOrder = 1;
Mesh.Algorithm3D = 1;      // Delaunay
Mesh.Optimize = 1;

eps = 1.0e-6;
s1() = Surface In BoundingBox{-eps, -eps, -eps, 1+eps,   eps, 1+eps};
s2() = Surface In BoundingBox{1-eps, -eps, -eps, 1+eps, 1+eps, 1+eps};
s3() = Surface In BoundingBox{-eps, 1-eps, -eps, 1+eps, 1+eps, 1+eps};
s4() = Surface In BoundingBox{-eps, -eps, -eps,   eps, 1+eps, 1+eps};
s5() = Surface In BoundingBox{-eps, -eps, -eps, 1+eps, 1+eps,   eps};
s6() = Surface In BoundingBox{-eps, -eps, 1-eps, 1+eps, 1+eps, 1+eps};

Physical Surface(1) = {s1()};
Physical Surface(2) = {s2()};
Physical Surface(3) = {s3()};
Physical Surface(4) = {s4()};
Physical Surface(5) = {s5()};
Physical Surface(6) = {s6()};
Physical Volume(1) = {1};

// Version 2.2 ASCII is read by all versions of ElmerGrid
Mesh.MshFileVersion = 2.2;
