# Generates bars/: an air box 0<x<10, 0<y<6, 0<z<6 of unit hexahedra with two
# conductor bars 2<x<4 and 6<x<8 (2<y<4) running through it along z.
# Bodies: 1 air, 2 bar a, 3 bar b. Boundaries: 1/2 bar a at z=0/z=6,
# 3/4 bar b at z=0/z=6, 5 the rest of the outer surface.
import os, sys
nx, ny, nz = 10, 6, 6
out = sys.argv[1] if len(sys.argv) > 1 else 'bars'
os.makedirs(out, exist_ok=True)
nid = lambda i, j, k: 1 + i + (nx+1)*(j + (ny+1)*k)
eid = lambda i, j, k: 1 + i + nx*(j + ny*k)
def body(i, j):
    if 2 <= j < 4:
        if 2 <= i < 4: return 2
        if 6 <= i < 8: return 3
    return 1
with open(out+'/mesh.nodes', 'w') as f:
    for k in range(nz+1):
        for j in range(ny+1):
            for i in range(nx+1):
                f.write('%d -1 %g %g %g\n' % (nid(i, j, k), i, j, k))
with open(out+'/mesh.elements', 'w') as f:
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                n = [nid(i,j,k), nid(i+1,j,k), nid(i+1,j+1,k), nid(i,j+1,k),
                     nid(i,j,k+1), nid(i+1,j,k+1), nid(i+1,j+1,k+1), nid(i,j+1,k+1)]
                f.write('%d %d 808 %s\n' % (eid(i,j,k), body(i,j), ' '.join(map(str, n))))
bnd = []
for j in range(ny):
    for i in range(nx):
        b = body(i, j)
        for k, face in ((0, 0), (nz-1, 1)):
            z = k + face
            tag = {2: 1+face, 3: 3+face}.get(b, 5)
            bnd.append((tag, eid(i,j,k), [nid(i,j,z), nid(i+1,j,z), nid(i+1,j+1,z), nid(i,j+1,z)]))
for k in range(nz):
    for i in range(nx):
        for j, y in ((0, 0), (ny-1, ny)):
            bnd.append((5, eid(i,j,k), [nid(i,y,k), nid(i+1,y,k), nid(i+1,y,k+1), nid(i,y,k+1)]))
    for j in range(ny):
        for i, x in ((0, 0), (nx-1, nx)):
            bnd.append((5, eid(i,j,k), [nid(x,j,k), nid(x,j+1,k), nid(x,j+1,k+1), nid(x,j,k+1)]))
with open(out+'/mesh.boundary', 'w') as f:
    for m, (tag, p, n) in enumerate(bnd, 1):
        f.write('%d %d %d 0 404 %s\n' % (m, tag, p, ' '.join(map(str, n))))
ne, nn = nx*ny*nz, (nx+1)*(ny+1)*(nz+1)
with open(out+'/mesh.header', 'w') as f:
    f.write('%d %d %d\n2\n808 %d\n404 %d\n' % (nn, ne, len(bnd), ne, len(bnd)))
