include(test_macros)

# ElmerGrid renumbers nodes. The global IDs must differ from the local order.
file(MAKE_DIRECTORY tinycube)
file(WRITE tinycube/mesh.boundary [=[
1 1 1 0 303 101 102 104
2 1 1 0 303 102 104 108
3 1 2 0 303 101 106 102
4 1 2 0 303 106 102 108
5 1 3 0 303 101 104 103
6 1 3 0 303 104 103 108
7 1 4 0 303 101 103 107
8 1 4 0 303 103 107 108
9 1 5 0 303 101 105 106
10 1 5 0 303 105 106 108
11 1 6 0 303 101 107 105
12 1 6 0 303 107 105 108
]=])
file(WRITE tinycube/mesh.elements [=[
1 1 504 101 102 104 108
2 1 504 101 106 102 108
3 1 504 101 104 103 108
4 1 504 101 103 107 108
5 1 504 101 105 106 108
6 1 504 101 107 105 108
]=])
file(WRITE tinycube/mesh.header [=[
8 6 12
2
303 12
504 6
]=])
file(WRITE tinycube/mesh.nodes [=[
108 -1 1 1 1
103 -1 0 1 0
105 -1 0 0 1
101 -1 0 0 0
107 -1 0 1 1
102 -1 1 0 0
106 -1 1 0 1
104 -1 1 1 0
]=])

RUN_ELMER_TEST()
