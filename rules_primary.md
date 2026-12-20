To find the corners:

- In order to find the node associated with a dual region R, let c be the corresponding corner of the polycube Q. The corner c is incident to a number of faces in Q that are perpendicular to one of the (signed) principal axes: −X,+X,−Y,+Y,−Z,+Z. Let L(c) be the set of face types of all faces incident to c in Q. Now consider a quadrangle q in R. We can also assign a label among {−X,+X,−Y,+Y,−Z,+Z}. Then, for each vertex v, we can similarly define L(v) as the set of all labels of quadrangles incident to v. We now define the similarity sc(v) of v with respect to c: sc(v) = |L(v)∩L(c)| −|L(v) \ L(c)| The candidate set C(R) simply consists of all vertices v in R that achieve the highest similarity score sc(v) over all vertices in R.
- Given a general axis X, we define the loop regions shared by a region R as the set Z_X = {R_i...R_k} of all the region which are accesible by the 2 other axis child or parent adjacency without using an X adjacency. We first compute the smallest interval I such that there exists a vertex v in C(R_i) with x in I for all i in [1, k].
- Now again consider a single loop region R. This loop region must be part of exactly one X-zone Z_x, one Y-zone Z_y, and one Z-zone Z_z. To choose the vertex v on which to place the corner of R, we simply pick the vertex v ∈ C(R) that is on the boundary surface of the voxel mesh and minimizes the Euclidean distance between p(v) and p* = {m(Z_x), m(Z_y), m(Z_z)}.

To find the primary regions:

- for each of the dual regions, the node acts as the "seperator" in each direction. therefore, the dual region is splitted in 8 regions delimited by the 3 cutting planes passing by the node. 
- a primary region exists when 8 dual regions can be found in a 2x2x2 box adjacency way regardless of if they are connected to more other dual regions.
- this primary region takes the subdual region that is associated with it and a flooding algorithm is used in order to distribute the missing voxels. this algorithm ensures that every primary region grows evenly in a balanced way.

To find the edges:

- between each adjacent nodes, we need to find an edge and ensure that this edge exists in every primary region that uses both of the nodes. therefore, we compute the surface intersection of the primary regions as a soup of edges. then, for each edge we associate a boolean value changeDirections which is 1 if the edge is adjacent to edges going to the 2 other directions but the one of the current edge. finally, we associate for each edge a distance d = 1 + changeDirections * 0.001 and we find the shortest path between the nodes using this metric
