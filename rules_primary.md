To find the corners:
We first find the corners of the boudnary (a region with at least one missing children or parents) regions:
- in order to find the node associated with a dual region R, let c be the corresponding corner of the polycube Q. The 8 octants around c are either inside Q (filled by a box having R as a corner) or outside. Let O(c) be this pattern of 8 filled/empty octants. Similarly, for each vertex v of R, let O(v) be the pattern of the 8 voxels around v, filled if the voxel belongs to the mesh (to any dual region) and empty otherwise. We now define the similarity sc(v) of v with respect to c as the number of octants on which O(v) and O(c) agree (from 0 to 8). The candidate set C(R) simply consists of all vertices v in R that achieve the highest similarity score sc(v) over all vertices in R.
We will proceed by steps:
1. given a general axis X, we define the loop regions shared by a region R as the set Z_X = {R_i...R_k} of all the boundary region which are accesible by the 2 other axis child or parent adjacency without using an X adjacency. We first compute the smallest interval I such that there exists a vertex v in C(R_i) with x in I for all i in [1, k]. Let m(Z_X) be the midpoint of the interval I. If several equal-size intervals exists, we will prefer the one having m(Z_X) closest from the middle of the bounding box of the region.
2. Now again consider a single loop region R. This loop region must be part of exactly one X-zone Z_x, one Y-zone Z_y, and one Z-zone Z_z. 
3. To choose the vertex v on which to place the corner of R, we simply pick the vertex v ∈ C(R) that is on the boundary surface of the voxel mesh and minimizes the Euclidean distance between p(v) and p* = {m(Z_x), m(Z_y), m(Z_z)}. if none of the voxel are on the surface, the candidate closest from p* is chosen.
Finally, we repeatedly average for each zone the found candidate and we update m(Z_X) before reapplying step 3. This step is done 2 times.

Then we find the corners of the internal (a region with children and parents for every axis) regions
- those region are treated after the boundary regions.
- for every region in depth order (the one closer to the surface first), we compute p* by using the zone Z_x,Z_y and Z_z that the internal region belongs to.
- the candidate closest to p* is chosen
- internal region's boundary nodes are never considered candidates to be a corner.

To find the edges (or paths):
- between each adjacent nodes, we need to find an edge
- the path are computed sequentially starting with the ones involving internal nodes first and the other ones after. the order of the path tracing is from the shortest to the longest using the Euclidean distance between the nodes as a proxy.
- if another path on the node goes in a specific signed direction in the parametric space (X+, X-, Y+, Y-, Z+, Z-), another path cannot exit nor enter the node using this direction (it is reserved for the specified path). in other words, both the edge and the corner in the direction of each existing edge are pre-allocated for the specified edges and they are required to start (or end) by the said edge. the edges that would like to take a direction that doesnt existed are assigned another edge that works for them (i.e. is on the intersection of all primary regions sharing that edge).
the path is computed using a shortest path algorithm between the node where each edge e has a given distance. there is 2 kind of paths:
- internal paths are the ones involving at least one internal node (when the dual region has no missing child nor missing parent):
    * a path travelling internally (not on the boundary) MUST travel in the parametric direction of the edge every second move
    * the edges are all considered having a distance of 1
- boundary paths associated with a primary edge E, the list of the parametric surfaces' normals adjacent to E is given as C(E). 
    * a path may not reuse a surface corner already taken by another path
    * the edges are all considered having a distance of dist(bary(e), line(node1, node2)) + |C(E)| - |C(e)nC(E)| + |C(e)\C(E)|.

To find the primary regions:
- a primary region exists when 8 dual regions can be found in a 2x2x2 box adjacency way regardless of if they are connected to more other dual regions.
- for each of the dual regions, the node acts as the "seperator" in each direction. therefore, the dual region is splitted in 8 regions delimited by the 3 cutting planes passing by the node. 
Each of the following step is done in order while a later step cannot modify what a previous step has achieved:
1. We fill around the paths and corners found
    - the corners fill their surroundings following the octant associate with each.
    - the paths are filled from one node to another by repeating the pattern of the 4 primary region at every used edge going to the same direction as the mapped parametric edge.
    - after that, please export it as out_boundary_assigned
2. we consider the 4 nodes of the interface (of normal X) of region A and of region B and we decompose this quad in 2 triangles among the 2 possibilities by chosing the decomposition that minimizes the overall surface. 
    - then, for each for each of the voxels matching intersecting one of the triangle making up the interface, we assign it to one of the two primary region
    - if the barycenter of the voxel has a X coordinate lower that the triangle, it is assigned to the lower region, otherwise the higher
    - when associating a lower (higher) region's voxel. if a voxel exist above (under), it is associated to the other region 
    - [voxel touching a primary node] are never considered candidates.
    - [voxel touching a primary edge] are never considered candidates.
    - you can then export this as out_interfaces
3. A flooding algorithm is finally used in order to define the missing voxels. 
    - this algorithm ensures that every primary region grows evenly in a balanced way.
    - you can then export this as out_after_flooding

To find the faces:
- the faces can be found by flood filling each boundary surfaces of each smooth primary regions without crossing the primary edges.
- during the flood fill, one can go from one quad to another if:
    * they share an edge 
    * do not have opposite normal's sign while having identical normal's axis
    * when taking a stip toward the first quad's normal then second quad's normal, the voxel is empty.
    <!-- the two last rules are to avoid "cube with diagonal missing corner" traversal --> 
- each edge is associated with an axis the direction of adjacency of the two underlying nodes). the normal to the face is associated with the edge's axis that is not surrounding the face (i.e is missing).
- the direction of the normal of the face can be deduced from the connectivity of the edges 


If at any point, an operation fails, please create a fail/ folder and output everything as it was right before the failing operation.
