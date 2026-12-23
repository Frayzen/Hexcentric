To find the corners:

- In order to find the node associated with a dual region R, let c be the corresponding corner of the polycube Q. The 8 octants around c are either inside Q (filled by a box having R as a corner) or outside. Let O(c) be this pattern of 8 filled/empty octants. Similarly, for each vertex v of R, let O(v) be the pattern of the 8 voxels around v, filled if the voxel belongs to the mesh (to any dual region) and empty otherwise. 
- We now define the similarity as sc(v) = 2 × (octants where O(v) and O(c) agree) − (octants filled in O(c) but empty in O(v)).
- The candidate set C(R) simply consists of all vertices v in R that achieve the highest similarity score sc(v) over all vertices in R.
- Given a general axis X, we define the loop regions shared by a region R as the set Z_X = {R_i...R_k} of all the region which are accesible by the 2 other axis child or parent adjacency without using an X adjacency. We first compute the smallest interval I such that there exists a vertex v in C(R_i) with x in I for all i in [1, k]. Let m(Z_X) be the midpoint of the interval I. If several equal-size intervals exists, we will prefer the one having m(Z_X) closest from the middle of the bounding box of the region.
- Now again consider a single loop region R. This loop region must be part of exactly one X-zone Z_x, one Y-zone Z_y, and one Z-zone Z_z. 
- To choose the vertex v on which to place the corner of R, we simply pick the vertex v ∈ C(R) that is on the boundary surface of the voxel mesh and minimizes the Euclidean distance between p(v) and p* = {m(Z_x), m(Z_y), m(Z_z)}. if none of the voxel are on the surface, the candidate closest  from p* is chosen.

To find the primary regions:

- for each of the dual regions, the node acts as the "seperator" in each direction. therefore, the dual region is splitted in 8 regions delimited by the 3 cutting planes passing by the node. 
- a primary region exists when 8 dual regions can be found in a 2x2x2 box adjacency way regardless of if they are connected to more other dual regions.
- this primary region takes one eighth (an octant) of the region (based on the position of the dual region in the box) and is then extended depending on the amount of axis missing a child OR a parent.
    * if it has 1, the octant is extended in the direction of the missing axis 
    * if it has 2, it fills the whole region group in the direction of those axis
    * if it has 3, it fills the whole region
- the voxels claimed by a primary region (its octants, extended, plus the voxels around its internal nodes) must be connected (face adjacency). if they are not, only the largest connected part is kept; the voxels of the other parts are left unassigned and distributed by the flooding like any other missing voxel.
- a flooding algorithm is used in order to distribute the missing voxels. this algorithm ensures that every primary region grows evenly in a balanced way.
- then, we compute a shortest path between the internal nodes (the nodes sharing 4 primary regions). the path has to go in the parametric edge direction every second step and must start and end using that direction from both nodes. the path can only use the edges that are adjacent to 4 voxels. then, for every edge going in the parametric edge direction, we assign to surrounding "flat" octants (the dual slice divided in 4 by the edge) the associated octants primary region on each corner. the voxels adjacent to the edge are required to be assigned regardless of their dual region. 
please export those path in the edges with a specific tag.

To smooth out primary region's interfaces:
- we consider the 4 interface nodes of region A and of region B and we decompose this quad in 2 triangles among the 2 possibilities by chosing the decomposition that minimizes the overall surface. 
- an interface voxel is assumed "swappable" if the distance from its barycenter to the triangular surface is higher than 1 voxel length.
- we swap voxels as long as we have some candidate. after swapping a voxel, we update the queues by adding the potential neighbours of the swapped voxels and we repeat. 
Some edge cases:
    * around each internal node (nodes with having a child and a parent for each axis), the voxel in each box's octant belongs to that box's primary region, even if it is in another dual region. These voxels are set before flooding and are never swapped. If two nodes claim the same voxel for different primary regions, it is an error.
    * [voxels a primary node] are never considered candidates.
    * [voxels assigned by an internal edge] are never considered candidates.
    * swap is forbidden if, after it, two voxels of the same primary region touch only along a grid edge (the 2 other voxels around that edge belong to other primary regions or are empty).

Then, we have to move the nodes that are not on the interface of their primary region to the closest node that is.

To find the edges (or paths):

- between each adjacent nodes, we need to find an edge and ensure that this edge exists in every primary region that uses both of the nodes. therefore, we compute the surface intersection of the primary regions using both of the nodes as a quad mesh.
- the path are computed sequentially starting with the internal ones (the one shared by 4 primary regions) and then the boundary. We compute them from the shortest to the longest using the Euclidean distance between the nodes as a proxy.
- if another path on the node goes in a specific signed direction in the parametric space (X+, X-, Y+, Y-, Z+, Z-), another path cannot exit nor enter the node using this direction (it is reserved for the specified path). in other words, both the edge and the corner in the direction of each existing edge are pre-allocated for the specified edges and they are required to start (or end) by the said edge. the edges that do would like to take a direction that doesnt existed are assigned another edge that works for them (i.e. is on the intersection of all primary regions sharing that edge).
- a boundary path may not reuse a surface corner already taken by another boundary path
- the path is computed using a shortest path algorithm between the node where each edge has a distance 1 with bonuses acting as "reducers" of the cost.
    * the edges considered "sharp" (the one between quads with disctinct normals) in at least one primary region have a reducer of 0.2
    * the edges on the boundary of the voxel mesh have a reducer of 0.5

To find the faces:
- the faces can be found by flood filling each boundary surfaces of each primary regions without crossing the edges.
- each edge is associated with an axis the direction of adjacency of the two underlying nodes). the normal to the face is associated with the edge's axis that is not surrounding the face (i.e is missing).
- the direction of the normal of the face can be deduced from the connectivity of the edges 
- two boundary quads are neighbours only if:
    * they share an edge
    * they do not have opposite signed normal.
    * if they have different unsigned normal and share the same voxel, the diagonal voxel needs to be empty or belong to a different primary region.
    * if they have different unsigned normal and belong to two diagonal voxels (they go around one of the 2 other cells of the edge), that cell must belong to another primary region (not be empty).

