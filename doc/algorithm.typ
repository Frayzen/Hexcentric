#set document(title: "Hexcentric: the algorithm")
#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(size: 10pt)
#set heading(numbering: "1.1")
#set par(justify: true)
#show raw.where(block: false): box.with(fill: luma(240), inset: (x: 2pt), outset: (y: 2pt), radius: 2pt)
#set table(stroke: 0.5pt + luma(180), inset: 5pt)
#show table.cell.where(y: 0): strong

#let note(body) = block(
  fill: luma(245), inset: 8pt, radius: 3pt, width: 100%,
  [*Note.* #body],
)
#let code(path) = text(fill: luma(90), size: 9pt)[(#raw(path))]

#align(center, text(18pt, weight: "bold")[Hexcentric: the algorithm])
#align(center)[Every step, from the tetrahedral mesh to the parametric space of each
primary region. The meaning of each exported field is in `main.typ`.]

#outline(depth: 2)

= Overview

#table(
  columns: (auto, 1fr, auto),
  [Step], [What it does], [Where],
  [1. Voxelize], [Turn the tetrahedral mesh into a grid of cube voxels.], [@load],
  [2. First cut], [Cut along X, Y and Z through the center of the largest filled box: 8 dual regions, 1 primary region.], [@first],
  [3. Cut], [Split dual regions along a plane; update adjacency and visibility.], [@cut],
  [4. Primary regions], [Group dual regions into boxes; give each dual region a node; join nodes by edge paths through the mesh; give the voxels to the boxes (around the nodes and along the paths, at the interfaces, flooding); label skin quads by box side.], [@primary],
  [5. Parametrize], [Map every primary region onto the unit cube (harmonic map); measure its quality.], [@cubifier],
  [6. Choose next cut], [Grow a cluster from the lowest heuristic (parametric volume times the mean of the normalized distortion and the scaled Jacobian, both 1 on the primary regions' boundaries) until it reaches a second dual region; cut halfway between where the two dual regions meet and the furthest boundary, along whichever of X, Y and Z leaves the highest average scaled Jacobian.], [@next],
  [7. Repeat], [Steps 3 to 6, `cuts` times.], [@loop],
  [8. Export], [Write everything as `.vtu` / `.pvd`.], [@export],
)

== Vocabulary

- *Voxel*: a filled cell of the grid, identified by a `VoxelId`. Cells are
  addressed by (i, j, k); grid corners (the vertices of the cells) by integer
  (i, j, k) too, from 0 to the grid size.
- *Link*: two face-neighbouring voxels are linked until a cut separates them.
- *Dual region*: a set of voxels produced by cutting. Dual regions are the
  leaves of a tree rooted at the whole mesh, and partition its voxels.
- *Parent / child*: across a cut normal to axis $a$, the dual region on the low
  side is the parent of the one on the high side, its child, along $a$.
- *Node*: one grid corner per dual region, a corner of the primary regions
  around it.
- *Primary region*: a box of 8 dual regions (one per box corner) around the
  point where three cuts meet, made of a piece of each.
- *Edge path*: a path along grid edges joining the nodes of two neighbouring
  box corners: one of the 12 edges of a box.

= Voxelization <load>
#code("src/VoxelMeshLoader.cpp")

+ Read the tetrahedral mesh (`.vtu`, or legacy `.vtk`). Cells that are not
  tetrahedra are ignored (3D ones with a warning).
+ Voxel size: $h = "shortest extent of the bounding box" / "minVoxelsPerAxis"$.
  Voxels are cubes of side $h$; the grid starts at the bounding box's low
  corner and has $ceil("extent" / h)$ cells along each axis, so the other axes
  may overflow the mesh a little.
+ Fill: for each tetrahedron, every cell whose center lies in its bounding box
  is tested; the cell becomes a voxel if its center is inside the tetrahedron
  (barycentric coordinates $>= -10^(-9)$, so shared faces leave no gaps).

= First cut <first>
#code("src/BoundaryDistance.hpp: largestFilledBox, largestBoxCenter; src/main.cpp")

+ *Largest filled box*: the axis-aligned box of cells, all filled, with the
  most cells. For each top layer $k$, $h(i, j)$ is the number of filled cells
  in the column ending at $k$. For each range $[i_0, i_1]$, the height over
  $j$ is the smallest $h$ in the range, and the best range of $j$ is the
  largest rectangle under that histogram (one pass with a stack). The volume
  is that rectangle times $i_1 - i_0 + 1$; $O(n_x^2 n_y n_z)$. Ties: the first
  found ($k$, then $i_0$, $i_1$, then $j$).
+ *Center*: on each axis, the cell just before the box's middle plane (the
  middle cell for an odd size): $l o + (s - 1) \/ 2$, $s$ the box's size. A cut
  through it (between it and the next cell) splits the box in two halves.
+ Cut along X, Y and Z through it, as one validated transaction (@valid): the
  3 cuts are kept together only if they give a valid dual structure. The box
  being filled, the 8 octants around the center all hold voxels.

The previous choice, the deepest voxel (`deepestVoxel`: largest Manhattan
distance to the boundary among voxels leaving all 8 octants filled), is still
in `BoundaryDistance.hpp` but no longer used.

= Cutting <cut>
#code("VoxelMeshCutter::cut")

A cut takes a seed voxel and an axis $a$. Nothing changes until every check has
passed: a failed cut leaves the cutter as it was.

+ *Checks*: the seed is a voxel and the axis is valid
  (`std::invalid_argument` otherwise).
+ *Cut surface*: a 2D flood from the seed over face neighbours in the plane
  normal to $a$ (the layer of the seed). It follows the mesh's geometry only:
  it crosses dual region boundaries and earlier cuts.
+ *Links to cut*: each surface voxel still linked to its neighbour one step
  along $+a$ loses that link. Links are grouped by dual region (the two voxels
  of a link are always in the same one). No link at all: `CutError`.
+ *Split*: each dual region with links to cut is flooded twice through its
  remaining links, as if the pending links were already cut: once from the
  surface side (low) and once from the other side (high).
  - If a voxel is reached from both sides, the region stays connected around
    the cut: `CutError`, nothing changes.
  - If the two sides do not cover the region (some part is connected to
    neither side), the cut fails too.
+ *Commit*:
  - mark the cut faces on both voxels of each link (`cutFaces`) and add one
    quad per link to the cut surfaces;
  - each split region gets two children, the low side and the high side (a
    side may have several connected parts);
  - dual adjacency: the split regions are removed, and each child's
    neighbours are found from its voxels' face neighbours.
+ *Visibility*: each surface voxel, and every voxel in line with it along $a$
  (both ways, up to an empty cell), becomes visible along $a$.
+ *Primary regions*: rebuilt from the new dual regions (@primary). If that
  fails, the cut is kept, there are no primary regions, and the reason is
  stored (`primaryRegionError()`).

== Valid dual structure <valid>
#code("VoxelMeshCutter::cutValid, dualStructureError")

The dual structure is *valid* when the primary regions can be built and there
is at least one (@primary). Voxels claimed by no box are flooded into the boxes
around them.

`cutValid` applies one or more cuts as a transaction. If a cut fails
(`CutError`), or no primary region can be built from the result, *every* cut
of the call is undone (dual regions, links, visibility, cut surfaces and
primary regions are exactly as before) and the error is thrown. The second
case is `NoPrimaryRegionError`, with an all-capitals message: it is not a
`CutError`, so the automatic loop does not try another axis, and the run stops.
The first cut needs its 3 cuts in one call: one cut alone closes no box.
Automatic cuts are validated one at a time.

A cut that adds no box is, for now, kept: e.g. a cut beside a missing corner
of the mesh (B6), whose plane only reaches the 3 dual regions that have
material there; their voxels belong to no box and are flooded into the
existing one.

`cut` itself does not check validity (it is the building block; tests use it
to build intermediate states).

== Missing cuts

After the planned cut(s) of `cutValid`/`tryCuts`, except the first cuts (none
before them), a dual region with neither a child nor a parent along an axis
(no neighbour across a cut on either side) gets a cut along that axis in the
middle of its bounding box: through a voxel of the layer just below the
middle that is still linked along $+a$. This repeats until no region lacks
one, each region and axis tried once (skipped if there is no such voxel or
the cut fails). These cuts skip `canCut`.

== When a cut is allowed <allowed>

`canCut(voxel, a)` is true when the voxel has a neighbour one step along $+a$,
still linked to it (the link the cut would separate), and the voxel is visible
along both other axes: it "sees" a cut of each other axis. A voxel is visible
along $b$ when a straight line of voxels along $b$ joins it to a cut normal
to $b$: after each cut, from every voxel of its surface (the 2D flood), the
voxels in line with it along the cut's axis are marked, both ways, up to the
mesh's boundary (through other cuts). Against every other cut normal to $a$: if both are on the
same plane (a cut's seed's coordinate along $a$ plus 1), their footprints
(the cells of the 2D flood whose link along $+a$ is still there, seen along
$a$) must not share a cell. Cuts on distinct planes, or on the same plane
without overlapping, are allowed. The first cut does not use
it (nothing is visible yet), nor do missing cuts; the planned cuts do.

= Primary regions <primary>
#code("VoxelMeshCutter::computePrimaryRegions, src/PrimaryRegions.cpp")

All-or-nothing: if any step throws `PrimaryRegionError`, the previous primary
regions are kept (when called directly) or left empty (after a cut).

== Dual region information
#code("VoxelMeshCutter::dualInfo, src/PrimaryRegions.cpp")

For each dual region:

+ *Bounding box* $[l o, h i)$ of its voxels, and its middle (rounded down).
+ *Parents and children* per axis: the dual regions across a voxel face on the
  low side (parents) and on the high side (children).

Nodes are placed once the boxes are known (below):

+ *Polycube corner pattern* $O(c)$: the boxes having the region as a corner
  fill some of the 8 octants around its node (the box with the region at
  corner $k$ is in octant $7 - k$); the others are outside the polycube.
+ *Vertex pattern* $O(v)$: for every corner $v$ of the region's voxels, which
  of the 8 voxels around $v$ belong to the mesh (to any dual region; cells
  outside the grid are empty).
+ *Similarity*: $s_c (v)$, the number of octants on which $O(v)$ and $O(c)$
  agree (0 to 8). Unlike face labels, it tells a concave corner from a
  convex one with the same faces (a lone voxel's tip from a valley).
+ *Candidates* $C(R)$: the vertices with the highest similarity. An
  internal region (a child and a parent along every axis) does not admit
  vertices on its own boundary: all 8 voxels around a candidate are in the
  region (none left: error).
+ *Zones*: along an axis $a$, the regions joined by box edges along the two
  other axes share their polycube coordinate on $a$: they form a zone $Z_a$
  (a region in no box is a zone of its own). $m(Z_a)$ is the middle of the
  smallest interval holding, along $a$, a candidate of every boundary region
  of the zone (some child or parent missing; internal regions do not count,
  and a zone of internal regions only takes the middle of its bounding box): the candidates are sorted along $a$, and the right end of the interval
  follows its left end (two pointers) as the left end moves over every
  coordinate in increasing order. Of several smallest intervals, the one
  whose midpoint is closest to the middle of the bounding box of the zone's
  regions along $a$ (then the first). The zone's box, not each region's, so
  that all its regions get the same $m(Z_a)$.
+ *Target* $p^* = (m(Z_x), m(Z_y), m(Z_z))$ from the region's three zones.
+ *Node*: the candidate on the mesh's open surface (one of the 8 cells
  around it empty or outside the grid) closest to $p^*$; if no candidate is
  on it, the closest candidate. Internal regions have no candidate on it,
  so they take the closest candidate.
+ *Averaging*: 2 times, $m(Z_a)$ of each zone is replaced by the mean
  coordinate along $a$ of the nodes of its boundary regions, and each
  boundary region's node is chosen again from the new $p^*$. The last node
  is kept. Internal regions keep the node from the first targets.

== Boxes

A dual region $R$ with a child along each axis ($A$ along X, $B$ along Y, $C$
along Z) forms a box when the children close up: $A$ and $B$ share a child
$A B$ (Y of $A$, X of $B$), $A$ and $C$ share $A C$, $B$ and $C$ share
$B C$, and $A B$, $A C$, $B C$ share a child $A B C$. Every such box of 8
*distinct* dual regions is a primary region, with corners numbered
$d_x + 2 d_y + 4 d_z$ ($d = 0$ low side, $d = 1$ high side):
$R = 0$, $A = 1$, $B = 2$, $A B = 3$, $C = 4$, $A C = 5$, $B C = 6$, $A B C = 7$.

*Claims*: each dual region can be at most once each corner. Two boxes claiming
the same corner of the same dual region: error.

== Nodes

The nodes computed with the dual information (above).

== Edge paths

Traced before the voxels are given to the boxes, through the mesh itself.

+ Each pair of neighbouring box corners (12 per box) is a primary edge,
  shared by every box having the same two dual regions as neighbouring
  corners along the same axis (1 box on the mesh's surface, up to 4 inside).
+ Its path is a cheapest path over grid corners (6 neighbours each) from the
  node of the lower dual region to the node of the upper one. There are 2
  kinds:
  - *Internal* (one of its nodes is internal: its dual region has a child
    and a parent along every axis): along grid edges on or inside the mesh
    (at least one of the 4 voxels around them); every move costs 1; a move
    inside the mesh (all 4 cells voxels) and not in the edge's direction
    ($+a$) may not follow another such move, so inside, every second move
    at least goes along the edge (Dijkstra over (corner, whether the last
    move was such a move)).
  - *Boundary* (the others): along grid edges on the mesh's boundary (1 to 3
    of the 4 cells around them voxels). $C(E)$: the normals of the
    polycube's faces along the edge (between a quadrant around it with a box
    and one without, towards the empty one); $C(e)$: the same for the
    mesh's boundary quads at a grid edge $e$. A move along $e$ costs
    $d(e) + |C(E)| - |C(e) inter C(E)| + |C(e) without C(E)|$, $d(e)$ the
    distance from the middle of $e$ to the line through the two nodes: plus 1
    for each normal of the polycube's faces along the edge missing from the
    mesh's surface there, and 1 for each normal of the mesh's surface there
    that is not one of them.
+ *Order*: the edges with an internal node (its dual region has a child
  and a parent along every axis) are traced first, then the others; each
  group from the shortest to the longest, by the Euclidean distance between
  their nodes (ties: creation order).
+ *No reuse*: a boundary path goes through no surface grid corner (on the
  mesh's open surface) of a path traced before it, but its own two nodes.
  Internal paths have no such restriction.
+ *Pre-allocated steps*: at a node, each edge goes in a signed parametric
  direction ($+a$ at its lower node, $-a$ at its upper node, $a$ its axis).
  If the path may take the grid step from the node in that direction (see
  its kind above), it and the grid corner it reaches are pre-allocated for that edge: its
  path starts (ends) by that step, and no other path goes through that
  corner (error if it is already taken or pre-allocated for another edge).
  Otherwise the path starts (ends) by any step in a direction of none of the
  node's edges. All the edges count, traced yet or not.
+ No path: error. Two nodes at the same corner: error.

== Voxels around the nodes and along the edges

The voxels go to the boxes in 3 steps; each step only fills the voxels the
steps before it left. First, in this order:

+ *Nodes*: around each node, the voxel in the octant of each box having the
  node's dual region as a corner (the box at corner $k$ takes the voxel at
  $"node" - k$ bitwise) goes to that box, even if it is in another dual
  region.
+ *Edges*: along each path, at every step going in the edge's direction
  ($+a$, from the lower node to the upper one), the 4 voxels around the
  step's grid edge go to the boxes sharing the edge by quadrant around it
  (their side along the two other axes): the pattern of its up to 4 primary
  regions. Steps in any other direction fill nothing.

Later writes win within this step. These voxels alone are exported as
`_boundary_assigned.vtu`.

== Voxels: interfaces (second step)
#code("src/PrimaryRegions.cpp: assignInterfaces")

For every side shared by two boxes ($A$ below $B$ along an axis $a$):

+ *Surface*: the 4 nodes of the side form a quad, split into 2 triangles
  along the diagonal giving the smallest total area.
+ *Voxels*: each voxel the nodes and paths left whose cube a triangle
  crosses (separating axis test) goes to $A$ if its center is below the
  triangle's plane along $a$, else to $B$; its neighbour above along $a$
  (given to $A$) or below (given to $B$) then goes to the other box. A voxel
  already in a box, or touching a node or a grid corner of an edge path (one
  of its 8 corners), is left out.

The result is exported as `_interfaces.vtu`.

== Leftovers: flooding (third step)

The voxels still in no box are flooded from the others, breadth first over
face neighbours, from all of them at once (in voxel order), so that every
primary region grows evenly. The result, the final primary regions, is
exported as `_after_flooding.vtu`. Only voxels no primary
region can reach (a separate part of the mesh) stay in none.

== Skin sides

Each primary region's skin (its boundary quads, see `MeshRegionBoundaries`) is
split into patches by its 12 edge paths: a flood over skin quads sharing an
edge, never crossing a grid edge of a path, nor between two quads with
opposite normals (same axis, opposite signs), nor between two sides of one
voxel when the voxel one step along each of their normals is in the region:
then the region only touches itself through that edge, and the two quads are
not neighbours on its surface. Each box edge has the axis along
which its two nodes are adjacent. A patch's normal is along the one axis
missing among the axes of the edges bordering it, towards the end of the box
(low or high along that axis) all of those edges are on.

A patch bordered by edges along all 3 axes or fewer than 2, or by edges at
both ends of the box along its normal axis, never happens: it throws
`std::logic_error` and the run stops.

== Primary region coordinates
#code("VoxelMeshCutter::primaryRegionCoordinates")

Region $B$ is one step along $+a$ from region $A$ when $B$'s low side along
$a$ has the same 4 dual regions as $A$'s high side. Coordinates spread breadth
first from the first region of each connected group at (0, 0, 0); groups are
placed side by side along X. Used to lay out the parametric cubes.

= Parametrization <cubifier>
#code("src/Cubifier.cpp")

Each primary region is mapped onto the unit cube $[0, 1]^3$: every node of its
voxels (grid corners) gets coordinates $(u, v, w)$. Constraints are applied in
the order below; a constraint on a coordinate already fixed is ignored, and
counted as a *conflict* if it disagrees.

+ *Hexahedral mesh*: one hexahedron per voxel, nodes shared through grid
  corners.
+ *Corners*: the node of the dual region at box corner $c$ goes to cube corner
  `(c & 1, (c >> 1) & 1, (c >> 2) & 1)`.
+ *Edges*: the nodes along edge path $k$ are spread evenly along the matching
  cube edge (only the coordinate along the edge's axis varies, from 0 to 1).
+ *Sides*: every node of a skin quad of side $2 a + s$ gets coordinate $a$
  equal to $s$.
+ *Surface*: each coordinate still free on the skin is harmonic over the skin
  quads: Q1 Laplacian on unit squares (stiffness $2/3$ on the diagonal, $-1/6$
  between edge neighbours, $-1/3$ across), solved for the free nodes with
  conjugate gradients (incomplete Cholesky).
+ *Volume*: with the whole surface fixed, each coordinate is harmonic in the
  volume: Q1 hexahedral Laplacian (2 × 2 × 2 Gauss points), same solver. A
  node connected to no constraint: error.

== Quality

Per hexahedron:

- `jacobian`: $det(partial (u, v, w) \/ partial x)$ at the center, times the
  voxel volume. $<= 0$: inverted.
- `scaledJacobian`: with $J = partial (u, v, w) \/ partial (xi, eta, zeta)$,
  the minimum over the 8 corners and the center of
  $det J \/ (|J_0| |J_1| |J_2|)$. 1 for a box.
- `distortion`: $det(partial (u, v, w) \/ partial x)$ at each of the 8 Gauss
  points; `normalizedDistortion` divides by the largest value of the region.

== Cut heuristic

The old per-hexahedron `cutHeuristic` (scaled Jacobian plus normalized
distortion over a center scaling) is still computed and exported with the
parametrization under that name, but the next cut no longer uses it: the
heuristic is the voxel field `cutHeuristic` of `_heuristic.vtu`, see @next.

= Choosing the next cut <next>
#code("src/CutPlanner.cpp")

+ *Scaled Jacobian*: per voxel, the `scaledJacobian` of its hexahedron
  (@cubifier): $min_("nodes" + "center") det(J) \/ (|J_0| |J_1| |J_2|)$,
  $J = partial (u, v, w) \/ partial (xi, eta, zeta)$. Voxels without one (no
  primary region, or a failed Cubifier) take no part.
+ *Normalized distortion*: $min_"gauss" det(J) dot 8 \/ V_"hex"$, $V_"hex"$
  the hexahedron's volume in parametric space.
+ *Boundary set to 1*: a voxel with a face neighbour that is empty, outside
  the grid or in another primary region gets 1 for both (exported as
  `scaledJacobian` and `normalizedDistortion`). There the skin's staircases
  spoil them whatever the parametrization, and would otherwise always win.
+ *Heuristic*: $V_"hex" dot ("normalizedDistortion" + "scaledJacobian") \/ 2$,
  both with the boundary set to 1, so $V_"hex"$ on the boundary
  (`cutHeuristic`). $V_"hex"$ is the hexahedron's volume in parametric space
  (the integral of $det(J)$, exported as `parametricVolume`).
+ *Smoothed heuristic*: per voxel, the mean of its `cutHeuristic` and those
  of its face neighbours that have one (`smoothedHeuristic`).
+ *Start*: the voxel with the lowest `smoothedHeuristic` over all primary regions
  (ties: lowest voxel id).
+ *Cluster*: grown from it through faces, inside its primary region, always
  adding the neighbour with the lowest `smoothedHeuristic`, until it reaches a
  second dual region: the first voxel of another dual region is the last one
  added. If the region is used up first, there is no cut.
+ *A*: the cluster's barycenter (mean of its voxel centers) projected onto
  the plane separating the two dual regions: the nearest center of a face
  between a voxel of the start's dual region and a voxel of the second, so
  that A lies where they actually meet. That face's normal is the
  *separating axis*.
+ *Axes*: all 3, X, Y and Z, the separating axis included. Along it, A is
  on the start's side of the separating face, and the walk across that face
  stops at once (its link is cut).
+ *Furthest boundary*: per axis, walk from A's voxel (the face's voxel on
  the start's side) voxel by voxel along $+a$ and along $-a$, through
  still-linked voxels: the mesh's surface or a cutting plane stops the walk.
  The boundary is the face where it stops; the furthest one from A wins
  (ties: $+a$).
+ *Cut*: normal to the axis, on the grid plane nearest to halfway between A
  and that boundary (on a tie, the plane nearer A),
  kept on a link of the walk so that there is something to cut. An axis whose
  two walks cross no link is left out.
+ *Allowed*: a cut whose seed fails `canCut` (it does not see a cut of each
  other axis, @allowed) is not tried.
+ *Choice*: each axis's cut is tried in turn (`VoxelMeshCutter::tryCuts`):
  the cut is made, the primary regions and their parametrizations are
  rebuilt, the *average scaled Jacobian* is taken, then the cut is undone.
  The average is the mean of the exported `scaledJacobian` (1 on the
  primary regions' boundaries) over every voxel with a hexahedron. The cut
  giving the highest average is kept (ties: first in X, Y, Z order) and made
  with `cutValid`. A cut that does not work (`CutError`) takes no part. A
  cut after which no primary region can be built (`NoPrimaryRegionError`),
  or any other error, stops the run at once: the failure outputs write the
  state with that cut applied in `fail/`. If no axis works: stop.
+ *End*: the run prints the average scaled Jacobian of the final primary
  regions as `AVERAGE SCALED JACOBIAN : <value>`.

The previous finder (`CutFinder`, with its `AxisRule`s) is still in the code
and its tests, but the executable no longer uses it.

= The loop <loop>
#code("src/main.cpp")

+ First cut (@first); parametrize every primary region (@cubifier).
+ Repeat `cuts` times:
  + compute the heuristic and plan the next cut (@next); no voxel with a
    heuristic, or no second dual region reached: stop;
  + try its axes in order with `cutValid` (@valid), keeping the first cut
    that works; none: stop;
  + the cut rebuilds the primary regions (@primary); parametrize them again.
+ A Cubifier that fails on a region is reported; that region is left out of
  the parametric outputs and of the heuristic.

= Export <export>
#code("src/Export.cpp")

Everything is written as `.vtu` (or `.pvd` collections of `.vtu`): voxels with
all per-voxel fields, dual and primary regions, cut surfaces, nodes, edge
paths, primary skins with their sides, the parametric space (cubes laid out by
region coordinates, and the same hexahedra in world space), the heuristic per
voxel and the next cuts. See `main.typ` for every field and value.

= Known limitations

- *Edge paths*: a box edge may have no path on the boundary between its
  primary regions. With validated cuts such a cut is rejected (the structure
  would be invalid).
- When every axis of a candidate is rejected, the loop stops: it does not try
  another cluster yet.
- *Staircase skins*: two skin faces of one hexahedron with the same side give
  a scaled Jacobian of exactly 0.
- A dual region that is not connected cannot be split by a cut that reaches
  only part of it.
