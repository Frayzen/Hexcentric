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
  [2. First cut], [Cut along X, Y and Z through the deepest voxel: 8 dual regions, 1 primary region.], [@first],
  [3. Cut], [Split dual regions along a plane; update adjacency and visibility.], [@cut],
  [4. Primary regions], [Group dual regions into boxes; give each dual region a node; join nodes by edge paths; label skin quads by box side.], [@primary],
  [5. Parametrize], [Map every primary region onto the unit cube (harmonic map); measure its quality.], [@cubifier],
  [6. Choose next cut], [Find where the parametrizations are worst and cut there.], [@next],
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
#code("src/BoundaryDistance.hpp, src/main.cpp")

+ *Boundary distances*: for each voxel and each of the 6 directions, the number
  of filled voxels in a straight line before an empty cell or the grid's edge
  (one sweep per direction).
+ *Depth*: on each axis, $min(d_-, d_+) + 1$; the depth is the sum over the 3
  axes. A deep voxel is central along every axis.
+ *Manhattan distance*: the L1 distance to the nearest empty cell or the grid's
  edge (1 next to the boundary), by a breadth-first search from the boundary
  voxels. Unlike the depth (only used to break ties), it sees
  boundaries off the axes, such as a missing corner next to the voxel.
+ *Octant check*: three planes cutting just after voxel (i, j, k) split the grid
  into 8 octants. With a 3D prefix sum of filled cells, each octant's voxel
  count is known in constant time. Only voxels leaving *every* octant
  non-empty qualify: otherwise the first cut could not close a box (e.g. a
  mesh with a missing corner, cut at that corner).
+ The first-cut voxel is the qualifying voxel with the largest Manhattan
  distance (ties: the largest depth, then first in grid order, i, then j,
  then k); if none qualifies, the deepest voxel overall.
+ Cut along X, Y and Z through it, as one validated transaction (@valid): the
  3 cuts are kept together only if they give a valid dual structure.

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

== When a cut is allowed

`canCut(voxel, a)` is true when the voxel has a neighbour one step along $+a$,
still linked to it (the link the cut would separate), and the voxel is visible
along both other axes. The first cut does not use it (nothing is visible yet);
automatic cuts do.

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
+ *Target*, per axis: the middle if it has both a parent and a child (or
  neither), $l o$ (the side away from the child) if it has only a child, $h i$
  (away from the parent) if it has only a parent. So nodes go to the mesh's
  boundary where the region is on it.
+ *Node*: the grid corner of the region's voxels closest to the target, among
  the corners that touch the region on both sides of every axis where it has
  both a parent and a child, in every combination of those sides, and that
  lie on the middle plane of the bounding box on those axes. The region is
  split through its node along those axes (see Voxels below), so it is split
  through the middle of its bounding box, and the node touches every piece.
  Fallbacks: without the middle-plane condition, then the closest corner (the
  node check below reports it).
  Unless the region is *inner* (a parent and a child on every axis), only
  corners on the open surface (one of the 8 cells around is empty or outside
  the grid) are candidates for the first two choices; if its node still ends
  up off the open surface, the primary regions fail, so `cutValid` rejects the
  cut.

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

== Voxels: splitting dual regions

A dual region may be a corner of up to 8 boxes. On each axis where it is the
low corner of some box and the high corner of another, it is split by the plane
through its node: voxels below the plane go to the boxes on its parent side
(where it is the high corner), the others to the boxes on its child side. Each
voxel thus maps to one corner number; it joins the box claiming that corner of
its dual region, if any.

== Leftovers: flooding

With validated cuts (@valid) this never happens: a cut leaving voxels claimed by
no box is rejected. It remains as a safety net for unvalidated cuts.

Some voxels are claimed by no box: a piece of a split region whose combination
of sides no box claims, or a whole dual region that is a corner of no box
(e.g. next to a missing corner of the mesh, a box cannot close). They are
flooded from the claimed voxels, breadth first over face neighbours, from all
claimed voxels at once (in voxel order):

+ first within each dual region: an unclaimed piece joins the box of a
  neighbouring piece of the same region;
+ then across dual regions: a whole uncovered region joins the primary region
  reaching it first.

Only voxels no primary region can reach (a separate part of the mesh) stay in
none. Primary regions next to such leftovers are no longer exact boxes.

== Nodes

The nodes computed with the dual information (above).

== Node check

For every box and every corner: the corner's node must be a corner of one of
the box's voxels. Otherwise: error.

== Edge paths

+ Each pair of neighbouring box corners (12 per box) is a primary edge,
  shared by every box having the same two dual regions as neighbouring
  corners along the same axis (1 box on the mesh's surface, up to 4 inside).
+ Its path is a cheapest path (Dijkstra over grid corners, 6 neighbours each)
  from the node of the lower dual region to the node of the upper one.
+ *Allowed grid edges*: each primary region sharing the edge must own some but
  not all (1 to 3) of the 4 voxels around the grid edge. For an inner edge,
  that is the line where its 4 primary regions meet; on a face, where 2 meet;
  on the surface, the region's own boundary.
+ *Open surface*: unless 4 primary regions share the edge, each grid edge must
  also touch an empty cell (or the grid's edge): the path runs on the mesh's
  open surface. An edge between 4 regions cannot (each owns one of the 4
  cells), and every edge to an inner node (below) is one.
+ *Cost*: 1 per grid edge, or $1 - b$ along a sharp edge of the mesh's surface
  (1 or 3 of the 4 cells around it filled), $b = 0.05$ by default
  (`sharpEdgeBonus`). Among paths of about the same length, the one following
  the creases wins.
+ No path: error. Two nodes at the same corner: error.

== Skin sides

Each primary region's skin (its boundary quads, see `MeshRegionBoundaries`) is
split into patches by its 12 edge paths: a flood over skin quads sharing an
edge, never crossing a grid edge of a path. Each patch gets the box side
(X−, X+, Y−, Y+, Z−, Z+) with the most of its 4 box edges among the edges
bordering the patch; ties go to the side most of the patch's quads face
(their normal's main axis).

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

$ h = N_"mesh" / N_"region" dot ("scaledJacobian" + min "normalizedDistortion") / s $

with $N_"mesh"$ and $N_"region"$ the voxel counts of the mesh and of the
primary region (smaller regions get larger values, so larger regions are cut
first), and $s$ the minimum over the hexahedron's 8 nodes of
$2^(1/n) (u v w (1 - u)(1 - v)(1 - w))^(1 / (6 n))$, $n = 10$. $s$ is 1 at the
cube's center and 0 on its sides ($h = +infinity$ there). Lower is a better
place to cut.

= Choosing the next cut <next>
#code("src/CutFinder.cpp")

+ *Primary region*: the one holding the lowest finite heuristic. The rest
  only looks at it.
+ *Low hexahedra*: those of that region with a finite heuristic in its lowest
  `quantile` (1 % by default), the quantile taken over that region's values
  only.
+ *Clusters*: low voxels connected through faces, inside that region. The
  largest cluster wins (ties: the one holding the lowest voxel id), so the
  whole cluster is in one primary region.
+ *Center voxel*: the cluster's voxel closest to its barycenter (the
  barycenter itself may lie outside the cluster).
+ *Node*: the node of the center voxel's dual region.
+ *Seed*: the voxel holding the cluster's barycenter; none if the
  barycenter is on an empty cell or outside the grid.
+ *Axis seeds*: per axis $a$, where to cut. The seed if `canCut` allows $a$
  there. Otherwise, start from the *surface voxel* (one with a missing face
  neighbour) nearest to the barycenter, and walk the surface ring by ring
  through any touching surface voxel (faces, edges or corners): the first ring
  holding a voxel where `canCut` allows $a$ gives the axis seed, the one of
  them nearest to the barycenter (ties: lowest voxel id). None if the walk
  finds no such voxel.
+ *Stretch*: for each hexahedron of the cluster, $J = partial (u, v, w) \/ partial x$
  at its center; column $a$ is how far the parametric position moves per unit
  of world distance along axis $a$. The stretch of axis $a$ is the mean of the
  length of that column over the cluster (lengths are averaged, not matrices,
  so opposite orientations cannot cancel).
+ *Axes*: those with an axis seed, ordered by an `AxisRule`:
  - `ClusterThinnest`: by increasing size of the cluster's bounding
    box (in voxels), so the cut plane contains the cluster's two longest
    directions: a band of bad hexahedra lies in the cut plane.
  - `CenterDistance`: by decreasing $|"center"_(u v w) - 0.5|$, the
    center voxel's $(u, v, w)$ being the mean of its hexahedron's nodes: the
    axis along which it is furthest from the middle of its primary region's
    cube first.
  - `Distortion`: by increasing stretch, the axis along which the cluster is
    most squeezed (much world space mapped to little parametric space) first.
    A cut normal to it adds a box boundary across it, so each side maps to a
    whole cube again.
  - `Span` (default): with the two walks of `Reach` on each axis, their
    sum, the length of the straight run through the center voxel between
    cuts or boundaries. If either walk is 0 the center voxel touches a cut
    face (or the boundary) normal to the axis: the barycenter lies on that
    cut, and the span is 0. Axes go by decreasing span, so the cut is normal to
    the axis along which the center voxel's run is the longest.
  - `Reach`: from the center voxel, walk voxel by voxel along
    $-a$ and $+a$ until a cut face or the mesh's boundary (as the depth does
    for the first cuts, but cut faces stop the walk too). The reach of axis
    $a$ is the longer of the two walks; axes go by decreasing reach, so the
    cut is normal to the direction in which the cluster's region extends the
    furthest.
  - `ParametricSeparation`: by decreasing
  $|"node"_(u v w) - "cluster"_(u v w)|$. The cluster's $(u, v, w)$ is its
  parametric barycenter: the mean of the centers of its hexahedra (each the
  mean of its nodes), all in the center voxel's primary region. The node's
  $(u, v, w)$ is the corner of that cube given to the center voxel's dual
  region. The first axis is the one separating them most.

  The seed is chosen before the axes; an axis with no axis seed is skipped
  even if it ranks first.

= The loop <loop>
#code("src/main.cpp")

+ First cut (@first); parametrize every primary region (@cubifier).
+ Repeat `cuts` times:
  + choose the next cut (@next); no candidate (no primary region, or only
    infinite heuristics): stop;
  + try its axes in order with `cutValid` (@valid), keeping the first cut that
    succeeds and leaves a valid dual structure; none: stop;
  + the cut rebuilds the primary regions (@primary); parametrize them again.
+ A Cubifier that fails on a region is reported; that region is left out of
  the parametric outputs and of the next cut's search.

= Export <export>
#code("src/Export.cpp")

Everything is written as `.vtu` (or `.pvd` collections of `.vtu`): voxels with
all per-voxel fields, dual and primary regions, cut surfaces, nodes, edge
paths, primary skins with their sides, the parametric space (cubes laid out by
region coordinates, and the same hexahedra in world space), and the next cut
candidate. See `main.typ` for every field and value.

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
