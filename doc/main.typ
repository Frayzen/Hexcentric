#set document(title: "Hexcentric: outputs reference")
#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(size: 10pt)
#set heading(numbering: "1.1")
#show raw.where(block: false): box.with(fill: luma(240), inset: (x: 2pt), outset: (y: 2pt), radius: 2pt)
#set table(stroke: 0.5pt + luma(180), inset: 5pt)
#show table.cell.where(y: 0): strong

// A table of field values: (value, meaning) pairs.
#let values(..rows) = table(
  columns: (auto, 1fr),
  [Value], [Meaning],
  ..rows.pos().flatten(),
)

// A table of fields: (name, components, description) triples.
#let fields(..rows) = table(
  columns: (auto, auto, 1fr),
  [Field], [Comp.], [Description],
  ..rows.pos().flatten(),
)

// The metrics of a hexahedron, the same fields in `_parametric.pvd` and
// `_heuristic.vtu`.
#let metricFields = (
  ([`jacobian`], [1], [det(d(u, v, w) / dx) at the center, times the voxel volume.]),
  ([`inverted`], [1], [`1` if `jacobian <= 0`.]),
  ([`scaledJacobian`], [1], [Minimum over the 8 corners and the center of det(J) / (|J₀| |J₁| |J₂|), with J = d(u, v, w) / d(ξ, η, ζ), in \[−1, 1\] (`1` for a box, `<= 0` when degenerate); but `1` on the boundary: where a face neighbour is empty, outside the grid or in another primary region.]),
  ([`normalizedDistortion`], [1], [$min_"gauss" det(J) dot V_"ref" \/ V_"elem"$, with the same J at the 8 Gauss points, $V_"ref" = 8$ the volume of the reference hexahedron $[-1, 1]^3$ and $V_"elem"$ the hexahedron's volume in parametric space (the integral of $det(J)$): then mapped to $[0, 1]$ over the whole mesh: (value − min) / (max − min); but `1` on the boundary.]),
  ([`parametricVolume`], [1], [$V_"hex"$: the hexahedron's volume in parametric space (the integral of $det(J)$); they sum to 1 over a primary region.]),
  ([`cutHeuristic`], [1], [The heuristic: $V_"hex" dot$ (`normalizedDistortion` + `scaledJacobian`) / 2, so $V_"hex"$ on the boundary (@next-cut).]),
  ([`smoothedHeuristic`], [1], [Mean of `cutHeuristic` over the voxel and its face neighbours that have one; the start of the next cut and its cluster use it (@next-cut).]),
)

#align(center, text(18pt, weight: "bold")[Hexcentric: outputs reference])
#align(center)[What every exported file contains, and what each field value means.
The steps of the algorithm are in `algorithm.typ`.]

#outline(depth: 2)

= Building

```sh
cmake -B build -G Ninja && cmake --build build --target hexcentric
```

- `-DHEXCENTRIC_SMOOTH_INTERFACES=OFF`: skip the smoothing of the interfaces
  between primary regions (on by default).
- `-DHEXCENTRIC_SKIP_FAILED_CUTS=OFF`: a tried cut whose build fails stops the
  run and writes the failed state in `fail/`, instead of being skipped as
  invalid (skipped by default).
- `-DHEXCENTRIC_BUILD_TESTS=OFF`: do not build the tests (on by default).

= Running

```sh
hexcentric <tet-mesh.vtk|.vtu> [cuts=0] [minVoxelsPerAxis=32] [outputPrefix=out]
```

- `cuts`: number of automatic cuts after the first one.
- `minVoxelsPerAxis`: voxels along the mesh's shortest axis. Voxels are cubes.
- Physical-space outputs are in voxel units: the grid starts at the origin
  and voxels have size 1, so voxel $(i, j, k)$ spans $[i, i+1] times [j, j+1]
  times [k, k+1]$ and grid corners (nodes, edge paths, cuts, skins) are at
  integer coordinates. Voxel centers (the points of `_next_cut.vtu`) are at
  $+0.5$. The input mesh is not exported.
- `outputPrefix`: every file is written as `<prefix>_*.vtu` or `<prefix>_*.pvd`.
  A `.pvd` collection keeps its parts in `<prefix>_<name>/<prefix>_<name>_<i>.vtu`.
- If a run fails (a cut leaves no valid primary regions, or any other
  error), the files of the last valid state are still written, the failing
  cut(s) are printed, and the state with them applied anyway is written in a
  `fail/` directory next to the outputs, as `fail/<name>_*` for a prefix
  `<dir>/<name>`: voxels, dual regions, cuts, and whatever of the primary
  regions, nodes, edges and skins was built before the failure. A skin patch
  whose side could not be found has `side` = -1. No parametric files there.

The first cut goes along X, Y and Z through the center of the largest filled
box. Each automatic cut then starts from the cluster of lowest scaled
Jacobian where it crosses into a second dual region, and goes halfway to the
furthest boundary, along whichever of X, Y and Z leaves the highest average
scaled Jacobian (@next-cut). The run ends by printing
`AVERAGE SCALED JACOBIAN : <value>`.

= Conventions <conventions>

These encodings are shared by several fields.

== Axes

#values(
  ([`0`], [X]),
  ([`1`], [Y]),
  ([`2`], [Z]),
)

== Directions and box sides <sides>

Used by `side` (skins) and, as bits, by `cutFaces`: `2 * axis + (dir > 0)`.

#values(
  ([`0`], [X− (low X side)]),
  ([`1`], [X+]),
  ([`2`], [Y−]),
  ([`3`], [Y+]),
  ([`4`], [Z−]),
  ([`5`], [Z+]),
)

== Box corners <corners>

The 8 dual regions of a primary region sit at the corners of a box, numbered
`dx + 2 dy + 4 dz`, where `d = 0` is the low side of the axis and `d = 1` the
high side. Corner `c + 2^a` is the child of corner `c` along axis `a`.

#values(
  ([`0`], [(0, 0, 0)]), ([`1`], [(1, 0, 0)]),
  ([`2`], [(0, 1, 0)]), ([`3`], [(1, 1, 0)]),
  ([`4`], [(0, 0, 1)]), ([`5`], [(1, 0, 1)]),
  ([`6`], [(0, 1, 1)]), ([`7`], [(1, 1, 1)]),
)

== Missing values

`-1` means "none": an empty cell, or a voxel in no primary region, or a value
not computed (for example primary fields when the primary regions failed).
Voxels claimed by no box are flooded into the primary regions around them, so
a voxel is in no primary region only when there are none, or when no primary
region can reach it.

= Voxel files

`_voxels.vtu` holds every voxel. `_dual.pvd` and `_primary.pvd` hold one part
per dual or primary region, with the same fields (plus `region`, the part's
index).

#fields(
  ([`voxelId`], [1], [Id of the voxel in the mesh.]),
  ([`cell`], [3], [Grid cell (i, j, k).]),
  ([`cutFaces`], [1], [Bit mask of the faces whose link has been cut. Bit `2 * axis + (dir > 0)`, see @sides. Example: `2` (bit 1) = the X+ face is cut.]),
  ([`visibility`], [3], [Per axis: `1` if the voxel is visible along it. A cut normal to an axis makes its cut surface, and every voxel in line with it along that axis up to an empty cell, visible.]),
  ([`canCut`], [3], [Per axis: `1` if a cut normal to it is allowed here: the voxel has a still-linked neighbour one step along +axis, is visible along both other axes, and is more than 1 voxel away from every overlapping cut normal to it.]),
  ([`boundaryDistance`], [6], [Filled voxels between this voxel and the boundary, per direction, in the order of @sides.]),
  ([`boundaryDepth`], [1], [Depth along the axes (@depth).]),
  ([`boundaryManhattan`], [1], [Manhattan distance to the nearest boundary (@depth).]),
  ([`dual`], [1], [Index of the voxel's dual region.]),
  ([`dualVoxels`], [1], [Voxel count of that dual region.]),
  ([`dualNeighbours`], [1], [Dual regions sharing a face with it.]),
  ([`dualParents`], [3], [Per axis: dual regions across a cut on its low side.]),
  ([`dualChildren`], [3], [Per axis: dual regions across a cut on its high side.]),
  ([`dualNode`], [3], [World position of the dual region's node.]),
  ([`dualNodeCorner`], [3], [Grid corner of that node.]),
  ([`dualTarget`], [3], [Target $p^*$ of the node, in grid coordinates (@node).]),
  ([`isNode`], [1], [`1` if the voxel has its dual region's node as a corner.]),
  ([`primary`], [1], [Index of the voxel's primary region, or `-1`.]),
  ([`primaryCorner`], [1], [Which corner of its primary region the voxel's dual region is (@corners), or `-1`.]),
)

== Depth <depth>

On each axis, the distance to the nearest boundary is
`min(d−, d+) + 1`, where `d−` and `d+` are the two `boundaryDistance` values on
that axis. `boundaryDepth` is the sum over the 3 axes. `boundaryManhattan` is
the Manhattan distance to the nearest empty cell or the grid's edge (1 next to
the boundary).

These fields are no longer used by the first cut, which goes through the
center of the largest filled box (see `algorithm.typ`).

== Node target <node>

$p^*$: per axis, the middle of the smallest interval holding a node candidate
of every dual region of the region's zone along that axis (regions joined by
box edges along the two other axes). The node is the candidate closest to it,
on the open surface if one is (see `algorithm.typ`, "Dual region
information").

= Before the flood: `_before_flooding.vtu`

Every voxel, with `primary`: the primary region claiming it by the node split
of its dual region (each eighth of a dual region around its node goes to the
box having the region at that corner, extended across the planes of the axes
where the region has no child or no parent), before the flood and the
smoothing;
-1 for an unclaimed voxel. And `dual`, its dual region.

= Cuts: `_cuts.vtu`

One quad per cut face.

#fields(
  ([`cut`], [1], [Index of the cut that made the face (order of the cuts).]),
  ([`axis`], [1], [Axis the cut is normal to.]),
)

= Nodes: `_nodes.vtu`

One point per dual region, at its node.

#fields(
  ([`dual`], [1], [Dual region index.]),
  ([`corner`], [3], [Grid corner of the node.]),
  ([`target`], [3], [Target $p^*$ of the node, in grid coordinates (@node).]),
  ([`parents`], [3], [Per axis: parent count.]),
  ([`children`], [3], [Per axis: child count.]),
  ([`neighbours`], [1], [Neighbouring dual regions.]),
  ([`voxels`], [1], [Voxel count.]),
  ([`primaries`], [1], [Primary regions having this dual region as a corner.]),
)

= Edges: `_edges.vtu`

One polyline per primary edge, along grid edges from one node to another,
then one per internal path (the path between the nodes of an edge shared by
4 boxes, filled around before smoothing).

#fields(
  ([`edge`], [1], [Edge index; for an internal path, the primary edge with the same dual regions, or -1.]),
  ([`axis`], [1], [Axis of the box edge.]),
  ([`dual0`], [1], [Dual region at its start.]),
  ([`dual1`], [1], [Dual region at its end, child of `dual0` along `axis`.]),
  ([`length`], [1], [Grid steps.]),
  ([`primaries`], [1], [Primary regions sharing the edge: 1 on the mesh's surface, up to 4 inside.]),
  ([`kind`], [1], [`0` edge path, `1` internal path.]),
)

= Skins: `_primary_skins.pvd`

One part per primary region: the quads of its skin.

#fields(
  ([`kind`], [1], [What lies beyond the face, see below.]),
  ([`side`], [1], [Box side the quad belongs to (@sides); -1 for a patch whose side could not be found (failed state only).]),
  ([`region`], [1], [Primary region index.]),
)

#values(
  ([`kind = 0`], [Surface: beyond the face is an empty cell or the grid's edge.]),
  ([`kind = 1`], [Interface: beyond the face is another region.]),
)

= Parametric space

`_parametric.pvd` shows each primary region's hexahedra at their parametric
position (u, v, w), in the unit cube moved by the region's `coordinates`, so
that the cubes of neighbouring regions touch and the whole layout reads like
the adjacency graph of the primary regions.

== Point fields

#fields(
  ([`uvw`], [3], [Parametric coordinates, in \[0, 1\].]),
  ([`position`], [3], [World position.]),
  ([`kind`], [1], [What fixed the node's coordinates, see below.]),
)

#values(
  ([`kind = 0`], [Interior: solved in the volume.]),
  ([`kind = 1`], [Surface: on the skin, solved on the surface (or fixed by a side).]),
  ([`kind = 2`], [Edge: on an edge path, spread evenly along the cube's edge.]),
  ([`kind = 3`], [Corner: a dual region's node, at a corner of the cube.]),
)

== Cell fields

#fields(
  ([`voxelId`], [1], [Voxel of the hexahedron.]),
  ([`region`], [1], [Primary region index.]),
  ([`coordinates`], [3], [Integer coordinates of the region in the adjacency graph of the primary regions: B is one step along +a from A when B's low side along a is A's high side (the same 4 dual regions). Separate groups of regions are placed side by side along X.]),
  ..metricFields,
)

= Next cut: `_heuristic.vtu` and `_next_cut.vtu` <next-cut>

How the next automatic step is chosen (`algorithm.typ`, "Choosing the next
cut"): the parametric volume times the mean of the normalized distortion and
the scaled Jacobian (both 1 on the primary regions' boundaries,
`cutHeuristic`), averaged with its face neighbours (`smoothedHeuristic`), then
a cluster grown from its lowest value (the next lowest in the same dual region
while a cluster allows no cut) until it reaches a
second dual region; its barycenter projected onto the faces the two dual
regions share (A); per axis, a cut halfway between A and the furthest
boundary, each tried and undone, keeping the one that leaves the highest
average scaled Jacobian (a cut that fails building is invalid). After any
cut, a dual region left with neither a child nor a parent along an axis is cut
in the middle normal to that axis; if a build fails anywhere, the tried cut
is invalid and skipped.

== `_heuristic.vtu`

Every voxel, as a hexahedron, with the same metrics as `_parametric.pvd`.
`NaN` (`inverted` 0) where the voxel has no hexahedron (no primary region, or
its Cubifier failed).

#fields(
  ([`voxelId`], [1], [Voxel id.]),
  ([`primary`], [1], [Primary region index, or `-1`.]),
  ..metricFields,
  ([`cluster`], [1], [`1` if the voxel is in the next cut's cluster.]),
)

== `_next_cut.vtu`

Points.

#fields(
  ([`role`], [1], [What the point is, see below.]),
  ([`axis`], [1], [On the seeds and boundaries: the axis of that cut (@conventions); `-1` elsewhere.]),
)

#values(
  ([`role = 0`], [The start: the voxel with the lowest `smoothedHeuristic`.]),
  ([`role = 1`], [The seed of a cut: the cut goes between it and the next voxel along `axis`, halfway to the furthest boundary. One per axis, X, Y then Z.]),
  ([`role = 2`], [A voxel of the cluster (one point per voxel); the last one is in the second dual region.]),
  ([`role = 3`], [The cluster's barycenter.]),
  ([`role = 4`], [The barycenter projected onto the faces shared by the two dual regions.]),
  ([`role = 5`], [Per axis, the furthest boundary from the projection (center of the face where the walk stops).]),
)
