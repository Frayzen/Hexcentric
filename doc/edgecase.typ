#set document(title: "Hexcentric: edge cases")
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

// One edge case: what the input looks like, what went wrong, what the fix does.
#let case(situation, problem, fix) = {
  set par(justify: false)
  grid(
    columns: (auto, 1fr),
    stroke: 0.5pt + luma(180),
    inset: 5pt,
    [*Situation*], situation,
    [*Problem*], problem,
    [*Fix*], fix,
  )
}

#align(center, text(18pt, weight: "bold")[Hexcentric: edge cases])
#align(center)[Every special case met so far, what exactly went wrong, and how it is
handled now. The algorithm itself is in `algorithm.typ`, the exported fields in
`main.typ`.]

#outline(depth: 1)

#table(
  columns: (auto, 1fr, auto),
  [Edge case], [In short], [Step],
  [Missing corner at the first cut], [The first cut must leave material in all 8 octants.], [First cut],
  [Boundary off the axes], [The first-cut voxel is chosen by Manhattan distance, not by depth along the axes.], [First cut],
  [Cut beside a missing corner (B6)], [A cut reaching only 3 of the 4 dual regions of a box side adds no box.], [Cutting],
  [Node that cannot be on the open surface], [The open surface is a preference for nodes, not a rule.], [Nodes],
  [Edge path inside or on the surface], [Decided by the normals of the two dual regions, not by the number of boxes.], [Edge paths],
  [Surfaces touching at a corner], [A surface path cannot jump between two sheets that only touch at a point.], [Edge paths],
  [Tiny cut cluster], [A grown cluster must hold at least 5% of its primary region's voxels.], [Next cut],
  [Node on its region's cut plane (B6)], [Node candidates must touch the region in every octant its boxes fill.], [Nodes],
  [Crossing edge paths], [Paths avoid each other's corners and the nodes, re-traced up to 3 times.], [Edge paths],
)

= Missing corner at the first cut
#code("src/BoundaryDistance.hpp: FilledCounter, deepestVoxel")

#case(
  [A mesh with a corner missing, e.g. an L-shaped or notched block, where the
  deepest voxel lies such that one of the 8 octants around it is empty.],
  [The first cut (X, Y and Z through one voxel) splits the mesh into 8 dual
  regions, one per octant, and the box needs all 8. With an empty octant there
  are only 7 dual regions, no box closes, and the run has no primary region at
  all.],
  [*Octant check*: with a 3D prefix sum of filled cells, the voxel count of
  each octant is known in constant time. Only voxels leaving every octant
  non-empty may be the first-cut voxel. If none qualifies, the best voxel
  overall, by the same order, is used.],
)

#note[Superseded: the first cut now goes through the center of the largest filled box (`largestFilledBox`), whose 8 octants are filled by construction. `deepestVoxel` is still in the code but unused.]

= Boundary off the axes
#code("src/BoundaryDistance.hpp: manhattanBoundaryDistances, deepestVoxel")

#case(
  [The deepest voxel along the axes sits diagonally next to a missing corner or
  a concave notch.],
  [The depth only looks along the 6 axis directions, so it misses a boundary
  that is close diagonally. The first cut then lands right beside the notch, and
  one octant gets a thin sliver of material: a bad box.],
  [*Manhattan distance*: the L1 distance to the nearest empty cell or the grid's
  edge, by a breadth-first search from the boundary voxels (exact, since a
  shortest staircase path only crosses filled cells). The first-cut voxel is the
  qualifying voxel with the largest Manhattan distance; the depth only breaks
  ties (then grid order).],
)

#note[Superseded: the first cut now goes through the center of the largest filled box (`largestFilledBox`), whose 8 octants are filled by construction. `deepestVoxel` is still in the code but unused.]

= Cut beside a missing corner (B6)
#code("VoxelMeshCutter::cutValid, src/PrimaryRegions.cpp: floodUnclaimedVoxels")

#case(
  [An automatic cut next to a missing corner of the mesh, e.g. an X cut whose
  slab has no voxel in the quadrant where the missing corner is (test
  `ValidCuts.CutLeavingACornerOfNoBoxIsFlooded`).],
  [The cut plane only reaches the 3 dual regions that have material there. The
  box they would form needs its 8th corner in the empty part, so the 3 new
  pieces are a corner of no box: their voxels are claimed by no primary
  region.],
  [Successive fixes:
  - first, `cutValid` rejected any cut that did not add a primary region, and
    undid it;
  - now, the cut is kept: voxels claimed by no box are flooded into the boxes
    around them, first within their own dual region, then across dual regions.
    The structure stays valid, the region next to the corner is just not an
    exact box.
  Only when no primary region can be built at all does `cutValid` undo the cut
  and throw `NoPrimaryRegionError`. It is not a `CutError`, so the automatic
  loop does not try another axis: the run stops, writes the outputs of the last
  valid state, and writes the dual structure with the failing cuts applied
  in the `fail/` directory, to see what went wrong.],
)

= Node that cannot be on the open surface
#code("src/PrimaryRegions.cpp: closestNode")

#case(
  [A dual region that is not inner (it lacks a parent or a child on some axis,
  so it lies on the mesh's boundary) but none of whose corners that touch every
  piece of its split is on the open surface.],
  [Its node should be on the surface, where the region meets the boundary.
  The first version made it a rule: such a node failed the primary regions,
  so every cut producing one was rejected, even when the structure was
  otherwise fine.],
  [The open surface is a preference. For a non-inner region the node choices
  are tried in this order: on the middle planes and on the open surface; on the
  open surface; on the middle planes; touching every piece; the closest corner.
  Inner regions (a parent and a child on every axis) skip the surface
  choices.],
)


#note[Superseded by `rules_primary.md`: nodes now come from the polycube corner labels and zones, and edge paths from the boundary soup (see the last three cases).]

= Edge path inside or on the surface
#code("src/PrimaryRegions.cpp: dualNormal, mayCrossInside, traceEdgePaths")

#case(
  [Any primary edge: is its path allowed through the inside of the mesh, or must
  it stay on the open surface?],
  [It was decided by the number of boxes sharing the edge: inside only when 4
  share it. That counts boxes, not where the edge is: where boxes are missing
  around an edge, fewer than 4 share it and its path was pushed onto the
  surface. Leaving the surface was then also only discouraged (a cost of
  $10^6$ per grid edge), not forbidden.],
  [Each dual region gets a *normal* per axis: $-1$ with only children on that
  axis (it is on the low side of the mesh), $+1$ with only parents, $0$ with
  both (inside along that axis). A box corner always has a parent or a child
  on every axis. For an edge along axis $a$:
  - both nodes have a $0$ normal on the two axes other than $a$: the path may
    go through the inside, and must follow the grid edges where all the
    primary regions sharing the edge meet;
  - otherwise it *must* stay on the open surface (and still on the boundary
    between its primary regions). No path: the primary regions fail.],
)


#note[Superseded by `rules_primary.md`: nodes now come from the polycube corner labels and zones, and edge paths from the boundary soup (see the last three cases).]

= Surfaces touching at a corner
#code("src/PrimaryRegions.cpp: CornerSheets, SurfaceSheetGraph")

#case(
  [A grid corner whose 8 surrounding cells are all filled but two diagonally
  opposite ones, e.g. on the bunny with no automatic cut. Its mirror case:
  only two diagonally opposite cells filled (two voxels touching at a corner).
  The same happens along a grid edge whose 4 cells alternate filled and empty.],
  [Two separate pieces of surface touch at that single point. All 6 grid edges
  leaving the corner touch an empty cell, so all count as "on the surface",
  and a path searched over corners only could arrive on one piece and leave on
  the other: it glitches through the corner, joining surfaces that are not
  connected there. The skin sides and the parametrization built on that path
  are then wrong (on the bunny, 3951 inverted hexahedra).],
  [*Sheets*: at each corner, the filled cells among the 8 are grouped by shared
  faces, and so are the empty ones (cells outside the grid are empty). A filled
  group touching an empty group across a face is a *sheet*: a flat or bent
  surface has one, the diagonal configurations above have two. Each of the 4
  faces around a grid edge belongs to one sheet at each end of the edge (both
  ends see the same 4 cells and number the faces the same way).

  A surface path is searched over (corner, sheet) states: from a corner on
  sheet $s$, it may take a grid edge only through one of its faces on $s$, and
  arrives on the sheet of that same face at the next corner. Both ends of the
  path may be on any sheet. The path thus follows the surface face by face and
  cannot switch sheet at a corner or along an edge where they only touch. On
  the bunny with no automatic cut, one edge path now goes around (37 to 39 grid
  edges), and the inverted hexahedra drop from 3951 to 144.],
)


#note[Superseded by `rules_primary.md`: nodes now come from the polycube corner labels and zones, and edge paths from the boundary soup (see the last three cases).]

= Tiny cut cluster
#code("src/CutFinder.cpp: growLargeEnoughCluster, growUntilFourDualSide")

#case(
  [The next cut with `AxisRule::FourDualSide`: the cluster grows from the
  voxel with the lowest cut heuristic until it touches the 4 dual regions of
  one side of its box. On the bunny after the first cut, that voxel already
  touches such a side.],
  [The cluster stops at once: 1 voxel out of 14173. Its barycenter, the
  center voxel and the cut seed all come from that single, possibly
  isolated, bad hexahedron rather than from a region of bad hexahedra, so the
  cut goes where one outlier is.],
  [*Minimum size*: a cluster with fewer than 5% of its primary region's voxels
  (`minClusterShare`, a parameter of `findCutCandidate`) is dropped, and a
  cluster is grown again from the next voxel by increasing heuristic, over
  every primary region. Voxels already in a dropped cluster are skipped as
  seeds: growing from them would mostly give the same cluster again, and it
  keeps the search from trying every voxel. If no cluster is large enough
  (e.g. a small box where every side is reached within a few voxels), the
  largest one is kept. On the bunny the cluster is now 1733 voxels (12% of
  the region).

  The reported threshold is now the largest heuristic of the cluster; it was
  the heuristic of the last voxel added, which is only the largest when the
  growth starts at the region's minimum.],
)

#note[Superseded: the next cut is now planned by `CutPlanner` (rules.md): the cluster grows from the lowest scaled Jacobian (1 on the boundaries) until it reaches a second dual region. `CutFinder` is still in the code but unused by the executable.]

#note[The bunny mesh tests (resolution 12) still fail, in the cut itself:
"split sides do not cover their region" (`VoxelMeshCutter.cpp`). That is not one
of the cases above and is not fixed yet.]

= Node on its region's cut plane (B6)
#code("src/PrimaryRegions.cpp: touchesFilledOctants, nodeCandidates")

#case(
  [B6 after 3 automatic steps, any cut of step 4: dual region 1 (y from 10 to
  16) is a corner of a box on each side along Y. Its candidates $C(R)$ (best
  similarity to its polycube corner) are on the edge $x = 0, z = 0$ at
  $y = 11, 12, 14, 15, 16$, and the other regions of its Y-zone only have
  candidates at $y = 16$.],
  [The smallest interval of the zone is $[16, 16]$, so the node is at $y = 16$:
  on the plane between the region and its child. Split through its node, the
  whole region falls below the plane: the box above gets none of it, the node
  touches no voxel of that box, and every cut was rejected ("node ... is not
  in primary region ...").],
  [$C(R)$ is taken among the vertices touching a voxel of the region in every
  octant its boxes fill (all vertices if none does). Region 1's candidates are
  then at $y = 11$ to $15$, and B6 runs its 8 steps with no rejected cut.],
)

= Crossing edge paths
#code("src/PrimaryRegions.cpp: traceEdgePaths, pathsCross")

#case(
  [A box with a raised block on part of its top (`Cubifier.BumpedBoxStaysInsideUnitCube`):
  the node at the top of the block is joined by an X edge going down the
  block and by the vertical Z edge.],
  [The shortest X path went down the block's vertical edge, along the Z path,
  before turning: the two paths shared grid corners, which the
  parametrization then puts on two box edges at once.],
  [Stepping onto a node or a grid corner of another path costs $10^6$ more.
  The edges are traced one after the other; while paths still cross, each is
  traced again avoiding all the others (3 passes at most). The X path now
  leaves the node along the top before going down.],
)

= Other changes

Not edge cases, listed for completeness.

- *Normalized distortion export* #code("src/Export.cpp: addHexFields"). The
  8-component `normalizedDistortion` field is replaced by two scalars per
  hexahedron, `minNormalizedDistortion` and `maxNormalizedDistortion`: the
  smallest and largest distortion over its 8 Gauss points, both divided by the
  largest value of those minima and maxima over every hexahedron of the primary
  region (that is, its largest distortion, `maxDistortion()`). The raw
  `distortion` field (8 components) is still exported.
