For the primary regions, the nodes and the paths (as currently implemented):
- Per dual region (a leaf of the cut tree):
  - Bounding box [lo, hi) of its voxels. Middle = (lo + hi) / 2, rounded down.
  - Parents / children per axis: the other dual regions one face step away in the - / + direction.
- Boxes (primary regions):
  - A box is R, its children A (X), B (Y), C (Z), then AB (Y-child of A and X-child of B), AC, BC, and ABC (Z-child of AB, Y-child of AC, X-child of BC). Corner = dx + 2 dy + 4 dz.
  - Every such combination is a box; one using the same dual region twice is dropped.
  - A dual region being the same corner of two boxes: error.
  - No box at all: error ("no primary region").
- Voxels of the boxes:
  - For each dual region and axis, look at which sides some box claims it on.
  - Claimed on both sides of an axis: split through the node's plane on that axis (cells below the node go to the boxes on its - side).
  - Claimed on one side: the whole region goes to that side.
  - Each voxel thus gets a corner of its region and goes to the box claiming it. If none does, the voxel stays unclaimed.
  - Unclaimed voxels are flooded breadth first from all claimed voxels at once: first within their own dual region, then across dual regions. Voxels never reached stay in no box.
  - Check: each node must touch (in its 8 cells) a voxel of every box it is a corner of, otherwise error.
- Nodes (one grid corner per dual region):
  - Target per axis: the middle with a parent AND a child (or neither); lo with only a child; hi with only a parent.
  - Split axes: those with a parent AND a child.
  - A corner "touches every piece" if, for every combination of sides of the split axes, one of its 8 cells holds a voxel of the region there.
  - Candidates: the corners of the region's voxels. Take the one closest to the target (squared distance) from the first non-empty list:
    1. on the open surface, touching every piece, on the middle plane of every split axis
    2. on the open surface, touching every piece
    3. touching every piece, on the middle planes
    4. touching every piece
    5. any corner
  - An inner region (a parent and a child on every axis) skips the open-surface condition.
  - A corner is on the open surface if one of its 8 cells is empty or outside the grid.
  - Ties: the first one found in voxel order.
  - Edge case: split axes come from parents/children, but the voxel split uses the claimed sides; usually the same, not always.
- Edges:
  - One per pair of neighbouring box corners along an axis (the 12 edges of a box), from the lower dual region to the upper one.
  - Boxes with the same pair share the edge; the edge records which boxes share it.
  - Both nodes on the same grid corner: error.
- Paths:
  - Shortest path over grid corners from the lower node to the upper node.
  - A grid edge is allowed only if each box sharing the edge owns 1 to 3 of the 4 cells around it (an empty cell belongs to no box).
  - Cost: 1, or 1 - 0.05 along a sharp edge (1 or 3 of the 4 cells filled). Plus 10^6 if fewer than 4 boxes share the edge and the grid edge touches no empty cell (nor the grid's edge), so it leaves the open surface only when it has to.
  - No allowed path: error.
- Any error means no primary regions. During a cut, the cut is undone and the run stops with the capital-letters error, after writing the last valid state and the _failed_ files.
