For the first cut, we want to find the largest box that can be found in the mesh and cut at the barycenter in every direction. 
For the heuristic we will stick to something simple:
- We compute the scaledJacobian and set it to 1 for any voxel that is on the boundaries. Here you can export the value of the scaledJacobian and the scaledJacobian with the boundary set to 1. 
- We then then proceed by smoothing this scaledJacobian, we average for every voxel its scaledJacobian value with its neighbour by using the following stencil:
[0.5, 1, 0.5]
[1, 1, 1]
[0.5, 1, 0.5]
- Then we chose the minimum value overall
- For this value we expand it as long as it hasnt reached a second dual region by chosing the lowest neighbouring voxel everytime.
- We use the largest boundary box axis order of this cluster to cut. This axis cannot be the same as the plan cutting the two dual regions found. If the axis doenst work, we fall back to the last one possible (and redo everything from this step)
- Let A be the barycenter of the cluster projected onto the cutting plan of the two dual regions
- Along the cut axis, we find the furthest boundary (or cutting plane) in the + or - direction. 
- We cut right between A and this furthest boundary
