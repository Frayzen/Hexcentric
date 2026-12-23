For the first cut,
we want to find the largest box that can be found in the mesh and cut at the barycenter in every direction. 

For the heuristic we will stick to something simple:
- We compute the scaledJacobian and set it to 1 for any voxel that is on the boundaries. Here you can export the value of the scaledJacobian with the boundary set to 1 as scaledJacobian. This value is our heuristic. the scaledJacobian is defined as min_{nodes + center} (det(J)/sum_colJ |col|)
- We compute the normalizedDistorsion and set it to 1 for any voxel that is on the boundaries. Here you can export the value of the scaledJacobian with the boundary set to 1 as normalizedDistorsion. The distorsion is defined as min_{gauss_points} (det(J) * 8 / V_hex) where V_hex is in the parametric space. We then normalize it by substracting the minmium value and dividing by (max - min) each values
- We compute the heuristic value which is V_hex * (normalizedDistorsion + scaledJacobian) / 2. You can export this value as cutHeuristic
- For every voxel, we sum its neighbours' heuristics and its own heuristic and divide by the amount summed items. Export this as "smoothedHeuristic" 
- Then we chose the minimum heuristic overall
- For this value we expand it as long as it hasnt reached a second dual region by chosing the lowest neighbouring voxel everytime.
- Let A be the barycenter of the cluster projected onto the cutting plan of the two dual regions
- We will try every 3 axis to cut succesively and retain the one that maximizes the average scaledJacobian. If any cut leaves a dual region without child nor parent, a cut is added in the middle of the dual region using the adjacency axis as cut normal. Then, if a build fails anywhere, the initial cut is assumed invalid and skipped.
- Along the cut axis, we find the furthest boundary (or cutting plane) in the + or - direction. 
- We cut right between A and this furthest boundary if it is allowed (see next section)
- If the current cluster does not allow any cut, we chose the second minimum heuristic in the same dual region and repeat.
- At the end, please output the average scaledJacobian obtained as "AVERAGE SCALED JACOBIAN : XXX"

Allowed cut (from a voxel "seed")
- a cut is allowed if the seed can "see" at least one cut of each other axis. a cut can see another cut if a sequence of voxel can link the cutting surface to the seed in a straight way (following only one axis).
- a cut is allowed if it is at distance > 1 from every other cut sharing the same normal 
- a cut is allowed if it has no overlapping footprint (2d projection) with any other cut sharing the same normal 
- in order to check for visibility, after the cut is confirmed, we reuse the 2d flooding and travel all the way back and forth from each of the voxels of the cut and set a visibility flag for this surface axis to 1. then, an X cut is allowed if the flag Y and Z are set (similarly for the other cuts). 
