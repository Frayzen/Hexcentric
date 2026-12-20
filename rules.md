For the first cut, we want to find the largest box that can be found in the mesh and cut at the barycenter in every direction. 
For the heuristic we will stick to something simple:
- We compute the scaledJacobian and set it to 1 for any voxel that is on the boundaries. Here you can export the value of the scaledJacobian with the boundary set to 1 as scaledJacobian. This value is our heuristic. the scaledJacobian is defined as min_{nodes + center} (det(J)/sum_colJ |col|)
- We compute the normalizedDistorsion and set it to 1 for any voxel that is on the boundaries. Here you can export the value of the scaledJacobian with the boundary set to 1 as normalizedDistorsion. The normalizedDistorsion is defined as min_{gauss_points} (det(J) * 8 / V_hex) where V_hex is in the parametric space.
- We compute the heuristic value which is (normalizedDistorsion + scaledJacobian) / 2. You can export this value as cutHeuristic
- Then we chose the minimum heuristic overall
- For this value we expand it as long as it hasnt reached a second dual region by chosing the lowest neighbouring voxel everytime.
- Let A be the barycenter of the cluster projected onto the cutting plan of the two dual regions
- We will try every 3 axis to cut succesively and retain the one that maximizes the average scaledJacobian.
- Along the cut axis, we find the furthest boundary (or cutting plane) in the + or - direction. 
- We cut right between A and this furthest boundary
- At the end, please output the average scaledJacobian obtained as "AVERAGE SCALED JACOBIAN : XXX"
