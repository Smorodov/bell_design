# Stage 38 numerical results

Reproduce with the `thickness_mesh_convergence` CMake target. The program writes a CSV and a companion summary. The fixed test geometry uses 31 profile stations and compares 1–6 Q4 layers through thickness.

The stored data are diagnostic, not a production calibration. In particular, a stable 5-to-6 result on one geometry does not prove full mesh convergence or eliminate Q4 shear locking. Production mesh generation remains unchanged in this stage.
