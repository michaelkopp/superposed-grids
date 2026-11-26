# Code for "Superposed square and hexagonal grids as sections of cyclotomic lattices"

Python 3 with numpy, scipy, matplotlib. Run in this folder, in this order:

1. `python3 window9.py` - units of Z[zeta_9], the window W (vertices, facets, volume), the inclusion u*W in W for Pisot units, facet normals of eps*W (writes W9_vertices.npy, W9_eqs.npy).
2. `python3 window_family.py` - facets of the windows for n = 9, 16, 24 and their non-zero plane components.
3. `python3 tile_densities.py 9 150` (also 16, 24, 27, 36) - tile densities of a patch against Theorem 3.
4. `python3 patch9.py` - patch of radius 200 for n = 9 (ov_9_200.pkl).
5. `python3 vertex_stars_window9.py 320` - vertex stars and frequencies from 2^20 x 320 Sobol points (about 8 minutes; winstars9.pkl).
6. `python3 diffraction9.py` - Bragg peaks and intensities (diffr9.pkl).
7. `cd ../fig && python3 make_figures.py` - the figures.

`grids.py` builds the tiling of Theorem 2 directly as the dual of the superposition of the d grids. The same construction, and a check against the Voronoi-section construction, is in the Mathematica package HyperbolicPenrose.wl (GridSuperposition, GridWindow, GridVertexStars, GridStarWindowSample, GridDiffraction).
