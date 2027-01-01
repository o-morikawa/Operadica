# Python references

Formulas that involve signs or conventions are fixed first by independent
pure-Python references (standard library only): exact integer and rational
arithmetic for identities, floating point for numerical values. All but the last
one of the list print `ALL CHECKS PASSED` at the end. The list was part of the
[README](../README.md) up to version 0.89.0; its last line was added here. Run
them from the root of the repository:

```
python3 reference/cubical_reference.py      # d, cup, higher cup products
python3 reference/gauge_reference.py        # gauge-variation identities
python3 reference/correction_reference.py   # the search for correction terms as linear algebra
python3 reference/encategory_reference.py   # pentagon, hexagons, coherence
python3 reference/operad_reference.py       # symmetric groups, little cubes
python3 reference/ainfinity_reference.py    # Koszul signs, A-infinity, associahedra
python3 reference/presented_reference.py    # Lie, Poisson, Gerstenhaber; little-cubes homology
python3 reference/einfinity_reference.py    # Barratt-Eccles operad and its action on cochains
python3 reference/bar_reference.py          # bar construction, K(A, n), E_n structures as cocycles
python3 reference/simplicial_reference.py   # cochains on simplices, characteristic classes (30 s)
python3 reference/approximation_reference.py   # characters, free algebras, loop spaces of suspensions
python3 reference/loops_reference.py        # the little cubes act on loop spaces
python3 reference/braiding_reference.py     # braids of paths of little squares, braiding phases
python3 reference/steenrod_reference.py     # Steenrod squares of cochains, the fermion on K(Z_2, 3)
python3 reference/braidgroup_reference.py   # homology of braid groups, unordered configurations
python3 reference/villain_reference.py      # Villain fields, differential cochains, Chern-Simons, the theta term
python3 reference/oddlevel_reference.py     # Chern-Simons at odd level: the anomaly and the signs that cancel it
python3 reference/cech_reference.py         # a flat Villain field as a Cech-de Rham cocycle; background fields
python3 reference/star_reference.py         # the star product and its integral on the Cech-de Rham cocycle
python3 reference/grassmann_reference.py    # the sign at odd level as a Grassmann integral
python3 reference/wilson_reference.py       # framed Wilson loops: spin and linking
python3 reference/kuhn_reference.py         # the triangulation of the dual lattice and the sign on its cocycles
python3 reference/latticedb_reference.py    # the formulas of arXiv:2601.15939 as they stand, against the construction here
python3 reference/links_reference.py        # from compact U(1) link variables to Villain fields
python3 reference/array_reference.py        # cochain operations on arrays against the cell-by-cell formulas
python3 reference/observables_reference.py  # Wilson loops, Polyakov loops and paths of link variables
python3 reference/duality_reference.py      # the Villain weight and the exact duality of Z_N cochain models
python3 reference/expectation_reference.py  # exact expectation values of the modified Villain theory
python3 reference/monopole_reference.py     # the partition function, its duality, the monopole sectors (about one minute)
python3 reference/gas_reference.py          # expectation values as sums over monopole sectors (about 90 seconds)
python3 reference/fourier_reference.py      # the same quantities by Fourier transformation, on large lattices
python3 reference/translations_reference.py # the sum over all translates of monopole sectors
python3 reference/pairs_reference.py        # all pairs of a monopole and an antimonopole, and how dilute they are
python3 reference/thooft_reference.py       # 't Hooft operators and the duality that exchanges them with Wilson operators
python3 reference/theta_reference.py        # the theta term on the four-dimensional torus and SL(2, Z) (about one minute)
python3 reference/dyon_reference.py         # 't Hooft operators with the theta term: the Witten effect
python3 reference/xuchen_reference.py       # first comparison with Xu-Chen: the Reidemeister torsion, the Gauss-Milgram sum
python3 reference/chentata_reference.py     # the Grassmann integral of Chen-Tata against GuWenGrassmannSign
python3 reference/csmaxwell_reference.py    # the Chern-Simons-Maxwell theory on the three-torus: the degeneracy Abs[k]
python3 reference/csbulk_reference.py       # the bulk in momentum space: the partition function in closed form, the decay factor
python3 reference/csedge_reference.py       # the chiral edge mode on the half space
python3 reference/csanomaly_reference.py    # the gravitational anomaly 2 Pi Sign[k] / (24 L) from the edge mode
python3 reference/csbulkphase_reference.py  # the bulk zeros come in pairs z1, 1 / Conjugate[z1] and do not contribute
python3 reference/so3flux_reference.py      # SO(3) lattice gauge fields: the Z_2 2-cochain of Shiozaki and Chen
python3 reference/sunflux_reference.py      # PSU(N) lattice gauge fields: the Z_N 2-cochain
python3 reference/pinflux_reference.py      # O(r) -> Pin+(r) and the Stiefel-Whitney cochains; the Whitney sum formula
python3 reference/swmonopole_reference.py   # Z_2 monopoles, the bound on the plaquettes under which there are none, the cochain of W_3 (20 s)
python3 reference/whitney_reference.py      # the lift of a direct sum and the Whitney sum formula for the cochains; the order of the summands and cup-1
python3 reference/simplexflux_reference.py  # the same cochains on simplices: Eq. (23), the order of the vertices, a plaquette as two triangles (10 s)
python3 reference/band_reference.py         # the second Stiefel-Whitney number of band models: Eqs. (27)-(31) of the paper, the Chern number mod 2, the size of the mesh (20 s)
python3 reference/surface_reference.py      # w1 and w2 on triangulated closed surfaces: sums of line bundles on RP^2 and T^2, SO(2) fields and the Chern number (20 s)
python3 reference/fhs_reference.py          # comparison with the lattice Chern number of Fukui, Hatsugai and Suzuki: their numbers, shifted meshes, VillainFromLinks
python3 reference/su2interpolation_reference.py  # SU(2): the interpolation into the plaquettes and the cubes of Zhang and Chen (arXiv:2411.07195), the lines R and T
python3 reference/su2saddle_reference.py  # SU(2): the saddle point of the Chern-Simons phase around a hypercube (Eq. (49) of Zhang and Chen), its sum over a closed lattice, the continuum limit
python3 reference/su2grid_reference.py  # SU(2): the same on grids that follow the field and extrapolated; the sum over a closed lattice with plaquettes interpolated in the second way
python3 reference/su2charge_reference.py  # SU(2): the charge at the saddle point for constant abelian flux and for an instanton cut to the lattice
python3 reference/su2instanton_reference.py  # SU(2): the instanton with its centre anywhere, and the size at which its charge at the saddle point jumps
python3 reference/su2secondway_reference.py  # SU(2): the second way of interpolating the plaquette around the centre of an instanton, with the two values of the charge; the phase around the place where the loop of a cube is -1
python3 reference/su2singular_reference.py  # SU(2): the places where the interpolation into a cube is not defined (Eqs. (54)-(57)), and how often the phases of the two hypercubes turn around them
python3 reference/su2axes_reference.py  # SU(2): Eq. (49) with the axes relabelled and reflected, the closed form for abelian links, and the sum of terms of the boundary cubes (Eq. (73))
python3 reference/su2abelian_reference.py  # SU(2): Eq. (49) for abelian links against the cup products (the mean over the 16 conventions minus the coboundary of a term of the cubes), and Eqs. (24)-(26) of arXiv:2406.06673 in the Villain layer
python3 reference/su2luescher_reference.py  # SU(2): Eq. (49) against the construction of Luescher as written out in arXiv:2303.10977: the density around a hypercube, the sums over a closed lattice, the size of an instanton at which the construction is not defined (40 s)
python3 reference/su2nuc_reference.py  # SU(2): how fast |nu_c| has to vanish where the interpolation into a cube is not defined: powers of a factor, times the phase of Eq. (49), on small ellipses around such places (30 s)
python3 reference/su2weights_reference.py  # SU(2): weights chosen here for the variables beyond the links (the two ways of a plaquette, the angles of the cubes, the integers of the hypercubes), and the probability of the charge 1 of a fixed instanton through the sizes at which the charge at the saddle point jumps (1 min)
python3 reference/su2nucproduct_reference.py  # SU(2): a product of factors that is zero at every place where the interpolation into a cube is not defined: around these places, at the height 1/2 of a mixed cube, and its kinks (30 s)
python3 reference/su2thooft_reference.py  # SU(2): 't Hooft lines of a Z_2 cochain on the plaquettes, and the phases of Eq. (49) away from them for commuting links, by the cup products: the holonomy along a line (the Witten effect) (40 s)
python3 reference/su2thooftloops_reference.py  # SU(2): 't Hooft loops of other shapes, for commuting links: the two translates of the loop for each convention of the cup product, no term of the field of the loop itself but a constant, and what the hypercubes at the loop leave in the sum of the phases (35 s)
python3 reference/su2thooftversions_reference.py  # SU(2): 't Hooft loops for links that do not commute: which cubes Eq. (49) uses, the mean over its versions on the flat hypercubes, a covariant term on the hypercubes of the loop, and their sum to first order in a noise and under a turn of the holonomy, at 4, 8 and 16 intervals of the integration; two closed formulas for comparison, also with the noise halved four times (70 s)
python3 reference/su2action_reference.py  # SU(2): the Wilson action of the instanton at the sizes at which its charge at the saddle point jumps, on lattices from 4^4 to 16^4, against the number 6/11 of the one-loop count for dislocations (50 s)
python3 reference/su2window_reference.py  # SU(2): for the fields with the charge 1 at the saddle point and a Wilson action below 6/11 of that of the instanton, the probability of the charge 1 once the two ways of the plaquette and the integers are summed with the weights of su2weights_reference.py, and the exponent of W4 for the charge 1 (105 s)
python3 reference/meshcondition_reference.py  # when the mesh of a band model is fine enough: where the Chern number of the mesh changes, and a sufficient condition (7 s)
python3 reference/geodesic_reference.py     # the links as parallel transport and the angle of a triangle as its solid angle; when a triangulation of the sphere is fine enough
python3 reference/tangent_reference.py      # bundles that are not sums of line bundles: the tangent bundle and the spin-1/2 bundle on the sphere, the planes orthogonal to the lines of RP^2
python3 reference/cswilson_reference.py     # Wilson loops in that theory: the phase of the linking number
python3 reference/csspin_reference.py       # one Wilson loop: the spin 1 / (2 k) and the framing
python3 reference/csframing_reference.py    # the weights of the displaced copies in the phase of one loop (Eq. (7.7) of arXiv:2410.11034 with the weights in closed form)
python3 reference/cslayer_reference.py      # Chern-Simons-Maxwell with a cup product that changes with tau: the flux and Wilson loops across the layer (Fig. 22 of arXiv:2410.11034)
python3 reference/cstwist_reference.py      # the phases across the layer in the terms of Eq. (7.7): a quarter turn of every flux tube, and the two rules down to beta / k = 1 / 80 (1 min)
python3 reference/csflow_reference.py       # where the flux of a static line goes across the layer: the phases as the flux through half planes, the arms of the flux in time, rigid tubes for comparison (1 min)
python3 reference/csramp_reference.py       # a slow change of the cup product over T layers: the two rules of the layer approach a common value (40 s)
python3 reference/csadiabatic_reference.py  # the phase of a slow change of the cup product as a formula, from the theories with a constant chi, against the ramps (45 s)
python3 reference/csslow_reference.py       # that formula in closed form: the overlap of the static flux with itself, the limits m^2 / (4 Pi) and m / (2 Sqrt[2]), four slow changes (6 s)
python3 reference/cschain_reference.py      # a change on one layer solved as a chain for the flux: the two rules of the layer, x and y against the Gaussian integral, the limits (7 s)
python3 reference/csprofile_reference.py    # a profile over several layers as a tridiagonal system: ramps against the Gaussian integral, the approach to the slow change, large m (6 s)
python3 reference/cscycle_reference.py      # the cycle of four changes as one chain: the flux and the phases against the Gaussian integral, the limits m^2 / Pi and m / 5 (6 s)
python3 reference/cssense_reference.py      # the sense of the turn: the reversed cycle, and the net flux of a static line across the four half planes during the cycle (11 s)
python3 reference/csconstant_reference.py   # the slow change for large m: the integral over chi in closed form, the constant -1 from the momenta (0, Pi) and (Pi, 0), the flux across the half planes for ramps (20 s)
python3 reference/cscrossing_reference.py   # the flux across the half planes by the distance from the line, from the chain; its limit for a slow change in closed form (15 s)
python3 reference/csposition_reference.py   # Chern-Simons-Maxwell in position space with a cup product that changes from place to place in any way, against the references in momentum space (5 s)
python3 reference/csquadrant_reference.py   # what is fixed when the cup product changes with the place: the term of the field strength, the flux of a static line by quadrants, the framing weights (15 s)
python3 reference/cupconvention_reference.py  # cup products with other conventions, the homotopies between them, a cup product that changes from place to place; Fig. 21b of arXiv:2410.11034
python3 reference/cscup_reference.py        # the same with the cup product displaced along another diagonal
python3 reference/templates_reference.py  # the identities of the templates 1 and 2 that are not in Tests/, with random cochains on cubes and on simplices
```
