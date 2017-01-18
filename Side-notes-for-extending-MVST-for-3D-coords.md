**MVST** uses the function `infer` for inference on a `Graph_2nodes` object which is compressed from a `Graph` object. The `Graph` object is created from a `link_list` and a `block_list`. The `block_list` specifies the two blocks: the `GMRF` object for the latent processes (or field) and the `Obs` object for the observations. The `link_list` contains a `LinkGO` object that describes the relations between the two blocks. The `LinkGO` object is created from the `Obs` object and a matrix called `Cmat` that maps the observations to latent processes. Now all work fine for 2D coordinates but 3D has not been considered before. The crucial bit is to 

1. Change `Obs` to accommodate the 3D coordinates. The easiest way is simply add a column called `w` for the 3rd coordinate in the `df` since `z` has been used for observation values.

2. Get the correct `Cmat`. This is trickier as we have the following 3 situations:
 1. we want to do inference at exactly the observation points;
 2. we want to do inference at points different from the observation points;
 3. we want to do inference at spatial unit that has different support from the observations.

In the following we discuss the 3 situations separately. 

Digging into the source code for the `initialize` method for `LinkGO` object, we can find it calls `.find_inc_matrix` which calls `FindC` when no `Cmat` is supplied by the user. For uni-variate spatial process, the function calls `.find_inc_matrix` once and output the `Cmat`. For multi-variate processes, `Cmat` is found for each process and then column-bind. For spatial-temporal VAR processes, `Cmat` is found for each time point and then diagonal-bind.
 
Now let's see what to do with `Cmat`.

## Observation points same as the process points
1. If building the `LinkGO` object from `GMRF`, `Obs` and `Cmat`, then no change is needed for the moment -- simply use an identity matrix with the correct size for `Cmat`.

2. If building the `LinkGO` object from a `GMRF_basis` and `Obs`, then we need to construct the `GMRF_basis` from the `GMRF` object with the corresponding `mesh` object. If we have an `inla.mesh`, we can get the basis elements as the following

```R
mesh_fem <- inla.mesh.fem(mesh, order = 2) # create a finite element object from a inla.mesh object
mesh_bs <- initFEbasis(p = mesh$loc,       # generate the basis functions on the mesh
                       t = mesh$graph$tv,
                       M = mesh_fem$c1,
                       K = mesh_fem$g1)

myGbs <- GMRF_basis(G = myGMRF, Basis = mesh_bs) # generate the GMRF basis
L1 <- link(myGbs, obs) # create the LinkGO object
```

Here we modified the `initFEbasis` to discriminate between 2D and 3D meshes: we keep the code for 2D and add an extra column for the 3rd coordinates in the `df`. 

[***Simulation 1***](https://shazhe.github.io/PvsObs1.html)

[***Results 1***](https://shazhe.github.io/posterior1.html)

***Discussion:*** I don't quite understand why there is a chunk of codes in `initFEbasis` for finding the veronoi diagram based on the given locations, since the result is not used later and isn't that the mesh should have already included the result for triangulation etc? 

Another problem is that INLA can only do model of order 1 and 2 at the moment, no higher order options.

## Observation points different from the process points 
A quick fix is to use the `inla.spde.make.A` which is exactly what `FindC` tries to do but it does not deal with change of support issue.

```R
C2 <- inla.spde.make.A(mesh = GMRFmesh, loc = Obsloc)
L2 <- link(GMRF, obs, Cmat = C2)
```

This is integrated in to the function `.find_inc_matrix` for 3D object.

[***Simulation 2***](https://shazhe.github.io/PvsObs2.html)

[***Results 2***](https://shazhe.github.io/posterior2.html)

## Observation points with different support from the process points
Suppose we want to predict at a resolution lower than the true process, say a pre-defined list of areas or grids. 
- First we predict at points from high resolution grids.
 - use a dense grid for predicting the posterior processes.
- Then for each area unit, we numerically integrate the point values within that area to get the average.
 - Find which area unit a grid point belongs to
 - For each area sum up the weighted grid point value as the areal value

***ongoing code work...***