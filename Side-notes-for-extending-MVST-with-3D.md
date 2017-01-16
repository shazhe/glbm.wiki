MVST uses the function `infer` for inference on a `Graph_2nodes` object which is compressed from a `Graph` object. The `Graph` object is created from a `link_list` and a `block_list`. The `block_list` specifies the two blocks: the `GMRF` object for the latent processes (or field) and the `Obs` object for the observations. The `link_list` contains a `LinkGO` object that describes the relations between the two blocks. The `LinkGO` object is created from the `Obs` object and a matrix called `Cmat` that maps the observations to latent processes. Now all work fine for 2D coordinates but 3D has not been considered before. The crucial bit is to 

1. Change `Obs` to accommodate the 3D coordinates. The easiest way is simply add a column called `w` for the 3rd coordinate in the `df` since `z` has been used for observation values.

2. Get the correct `Cmat`. This is trickier as we have the following 3 situations:
 1. we want to do inference at exactly the observation points;
 2. we want to do inference at points different from the observation points;
 3. we want to do inference at spatial unit that has different support from the observations.

In the following we discuss the 3 situations separately. 

Digging into the source code for the `initialize` method for `LinkGO` object, we can find it calls `.find_inc_matrix` which calls `FindC` when no Cmat is supplied by the user. For uni-variate spatial process, the function calls .find_inc_matrix once and output the Cmat. For multi-variate processes, Cmat is found for each process and then column-bind. For spatial-temporal VAR processes, Cmat is found for each time point and then diagonal-bind.
 
Now let's see what to do with `Cmat`.

## Observation points same as the process points
No change is needed -- simply use an identity matrix with the correct size as `Cmat`.

## Observation points different from the process points 
A quick fix is to use the `inla.spde.make.A` which is exactly what `FindC` tries to do but it does not deal with change of support issue.

## Observation points with different support from the process points