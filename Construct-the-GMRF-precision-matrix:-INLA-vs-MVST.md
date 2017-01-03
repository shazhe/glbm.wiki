We want to make minimum effort to construct the precision matrix for GMRF on the sphere by directly using the function in INLA and then analyse in the framework of MVST. The current version of MVST has functions for process in < 2D but not for the sphere. To combine the two packages, we keep some notes to clarify the function and variable names.

# Recap of the theory and results
Lindgren et al (2011) use the result that linear fractional SPDE of the form 

![(\kappa^2 - \Delta)^{\alpha/2} x(u) = \mathcal{W}(u), \alpha = \nu + d/2, \kappa > 0, \nu > 0](http://mathurl.com/hqekvl6.png)

has a unique GP solution with Matern kernel. Then for integer $\alpha$, the Matern field can be approximate by a GMRF. The precision matrix of the GMRF on a regular lattice can be find by convolution of a CAR model with 1st order rook style neighbourhood structure. 

For GMRF on a irregular grid, the stochastic weak solution has a finite element representation as 

![x(u) = \sum_{k=1}^n \psi_k(u)w_k](http://mathurl.com/z75erdj.png)

for some chosen basis functions $\{\psi_k\}$ and Gaussian-distributed weights $\{w_k\}$. We simply choose $\psi_k$ to be piecewise linear in each triangles. Then by choose appropriate test function $\phi_k$ for a given $\alpha$ value, we can find the precision matrix for the Gaussian weights $w$ in a recursive way. In the paper, this requires to find the matrices, *C*, *G*, *K*

![C_{ij} = \langle \psi_i\psi_j \rangle](http://mathurl.com/hs7hvgj.png)

![G_{ij} = \langle \nabla \psi_i \nabla \psi_j \rangle](http://mathurl.com/zcbwd2f.png)

![(K_{\kappa^2})_{ij} = \kappa^2C_{ij} + G_{ij}](http://mathurl.com/jrpnbn7.png)

By using the Neumann boundary conditions (zero normal derivative at the boundary), we have 

![Q_{1,\kappa^2} = K_{\kappa^2}](http://mathurl.com/jzebg3m.png)

![Q_{2,\kappa^2} = K_{\kappa^2} C^{-1} K_{\kappa^2}](http://mathurl.com/ze6araz.png)

![Q_{\alpha, \kappa^2} = K_{\kappa^2} C^{-1} Q_{\apha-2, \kappa^2} C^{-1} K_{\kappa^2}, \alpha = 3,4, \dots](http://mathurl.com/zotzgp5.png)

So given the mesh grid, we need to find the corresponding *C*, *G*, *K* and then the precision matrix *Q* of the Gaussian weights *w* to represent the finite element solution. 

## How to find *Q* by INLA and MVST?
In the following we summarise how to find the basis function and Gaussian weights and the connection of the two packages.


### INLA


### MVST