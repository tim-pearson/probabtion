# Introduction

## What this talk covers
1. The physical model: from the exact $N$-body description to Vlasov-Maxwell
2. The numerical representation: macroparticles and shape factors
3. The PIC algorithm: gather, push, deposit, Maxwell solver

## Key message
- PIC is a numerical method that samples $f_s$ with macroparticles following the Vlasov-Maxwell characteristics
- It is not an exact solution of Vlasov, nor of the $N$-body problem
- Goal: build the foundations needed to work on Smilei


# Slide 1

## Klimontovich (exact, discrete)

$$\mathcal N_s(\boldsymbol r,\boldsymbol p,t)=\sum_{i}\delta\big(\boldsymbol r-\boldsymbol r_i(t)\big)\,\delta\big(\boldsymbol p-\boldsymbol p_i(t)\big)$$
$$\partial_t \mathcal N_s+\frac{\boldsymbol p}{m_s\gamma}\cdot\nabla_{\boldsymbol r}\mathcal N_s+q_s\left[\mathbf E^m+\frac{\boldsymbol p}{m_s\gamma}\times\mathbf B^m\right]\cdot\nabla_{\boldsymbol p}\mathcal N_s=0 .$$
- where $E^m,B^m$ are full microscopic fields
- they are sourced by the exact (singular) densities:
$$
\rho^m=\sum_s q_s\int\mathcal N_s\,d^3p , \quad \mathbf J^m=\sum_s q_s\int \frac{\boldsymbol p}{m_s\gamma}\mathcal N_s\,d^3p
$$
- the fields are singular near each charge ($\sim1/r^2$)
- exact description of **one** microscopic configuration, at all scales down to the interparticle spacing $n^{-1/3}$
- exact within its assumptions: classical point charges, conservative species (no ionization, pair creation, ...), no radiation reaction, each particle's own self-field excluded

## Vlasov (mean-field, collisionless)

$$\partial_t f_s+\frac{\boldsymbol p}{m_s\gamma}\cdot\nabla_{\boldsymbol r} f_s+q_s\left[\mathbf E^m_{(0)}+\frac{\boldsymbol p}{m_s\gamma}\times\mathbf B^m_{(0)}\right]\cdot\nabla_{\boldsymbol p} f_s=0 $$
- where $f_s = \langle \mathcal N_s \rangle$ is an ensemble average, a smooth statistical description
- $E^m_{(0)}, B^m_{(0)}$ are the smooth macroscopic fields from the same average:
$$
\mathbf E^m_{(0)}=\langle\mathbf E^m\rangle , \quad \mathbf B^m_{(0)}=\langle\mathbf B^m\rangle
$$
- sourced by the smooth densities built from $f_s$:
$$\rho=\sum_s q_s\int f_s\,d^3p,\qquad \mathbf J=\sum_s q_s\int \frac{\boldsymbol p}{m_s\gamma}\,f_s\,d^3p$$

## Two different kinds of description
- $\mathcal N_s$: a snapshot of one specific plasma, with the exact position of every particle (a sum of Dirac deltas)
- $f_s$: a smooth density, obtained by averaging over many realizations of the plasma; the fine structure, which is random from one realization to the next, cancels out
- What is lost is the uncorrelated, fine-scale granularity from particle discreteness (scales $\lesssim\lambda_D$, around $n^{-1/3}$), **not** high frequencies as such: a laser at $\omega_0\gg\omega_p$ is coherent and lives entirely in $\mathbf E^m_{(0)}$
- Identifying the ensemble average with a low-pass filter is a scale-separation assumption (the thesis splits by frequency, eq. 2.63, then sets $\langle\mathbf E_{(0)}\rangle=\mathbf E_{(0)}$)

| | Klimontovich $\mathcal N_s$ | Vlasov $f_s$ |
|---|---|---|
| Math type | random sum of Dirac deltas (a measure, not a function); the equation only holds in the weak sense | smooth, deterministic function on phase space |
| Represents | exact state of one realization (the $N$-body problem rewritten) | expected density over the ensemble, two-particle correlations dropped |
| Field | microscopic $\mathbf E^m$, singular at each charge | smooth mean field $\mathbf E^m_{(0)}$ |
| Scales | all, down to $b_0$ and $n^{-1/3}$ | $\gg n^{-1/3}$: $\lambda_D$, $c/\omega_p$, $1/\omega_p$, laser wavelength |
| Status | exact, but an $N$-body problem | approximate: average + truncation |

**Conditions to drop the collision term**
- Physics (set by the plasma): $n_e\lambda_D^3\gg1$, $\nu_cT_{\rm sim}\ll1$, $\lambda_{\rm mfp}\gg L$; if not, use the collision module
- Numerics (so PIC does not add fake collisions): many macroparticles per Debye sphere $N_D\approx N_{\rm ppc}(\lambda_D/\Delta x)^3$ with $\nu_{\rm num}/\omega_p\sim\ln N_D/N_D$ and $\nu_{\rm num}T_{\rm sim}\ll1$; $\Delta x\lesssim\lambda_D$ (else finite-grid heating); $\omega_p\Delta t\ll1$ (typ. 0.1-0.2); higher-order shapes reduce noise

- **Same differential operator** $\partial_t+\boldsymbol v\cdot\nabla_{\boldsymbol r}+\boldsymbol F\cdot\nabla_{\boldsymbol p}$ in both: the difference is the object it acts on and the field that pushes it
- Weak coupling: $b_0\ll n^{-1/3}\ll\lambda_D$, equivalent to $n_e\lambda_D^3\gg1$ ($b_0=e^2/4\pi\varepsilon_0k_BT$: distance of closest approach)
- Macroparticles bring back a delta-type object: a PIC run is a Klimontovich system for a fictitious plasma of few, large, finite-size particles in their own field, which approaches Vlasov as the number of macroparticles per Debye sphere grows; what is left is numerical noise and numerical collisions (thesis p. 50-51)
- They cannot be compared point by point, only through integrals over regions containing many particles (such as $\rho$ and $\mathbf J$)
- The two agree for slow, collective quantities, **not** at the level of individual particles
- Going from one to the other is not just averaging: see next slide

![](./images/kinetic-to-pic.png)

- **a**: smooth target distribution
- **a->c**:
  * store one value per cell
  * cells everywhere in phase space (expensive)
- **a->b**:
  * finite set of sampled macro particles (noisy)
  * small squares are the shape factors (finite size, not infinitely sharp)
- **b->d**:
  * weighting and shape factors lock particles onto gird values

> PIC reaches closer to the initial smooth target distribution as we increase the number of macro particles and grid elements but with far fewer degrees of freedom
# Slide 2

## Why can the right-hand side be dropped?

Split each quantity into a smooth mean and a fluctuation:
$$\mathcal N_s=f_s+\delta\mathcal N_s,\qquad \mathbf E^m=\mathbf E^m_{(0)}+\delta\mathbf E,\qquad \mathbf B^m=\mathbf B^m_{(0)}+\delta\mathbf B$$

Averaging the Klimontovich equation gives:
$$
\partial_t f_s+\frac{\boldsymbol p}{m_s\gamma}\cdot\nabla_{\boldsymbol r} f_s+q_s\left[\mathbf E^m_{(0)}+\frac{\boldsymbol p}{m_s\gamma}\times\mathbf B^m_{(0)}\right]\cdot\nabla_{\boldsymbol p} f_s=
\underbrace{-q_s\Big\langle\Big[\delta\mathbf E+\frac{\boldsymbol p}{m_s\gamma}\times\delta\mathbf B\Big]\cdot\nabla_{\boldsymbol p}\,\delta\mathcal N_s\Big\rangle}_{\text{collision term}}
$$

- The right-hand side is a **collision term**: correlations between the field fluctuations (close-range kicks from nearby particles) and the density fluctuations
- The average of $\delta\mathbf E$ alone and of $\delta\mathcal N_s$ alone vanish, but the average of their **product** does not: the information removed by averaging comes back through this term
- It depends on the fluctuations, which $f_s$ alone does not determine: the averaged equation is **not closed**
- Averaging alone does not give Vlasov: **Vlasov = averaging + neglecting this term**, an approximation valid under the conditions below

## Why it is negligible

$$\lambda_D=\sqrt{\frac{\varepsilon_0\,k_B\,T_e}{n_e\,e^2}}$$

> $\lambda_D$: Debye length [m]  
> $\varepsilon_0=8.854\times10^{-12}$ F/m: vacuum permittivity  
> $k_B=1.381\times10^{-23}$ J/K: Boltzmann constant  
> $T_e$: electron temperature [K] (if given in eV, $k_BT_e=T_{\rm eV}\times1.602\times10^{-19}$ J)  
> $n_e$: electron number density [m$^{-3}$]  
> $e=1.602\times10^{-19}$ C: elementary charge  

These are one chain of reasoning, not three independent reasons:
1. $\Lambda=n_e\lambda_D^3\gg1$ (weak coupling; hot and/or low-density plasma): many particles per Debye sphere, potential energy between neighbours $\ll$ kinetic energy, charges beyond $\lambda_D$ are screened
2. Hence the mean field dominates: each particle feels $\sim\Lambda$ contributions; strong close (large-angle) encounters are rare, distant ones ($b_0<b<\lambda_D$) are many but individually weak and add up to the Coulomb logarithm $\ln\Lambda$; the RHS is $\sim(\ln\Lambda/\Lambda)\times$ the LHS
3. Hence collisions are slow: $\nu_c/\omega_p\sim\ln\Lambda/\Lambda\ll1$; collective processes (waves, instabilities, laser-plasma interaction) act on $\sim1/\omega_p$, collisional relaxation takes $\sim\Lambda/\ln\Lambda$ plasma periods

- Strict condition: $\nu_c T_{\rm sim}\ll1$ and $\lambda_{\rm mfp}\gg L$ (gradient length), not only $\nu_c\ll\omega_p$
- It can hold in some regions and species and not others (thesis p. 49): at $n=10^{29}$ m$^{-3}$, $T=1$ keV gives $n\lambda_D^3\approx40$ (marginal), $T=10$ eV gives $\approx0.04$ (strongly coupled, collisional)


# Slide 3

## Macroparticles and shape functions

PIC **samples** the Vlasov distribution with macroparticles:
$$f_s(\boldsymbol r,\boldsymbol p,t)\approx\sum_\ell w_\ell\,\delta\big(\boldsymbol p-\boldsymbol p_\ell(t)\big)\,\mathcal S_\alpha(\boldsymbol r-\boldsymbol r_\ell(t))$$
- $w_\ell$: statistical weight (number of real particles represented)
- Initialization: choose a density profile $n_s(\boldsymbol r)$ and $N_{\rm ppc}$ macroparticles per cell, then
$$w_\ell=\frac{n_s(\boldsymbol r_\ell)\,\Delta V}{N_{\rm ppc}},\qquad \Delta V=\Delta x\,\Delta y\,\Delta z$$
  * macroparticle charge $w_\ell q_s$ and mass $w_\ell m_s$: same $q/m$, so the same trajectory as one real particle
  * positions placed in each cell (regular or random), momenta drawn from a chosen distribution (e.g. Maxwellian with temperature $T(\boldsymbol r)$ and a drift)
- $\mathcal S_\alpha$: shape factor of order $\alpha$ (finite spatial extent of the macroparticle)
- momentum stays a delta; only space is spread
- the sum approximates $f_s$ only in the weak sense (integrated against smooth functions such as $\rho,\mathbf J$)
- one PIC run is **one** noisy realization of this sampling, not an ensemble average
- this step is numerical, separate from the physical approximation of slide 2

## Shape factor
- Product of 1D shape factors:
$$\mathcal S_\alpha(\boldsymbol r)=\mathcal S_\alpha(x)\times\mathcal S_\alpha(y)\times\mathcal S_\alpha(z)$$
- Built from $(\alpha+1)$ copies of the order-0 shape ($\alpha$ convolutions):
$$\mathcal S_\alpha(\xi)=\underbrace{\big[\mathcal S_0*\cdots*\mathcal S_0\big]}_{\times(\alpha+1)}(\xi),\qquad \mathcal S_0(\xi)=\frac{1}{\Delta\xi}\,\mathcal H\!\left(\tfrac{\xi}{\Delta\xi}+\tfrac12\right)\mathcal H\!\left(\tfrac12-\tfrac{\xi}{\Delta\xi}\right)$$
- $\mathcal H$: Heaviside step function, $\Delta\xi=\Delta x,\Delta y,\Delta z$
- Normalization: the $1/\Delta\xi$ in $\mathcal S_0$ makes every $\mathcal S_\alpha$ integrate to 1 (units of 1/volume in 3D)
- Note: the thesis (eq. 2.74) writes $\mathcal H(\xi/\Delta\xi-\tfrac12)$, which makes the product identically zero
- Extent: a few mesh cells, comparable to (ideally smaller than) $\lambda_D$


![](./images/shape_func.png)


# Slide 4

## Gather and deposit: coupling particles and mesh

## Fields felt by a macroparticle
- Shape-weighted field (a spatial low-pass filter, which approximates the mean field $\mathbf E^m_{(0)},\mathbf B^m_{(0)}$ when many macroparticles lie within a Debye sphere):
$$\mathbf E(\boldsymbol r_\ell,t)\equiv\iiint\mathbf E^m(\boldsymbol r_\ell-\boldsymbol r',t)\,\mathcal S_\alpha(\boldsymbol r')\,d^3r',\qquad \mathbf B\ \text{same}$$
- (thesis eq. 2.86 writes $\mathcal S_\alpha(\boldsymbol r_\ell-\boldsymbol r')$, a typo: $\boldsymbol r'$ scans the particle's cloud, so the shape is evaluated at $\boldsymbol r'$)
- $\boldsymbol r_\ell$: center of macroparticle $\ell$
- $\boldsymbol r'$: displacement scanning the particle's volume
- $\mathcal S_\alpha$: weight, normalized to $\int\mathcal S_\alpha\,d^3r=1$
- Numerically (field interpolation): weighted sum over only the $(\alpha+1)^3$ cells under the shape:
$$\mathbf E(\boldsymbol r_\ell)\approx\sum_{i,j,k}\mathbf E\big|_{i,j,k}\;\Delta V\,\mathcal S_\alpha(\boldsymbol r_\ell-\boldsymbol r_{i,j,k}),\qquad \Delta V=\Delta x\,\Delta y\,\Delta z$$
- $(i,j,k)$: mesh indices
- $\mathbf E|_{i,j,k}$: field stored on the mesh
- $\boldsymbol r_{i,j,k}$: position of that mesh point
- $\Delta V\,\mathcal S_\alpha$: dimensionless weights that sum to 1 (whereas $\mathcal S_\alpha$ itself has units of 1/volume)
- $\mathcal S_\alpha=0$ outside a small support, so the sum is not over the whole grid
- Example (1D, $\alpha=1$): particle 30% of the way from $i$ to $i+1$ gives $E=0.7\,E_i+0.3\,E_{i+1}$
- A spatial filter is not an ensemble average: macroparticle noise at scales above the cell is not removed

## Same shape for charge and current projection
$$\rho(\boldsymbol r,t)=\sum_\ell q_\ell\,\mathcal S_\alpha(\boldsymbol r-\boldsymbol r_\ell),\qquad \mathbf J(\boldsymbol r,t)=\sum_\ell\frac{q_\ell\boldsymbol p_\ell}{m_\ell\gamma_\ell}\,\mathcal S_\alpha(\boldsymbol r-\boldsymbol r_\ell)$$
- Particle to mesh (deposition), evaluated at the same few cells
- Same weights for gathering (mesh to particle) and deposition (particle to mesh) keep the scheme consistent
- simple projection does not satisfy the continuity equation:

$$
\partial_{t} \rho+\nabla \cdot \mathbf{J}=0
$$

- A charge-conserving current deposition is needed (Esirkepov: backup)


# Slide 5

## Leap-frog and time staggering

## Leap-frog scheme
For a field obeying
$$\frac{\partial^2 \mathrm F}{\partial\xi^2}=A(\mathrm F)$$
the derivative and the field are advanced alternately, offset by half a step:
$$\left.\frac{\Delta \mathrm F}{\Delta\xi}\right|^{n+\frac12}=\left.\frac{\Delta \mathrm F}{\Delta\xi}\right|^{n-\frac12}+A(\mathrm F^n)\,\Delta\xi,\qquad \mathrm F^{n+1}=\mathrm F^n+\left.\frac{\Delta \mathrm F}{\Delta\xi}\right|^{n+\frac12}\Delta\xi$$
- centered, second-order scheme (better than classical Euler)
- used for both the fields (FDTD) and the particle motion


![](./images/leapfrog.png)

## Staggering in time
- $\mathbf E$ (and $\rho$) known at integer steps $n\,\Delta t_{\rm sim}$
- $\mathbf B$ and $\mathbf J$ known at half steps $\left(n+\tfrac12\right)\Delta t_{\rm sim}$
- reason: $\partial_t\mathbf E$ depends on $\mathbf B$ and $\mathbf J$, and $\partial_t\mathbf B$ depends only on $\mathbf E$
- particles follow the same pattern: $\boldsymbol p_\ell$ at $n\pm\tfrac12$, $\boldsymbol r_\ell$ at $n$
- the size of the time step is bounded by the mesh size: see the CFL condition (slide 8)


# Slide 6

## Yee lattice in space

## Staggering in space
- Only one arrangement satisfies all space-time constraints between $\mathbf E,\mathbf B,\rho,\mathbf J$
- **Primal mesh:** $\mathbf E$ and $\mathbf J$ components at the center of the cell **edges** parallel to their axis
- **Dual mesh:** $\mathbf B$ components at the center of the cell **faces** perpendicular to their axis
- **Charge density $\rho$:** at the cell **corners**
- Half-integer indices ($i+\tfrac12$, ...) label these offset positions

![](./images/yee-grid.png)

## Numerical derivatives
$$\left.(\mathbb D_t F)\right|^{n}\equiv\frac{F^{n+\frac12}-F^{n-\frac12}}{\Delta t_{\rm sim}},\qquad \left.(\mathbb D_x F)\right|_{i,j,k}\equiv\frac{F_{i+\frac12,j,k}-F_{i-\frac12,j,k}}{\Delta x}$$
- $\mathbb D_y,\mathbb D_z$ defined the same way
- centered differences: each derivative lands exactly on the position of the field it updates


# Slide 7

## Discretization of Maxwell's equations

## Notation
- $F|^{n}_{i,j,k}$: component of $F$ at cell $(i,j,k)$ and step $n$ (indices may be integer or half-integer, depending on where the component lives on the Yee mesh)
- Derivatives $\mathbb D_t,\ \mathbb D_{x,y,z}$ are those defined on the previous slide

## Maxwell-Ampère: advance $\mathbf E$ from $n$ to $n+1$
$$
\tfrac{1}{c^2}(\mathbb D_t E_x)|^{n+\frac12}_{i+\frac12,j,k} = (\mathbb D_yB_z-\mathbb D_zB_y-\mu_0J_x)|^{n+\frac12}_{i+\frac12,j,k}
$$
- similarly for $y,z$: move the half spatial index to $j,k$ respectively and the $\mathbb D, B$ subscripts according to the curl operator
- Update at every $\mathbf E$ mesh point:
$$\mathbf E|^{n+1}=\mathbf E|^{n}+\Delta t_{\rm sim}\,(\mathbb D_t\mathbf E)|^{n+\frac12}$$
- Needs $\mathbf B$ and $\mathbf J$ at $n+\tfrac12$ (this is why they are staggered in time)

## Maxwell-Faraday: advance $\mathbf B$ from $n-\tfrac12$ to $n+\tfrac12$
$$
(\mathbb D_t B_x)|^{n}_{i,j+\frac12,k+\frac12} = -(\mathbb D_yE_z-\mathbb D_zE_y)|^{n}_{i,j+\frac12,k+\frac12}
$$
- similarly for $y,z$

- Update at every $\mathbf B$ mesh point:
$$\mathbf B|^{n+\frac12}=\mathbf B|^{n-\frac12}+\Delta t_{\rm sim}\,(\mathbb D_t\mathbf B)|^{n}$$
- Needs only $\mathbf E$ at $n$

## Maxwell-Thomson: $\nabla\cdot\mathbf B=0$ is preserved
$$(\mathbb D_xB_x+\mathbb D_yB_y+\mathbb D_zB_z)|^{n+\frac12}=(\mathbb D_xB_x+\mathbb D_yB_y+\mathbb D_zB_z)|^{n-\frac12}$$
- The discrete divergence of a discrete curl is exactly zero, so the divergence never changes
- If $\nabla\cdot\mathbf B=0$ initially, it stays zero at all times (to round-off)

## Maxwell-Gauss: $\nabla\cdot\mathbf E=\rho/\varepsilon_0$
$$(\mathbb D_xE_x+\mathbb D_yE_y+\mathbb D_zE_z)|^{n}_{i,j,k}-\frac{\rho|^{n}_{i,j,k}}{\varepsilon_0}=0$$
- Not solved explicitly
- Preserved in time if it holds at $t=0$ and the deposited $\rho,\mathbf J$ satisfy the discrete continuity equation:
$$\partial_t\rho+\nabla\cdot\mathbf J=0$$
- Hence the current deposition must be built to conserve charge (Esirkepov: backup)


# Slide 8

## CFL condition

## Stability of the Yee scheme
$$c\,\Delta t_{\rm sim}<\sqrt{\frac{1}{\Delta x^{-2}+\Delta y^{-2}+\Delta z^{-2}}}$$
- Meaning: light must not travel further than the mesh can transmit information in one iteration (about one cell)
- 1D: $c\,\Delta t_{\rm sim}<\Delta x$
- Cubic cells in $d$ dimensions: $c\,\Delta t_{\rm sim}<\Delta x/\sqrt d$ (2D: $\Delta x/\sqrt2$, 3D: $\Delta x/\sqrt3$)
- If violated: numerical modes grow exponentially
- Since $v<c$, a macroparticle moves less than one cell per iteration
- Gather and deposit stencils therefore stay local


# Slide 9

## Boris pusher

## Lorentz force on the momentum
$$\frac{d\boldsymbol p_\ell}{dt}=q_\ell\left[\mathbf E+\frac{\boldsymbol p_\ell}{m_\ell\gamma_\ell}\times\mathbf B\right]$$
- Two effects: a **translation** (by $\mathbf E$) and a **rotation** (by $\mathbf B$)
- They do not commute, so the order matters
- Boris idea: half translation, full rotation, half translation
- Input: $\boldsymbol p_\ell^{\,n-\frac12}$ and fields $\mathbf E^n,\mathbf B^n$ interpolated at $\boldsymbol r_\ell^{\,n}$
- Why not a simple explicit Euler step? It does not conserve $|\boldsymbol p|$ in a magnetic field
  * Euler with $\mathbf E=0$: $\boldsymbol p^{n+1}=\boldsymbol p^n+\Delta\boldsymbol p$, $\Delta\boldsymbol p=q\Delta t\,\frac{\boldsymbol p^n}{m\gamma^n}\times\mathbf B$
  * $|\boldsymbol p^{n+1}|^2=|\boldsymbol p^n|^2+2\,\boldsymbol p^n\cdot\Delta\boldsymbol p+|\Delta\boldsymbol p|^2$; the mixed term is zero since $\Delta\boldsymbol p\perp\boldsymbol p^n$ (here "cross term" means the mixed term of the square, not the cross product)
  * so $|\boldsymbol p^{n+1}|^2=|\boldsymbol p^n|^2+|\Delta\boldsymbol p|^2>|\boldsymbol p^n|^2$ (Pythagoras): the particle spirals outward and gains energy, although $\mathbf B$ does no work


![](./images/boris-pusher.png)

## Step 1: first half electric kick
$$\boldsymbol p_\ell^{\,n-}=\boldsymbol p_\ell^{\,n-\frac12}+\frac{\Delta t_{\rm sim}}{2}\,q_\ell\,\mathbf E^n$$

## Step 2: full magnetic rotation
$$\boldsymbol p_\ell^{\,n+}=\boldsymbol p_\ell^{\,n-}+q_\ell\,\Delta t_{\rm sim}\,\frac{\boldsymbol p_\ell^{\,n+}+\boldsymbol p_\ell^{\,n-}}{2\,m_\ell\,\gamma_\ell^{\,n}}\times\mathbf B^n,\qquad \gamma_\ell^{\,n}=\sqrt{1+\left|\frac{\boldsymbol p_\ell^{\,n-}}{m_\ell c}\right|^2}$$
- $\mathbf B$ does no work, so $|\boldsymbol p_\ell^{\,n+}|=|\boldsymbol p_\ell^{\,n-}|$ and $\gamma$ is unchanged by the rotation 
- The relation is **implicit**: the unknown $\boldsymbol p_\ell^{\,n+}$ appears on both sides
- With a few extra algebraic steps it can be rewritten as an **explicit** update (two successive cross products, using two rotation vectors built from $\mathbf B^n$)
- Result: a pure rotation of $\boldsymbol p_\ell^{\,n-}$, with no linear system to solve per particle

## Step 3: second half electric kick
$$\boldsymbol p_\ell^{\,n+\frac12}=\boldsymbol p_\ell^{\,n+}+\frac{\Delta t_{\rm sim}}{2}\,q_\ell\,\mathbf E^n$$

## Position update (leap-frog)
$$(\mathbb D_t\boldsymbol r_\ell)|^{n+\frac12}=\frac{\boldsymbol p_\ell^{\,n+\frac12}}{m_\ell\,\gamma_\ell^{\,n+\frac12}},\qquad \gamma_\ell^{\,n+\frac12}=\sqrt{1+\left|\frac{\boldsymbol p_\ell^{\,n+\frac12}}{m_\ell c}\right|^2}$$
$$\boldsymbol r_\ell^{\,n+1}=\boldsymbol r_\ell^{\,n}+\Delta t_{\rm sim}\,(\mathbb D_t\boldsymbol r_\ell)|^{n+\frac12}$$

## Remarks
- Second-order accurate, time-reversible, volume-preserving in phase space
- Standard choice in PIC codes thanks to its low cost and good long-time behavior


# Slide 10

## The PIC loop (one iteration)


![](./images/pic-loop.png)
Known at the start of iteration $n$: $\boldsymbol r^{n}$, $\boldsymbol p^{n-\frac12}$, $\mathbf E^{n}$, $\mathbf B^{n-\frac12}$

1. **Faraday:** $\mathbf B^{n-\frac12}\to\mathbf B^{n+\frac12}$ using $\mathbf E^{n}$; then $\mathbf B^{n}\approx\tfrac12(\mathbf B^{n-\frac12}+\mathbf B^{n+\frac12})$
2. **Gather:** interpolate $\mathbf E^{n},\mathbf B^{n}$ at the particle positions $\boldsymbol r_\ell^{n}$
3. **Push (Boris):** $\boldsymbol p^{n-\frac12}\to\boldsymbol p^{n+\frac12}$, then $\boldsymbol r^{n}\to\boldsymbol r^{n+1}$
4. **Deposit (Esirkepov):** compute $\mathbf J^{n+\frac12}$ from the displacement $\boldsymbol r^{n+1}-\boldsymbol r^{n}$
5. **Ampère:** $\mathbf E^{n}\to\mathbf E^{n+1}$ using $\mathbf B^{n+\frac12}$ and $\mathbf J^{n+\frac12}$

## Remarks
- Each quantity is used at the time level where it is naturally defined (leap-frog staggering)
- Cost is dominated by the particle steps (gather, push, deposit), proportional to the number of macroparticles
- Constraints: CFL for steps 1 and 5, charge conservation for step 4


# Conclusion

## What PIC solves, and what it does not
- PIC is a numerical method for the collisionless Vlasov-Maxwell model: macroparticles follow the characteristics, fields live on the Yee mesh
- It approaches Vlasov-Maxwell for many macroparticles and small $\Delta x,\Delta t$
- At finite resolution it carries numerical noise and numerical collisionality, which decrease with more macroparticles per Debye sphere
- Vlasov itself is a physical approximation of the exact $N$-body description (Klimontovich), valid when $n_e\lambda_D^3\gg1$ and $\nu_cT_{\rm sim}\ll1$
- A PIC run is itself a Klimontovich-like system of macroparticles, hence the numerical noise and collisionality
- The two descriptions are different in nature: single realization with all scales versus smooth statistical average
- Physical collisions are not included by default (separate Monte Carlo module in Smilei)

## Numerical constraints to remember
- CFL: $c\,\Delta t<\Delta x/\sqrt d$
- Resolve $\lambda_D$ and $1/\omega_p$ with $\Delta x$ and $\Delta t$
- Charge-conserving current deposition (Esirkepov) keeps Gauss's law satisfied



# Backup

## Esirkepov method: principle and weights

## Goal
- Deposit $\mathbf J$ such that the discrete continuity equation holds **exactly**, for each macroparticle
- Particle of charge $q$ (weight included) moving from $\boldsymbol r^{n}$ to $\boldsymbol r^{n+1}$ (given by the pusher)
- $S^{0}_{ijk}$, $S^{1}_{ijk}$: dimensionless shape weights at the old and new positions, products of 1D weights; $\Delta S=S^1-S^0$; $\Delta V=\Delta x\Delta y\Delta z$
- Charge on the mesh: $\rho^{n}_{ijk}=q\,S^0_{ijk}/\Delta V$
- Required:
$$\frac{J_{x}|_{i+\frac12,j,k}-J_{x}|_{i-\frac12,j,k}}{\Delta x}+\frac{J_{y}|_{i,j+\frac12,k}-J_{y}|_{i,j-\frac12,k}}{\Delta y}+\frac{J_{z}|_{i,j,k+\frac12}-J_{z}|_{i,j,k-\frac12}}{\Delta z}=-\frac{q\,\Delta S_{ijk}}{\Delta t_{\rm sim}\,\Delta V}$$

## Idea: split $\Delta S$ into one term per direction
$$\Delta S_{ijk}=W^x_{ijk}+W^y_{ijk}+W^z_{ijk}$$
- Each direction then obeys a 1D recursion:
$$J_x|_{i+\frac12,j,k}=J_x|_{i-\frac12,j,k}-\frac{q}{\Delta t_{\rm sim}\,\Delta y\,\Delta z}\,W^x_{ijk}$$
- and cyclically for $J_y$, $J_z$
- Weights:
$$W^x_{ijk}=\Delta S^x_i\left[S^0_{y,j}S^0_{z,k}+\tfrac12\Delta S^y_jS^0_{z,k}+\tfrac12S^0_{y,j}\Delta S^z_k+\tfrac13\Delta S^y_j\Delta S^z_k\right]$$
- $W^y,W^z$: cyclic permutation of $(x,y,z)$

## Algorithm for one particle
1. Compute the 1D weights at $\boldsymbol r^n$ and $\boldsymbol r^{n+1}$ on the union of their supports
2. Compute $W^x,W^y,W^z$ on that stencil
3. Cumulative sum of $W^x$ along $x$ (starting from $J_x=0$ at the edge of the stencil), same for $y,z$
4. Add the result to the global $\mathbf J$ arrays (atomic or per-patch accumulation)

## Remarks
- $\mathbf J$ is obtained at $n+\tfrac12$, on the Yee positions, from the displacement $\boldsymbol r^{n+1}-\boldsymbol r^n$
- $\sum_i\Delta S^x_i=0$ (the weights always sum to 1), so the cumulative sums vanish outside the stencil
- Thanks to the CFL condition the particle moves less than one cell, so the stencil has at most $\alpha+2$ points per direction
