
# Slide 1

## Klimintovich (exact, discrete)

$$\mathcal N_s(\boldsymbol r,\boldsymbol p,t)=\sum_{i}\delta\big(\boldsymbol r-\boldsymbol r_i(t)\big)\,\delta\big(\boldsymbol p-\boldsymbol p_i(t)\big)$$
$$\partial_t \mathcal N_s+\frac{\boldsymbol p}{m_s\gamma}\cdot\nabla_{\boldsymbol r}\mathcal N_s+q_s\left[\mathbf E^m+\frac{\boldsymbol p}{m_s\gamma}\times\mathbf B^m\right]\cdot\nabla_{\boldsymbol p}\mathcal N_s=0 .$$
- where $E^m,B^m$ are full microscopic fields
- they are sourced by exact:
$$
\rho=\sum_s q_s\int\mathcal N_s\,d^3p , \quad \mathbf J=\sum_s q_s\int \frac{\boldsymbol p}{m_s\gamma}\mathcal N_s\,d^3p
$$

## Collisionless Vlasov (averaged, smooth)

$$\partial_t f_s+\frac{\boldsymbol p}{m_s\gamma}\cdot\nabla_{\boldsymbol r} f_s+q_s\left[\mathbf E^m_{(0)}+\frac{\boldsymbol p}{m_s\gamma}\times\mathbf B^m_{(0)}\right]\cdot\nabla_{\boldsymbol p} f_s=0 $$
- where $f_s = \langle \mathcal N_s \rangle$
- fields are sourced by smooth $\rho, J$ build from $f_s$
- $E^m_{(0)}, B^m_{(0)}$ are smooth macroscopic fields from taking the ensemble average of the microscopic fields:
$$
\mathbf E^m_{(0)}=\langle\mathbf E^m\rangle , \quad \mathbf B^m_{(0)}=\langle\mathbf B^m\rangle
$$
- sourced by the smooth densities built from $f_s$:
$$\rho=\sum_s q_s\int f_s\,d^3p,\qquad \mathbf J=\sum_s q_s\int \frac{\boldsymbol p}{m_s\gamma}\,f_s\,d^3p$$


![](./images/kinetic-to-pic.png)
# Slide 2

## Why can the right-hand side be dropped?

Split into mean + fluctuation:
$$\mathcal N_s=f_s+\delta\mathcal N_s,\qquad \mathbf E^m=\mathbf E^m_{(0)}+\delta\mathbf E,\qquad \mathbf B^m=\mathbf B^m_{(0)}+\delta\mathbf B$$

Averaging Klimontovich gives:
$$
\partial_t f_s+\frac{\boldsymbol p}{m_s\gamma}\cdot\nabla_{\boldsymbol r} f_s+q_s\left[\mathbf E^m_{(0)}+\frac{\boldsymbol p}{m_s\gamma}\times\mathbf B^m_{(0)}\right]\cdot\nabla_{\boldsymbol p} f_s=
\\ -q_s\Big\langle\Big[\delta\mathbf E+\frac{\boldsymbol p}{m_s\gamma}\times\delta\mathbf B\Big]\cdot\nabla_{\boldsymbol p}\,\delta\mathcal N_s\Big\rangle
$$

- right-hand side = **collision term** (correlated fluctuations)
- Vlasov: this term is neglected

## Two flavors of Coulomb interaction
- **Collective (long-range):** smooth field from many distant particles, $\mathbf E^m_{(0)},\mathbf B^m_{(0)}$
- **Binary (close-range):** sharp kicks from nearby particles, $\delta\mathbf E,\delta\mathbf B$

## Screening and validity
- Opposite charges cancel a particle's field beyond the Debye length:
$$\lambda_D=\sqrt{\frac{\varepsilon_0 k_B T_e}{n_e e^2}}$$
- where $n_e$ is the electron number density
- If $n_e\lambda_D^3\gg1$: many particles per Debye sphere, so single close encounters are small corrections
- Collective field dominates, so the collision term is negligible
- If not (dense, cold plasma, long times): collisions must be added back
- PIC: macroparticles sample $f_s$ and follow Vlasov-like dynamics (mean fields only, collisions neglected); not exactly Vlasov, since the finite particle number adds numerical noise
- Formally it could reach the Klimontovich description only with $w_\ell=1$ and resolved Coulomb interactions, which is not done in practice.



# Slide 3

## Macroparticles and shape functions

PIC samples the distribution with macroparticles:
$$f_s(\boldsymbol r,\boldsymbol p,t)\simeq\sum_\ell w_\ell\,\delta\big(\boldsymbol p-\boldsymbol p_\ell(t)\big)\,\mathcal S_\alpha(\boldsymbol r)$$
- $w_\ell$: statistical weight (number of real particles represented)
- $\mathcal S_\alpha$: shape factor of order $\alpha$ (finite spatial extent of the macroparticle)
- momentum stays a delta; only space is spread

## Shape factor
- Product of 1D shape factors:
$$\mathcal S_\alpha(\boldsymbol r)=\mathcal S_\alpha(x)\times\mathcal S_\alpha(y)\times\mathcal S_\alpha(z)$$
- Built by $(\alpha+1)$ successive convolutions of the order-0 shape:
$$\mathcal S_\alpha(\xi)=\underbrace{\big[\mathcal S_0*\cdots*\mathcal S_0\big]}_{\times(\alpha+1)}(\xi),\qquad \mathcal S_0(\xi)=\mathcal H\!\left(\tfrac{\xi}{\Delta\xi}-\tfrac12\right)\mathcal H\!\left(\tfrac12-\tfrac{\xi}{\Delta\xi}\right)$$
- $\mathcal H$: Heaviside step function, $\Delta\xi=\Delta x,\Delta y,\Delta z$
- Extent: a few mesh cells, comparable to (ideally smaller than) $\lambda_D$


![](./images/shape_func.jpg)

## Fields felt by a macroparticle
- Shape-weighted field (low-frequency part, $\mathbf E^m_{(0)},\mathbf B^m_{(0)}$):
$$\mathbf E(\boldsymbol r_\ell,t)\equiv\iiint\mathbf E^m(\boldsymbol r_\ell-\boldsymbol r',t)\,\mathcal S_\alpha(\boldsymbol r_\ell-\boldsymbol r')\,d^3r',\qquad \mathbf B\ \text{same}$$
- $\boldsymbol r_\ell$: center of macroparticle $\ell$
- $\boldsymbol r'$: displacement scanning the particle's volume
- $\mathcal S_\alpha$: weight, normalized to $\int\mathcal S_\alpha\,d^3r=1$
- Numerically (field interpolation): weighted sum over only the $(\alpha+1)^3$ cells under the shape:
$$\mathbf E(\boldsymbol r_\ell)\approx\sum_{i,j,k}\mathbf E\big|_{i,j,k}\;\mathcal S_\alpha(\boldsymbol r_\ell-\boldsymbol r_{i,j,k})$$
- $(i,j,k)$: mesh indices
- $\mathbf E|_{i,j,k}$: field stored on the mesh
- $\boldsymbol r_{i,j,k}$: position of that mesh point
- $\mathcal S_\alpha=0$ outside a small support, so the sum is not over the whole grid
- Example (1D, $\alpha=1$): particle 30% of the way from $i$ to $i+1$ gives $E=0.7\,E_i+0.3\,E_{i+1}$

## Same shape for charge and current projection
$$\rho(\boldsymbol r,t)=\sum_\ell q_\ell\,\mathcal S_\alpha(\boldsymbol r-\boldsymbol r_\ell),\qquad \mathbf J(\boldsymbol r,t)=\sum_\ell\frac{q_\ell\boldsymbol p_\ell}{m_\ell\gamma_\ell}\,\mathcal S_\alpha(\boldsymbol r-\boldsymbol r_\ell)$$
- Particle to mesh (deposition), evaluated at the same few cells
- Same weights for gathering (mesh to particle) and deposition (particle to mesh) keep the scheme consistent
- simple projection does not satisfy the continuity equation:

$$
\partial_{t} \rho+\nabla \cdot \mathbf{J}=0
$$


## Slide 4

## Yee grid and leap-frog algorithm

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

## Staggering in space: the Yee lattice
- Only one arrangement satisfies all space-time constraints between $\mathbf E,\mathbf B,\rho,\mathbf J$
- **Primal mesh:** $\mathbf E$ and $\mathbf J$ components at the center of the cell **edges** parallel to their axis
- **Dual mesh:** $\mathbf B$ components at the center of the cell **faces** perpendicular to their axis
- **Charge density $\rho$:** at the cell **corners**
- Half-integer indices ($i+\tfrac12$, ...) label these offset positions

![](./images/yee-grid.jpg)

## Numerical derivatives
$$\left.(\mathbb D_t F)\right|^{n}\equiv\frac{F^{n+\frac12}-F^{n-\frac12}}{\Delta t_{\rm sim}},\qquad \left.(\mathbb D_x F)\right|_{i,j,k}\equiv\frac{F_{i+\frac12,j,k}-F_{i-\frac12,j,k}}{\Delta x}$$
- $\mathbb D_y,\mathbb D_z$ defined the same way
- centered differences: each derivative lands exactly on the position of the field it updates

# Slide 5

## Discretization of Maxwell's equations

## Notation
- $F|^{n}_{i,j,k}$: component of $F$ at cell $(i,j,k)$ and step $n$ (indices may be integer or half-integer, depending on where the component lives on the Yee mesh)
- Time derivative, centered on step $n$:
$$(\mathbb D_t F)|^{n}_{i,j,k}\equiv\frac{F|^{n+\frac12}_{i,j,k}-F|^{n-\frac12}_{i,j,k}}{\Delta t_{\rm sim}}$$
- Space derivative, centered on cell $(i,j,k)$:
$$(\mathbb D_x F)|^{n}_{i,j,k}\equiv\frac{F|^{n}_{i+\frac12,j,k}-F|^{n}_{i-\frac12,j,k}}{\Delta x}$$
- $\mathbb D_y,\ \mathbb D_z$ defined the same way

## Maxwell-Ampère: advance $\mathbf E$ from $n$ to $n+1$
$$
\tfrac{1}{c^2}(\mathbb D_t E_x)|^{n+\frac12}_{i+\frac12,j,k} = (\mathbb D_yB_z-\mathbb D_zB_y-\mu_0J_x)|^{n+\frac12}_{i+\frac12,j,k}
$$
- similarly for $y,z$: move the half spacial index to $j,k$ resp and $\mathbb D, B$ subscripts according to the curl operator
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
- Satisfied automatically if the discrete charge conservation holds:
$$\partial_t\rho+\nabla\cdot\mathbf J=0$$
- Hence the current deposition must be built to conserve charge (Esirkepov)

# Slide 6

## Boris pusher

## Lorentz force on the momentum
$$\frac{d\boldsymbol p_\ell}{dt}=q_\ell\left[\mathbf E+\frac{\boldsymbol p_\ell}{m_\ell\gamma_\ell}\times\mathbf B\right]$$
- Two effects: a **translation** (by $\mathbf E$) and a **rotation** (by $\mathbf B$)
- They do not commute, so the order matters
- Boris idea: half translation, full rotation, half translation
- Input: $\boldsymbol p_\ell^{\,n-\frac12}$ and fields $\mathbf E^n,\mathbf B^n$ interpolated at $\boldsymbol r_\ell^{\,n}$


![](./images/boris-pusher.jpg)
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
- Alternatives exist that behave better in some regimes, for example for relativistic drifts in crossed $\mathbf E$ and $\mathbf B$ (Vay 2008, Higuera-Cauchy, Zenitani-Kato 2020)
- Some pushers add QED or radiation-reaction corrections for extreme fields
