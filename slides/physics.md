# Physics of the four slides

**Question:** a rider starts at rest at the top of a slide and slides under gravity. Which slide gets them to the bottom first?

**Approach:** write Newton's second law for the rider, split it into the direction along the track and the direction perpendicular to it, and solve the resulting equation of motion numerically.

## Notation

Vectors are marked with an arrow, for example ${\vec r}$. Scalars and unit vectors have no arrow. Quantities are in SI units.

### Physical quantities

| Symbol | Meaning | Unit |
|---|---|---|
| ${s}$ | arc length: distance travelled along the track | m |
| ${v = \dot s = \frac{ds}{dt}}$ | speed along the track (a scalar) | m/s |
| ${\ddot s = \frac{dv}{dt}}$ | tangential acceleration | m/s² |
| ${\vec r(s)}$ | position on the track at arc length ${s}$ | m |
| ${\vec T=\frac{d\vec r}{ds}}$ | unit tangent: points along the track, length 1 | 1 |
| ${\vec\kappa=\frac{d\vec T}{ds}}$ | curvature vector: points towards the centre of the bend | 1/m |
| ${\kappa=\lvert\vec\kappa\rvert=\frac{1}{\rho}}$ | curvature; ${\rho}$ is the radius of curvature | 1/m |
| ${\hat n}$ | unit normal of the surface, pointing up (planar slides 1–3 only) | 1 |
| ${s}$ | arc length, the distance travelled along the track | m/s |
| ${v = \dot s = \dfrac{ds}{dt}}$ | speed along the track | m/s |
| ${\ddot s = \dfrac{dv}{dt}}$ | tangential acceleration | m/s² |

### Track geometry

| Symbol | Meaning |
|---|---|
| ${\vec r(s)}$ | position on the track at arc length ${s}$ |
| ${\vec T = \dfrac{d\vec r}{ds}}$ | unit tangent. It points along the track and has length 1 |
|${\vec\kappa = \dfrac{d\vec T}{ds}}$ | curvature vector. It points towards the centre of the bend. Its length ${\kappa = 1/\rho}$ is the curvature, where ${\rho}$ is the radius of curvature of the track at that point |
| ${\hat n}$ | unit normal of the surface, pointing up. Used only for the planar slides 1 to 3 |

**Why ${d\vec r/ds}$ is the unit tangent**

Observe that a secant  from ${s}$ to ${(s + \Delta s)}$ is

$$
(\vec s + \Delta \vec s) - \vec s
$$

If ${\Delta s}$ is arbitrarily small, we have:

$$
\lim_{\Delta s \to 0} \frac{(\vec s + \Delta \vec s) - \vec s}{\Delta s} = \frac{d \vec s}{ds} = \hat T
$$

if we now let 

 ${d\vec r}$ is a small displacement along the track, and ${ds}$ is the arc length of that same piece. For a small piece the arc length equals the straight-line length, so ${|d\vec r| = ds}$. Dividing gives ${|d\vec r/ds| = 1}$. The displacement ${d\vec r}$ lies along the track, and the track direction at a point is the tangent, so ${d\vec r/ds}$ points along the tangent.



**Forces and rider**

* ${m}$: mass of the rider [kg].
* ${\vec g = (0,0,-G)}$: gravitational acceleration, with ${G = 9.81\ \mathrm{m/s^2}}$.
* ${\vec N}$: normal force. This is the part of the track's contact force that is perpendicular to the track. It presses the rider onto the track. ${|\vec N|}$ is its magnitude.
* ${\mu}$: sliding friction coefficient (dimensionless).
* ${k_L}$, ${k_R}$: drag per unit mass from air resistance and from rollers [1/m]. They are defined in the Forces section.

**Rollers and air (defined where used)**

* ${\rho}$, ${c_w}$, ${A}$: air density, drag coefficient and frontal area.
* ${m_r}$, ${r}$, ${I}$, ${\omega}$, ${d}$: roller mass, roller radius, moment of inertia, angular velocity and roller spacing.
* ${\mu_{\text{bearing}}}$: friction coefficient of the roller bearings.

**Two symbols with other meanings in the code**

* ${R_{\text{cyc}}}$ (cycloid, slide 2) and ${R_{\text{helix}}}$ (spiral, slide 4) are geometric radii of those curves. They are not the curvature radius ${\rho}$.
* In `slides.py`, `N` also means the number of sample points. That is unrelated to ${\vec N}$.

## 1. Kinematics: how the acceleration splits

The rider's position on the track is ${\vec r(s(t))}$, with ${s(t)}$ the arc length at time ${t}$. The velocity vector is the time derivative of position. By the chain rule, ${\frac{d\vec r}{dt} = \frac{d\vec r}{ds}\,\frac{ds}{dt}}$, so

$$
\frac{d\vec r}{dt} = \dot s\,\vec T .
$$


Here ${v = \dot s}$ is the scalar speed along the track (a number, not a vector), so the velocity vector is ${\dot s\,\vec T}$.

Differentiating once more with the chain rule, ${\frac{d\vec T}{dt} = \frac{d\vec T}{ds}\,\dot s = \vec\kappa\,\dot s}$, gives

$$
\vec a = \ddot s\,\vec T + \dot s^{\,2}\,\vec\kappa .
$$

The first term is the change in speed. The second term is the change in direction, which is the acceleration needed to follow a bend. It exists even at constant speed, which is why the curvature matters.

## 2. Forces

Four forces act on the rider. Each one is needed for a specific reason.

* **Gravity**, ${m\vec g}$. It pulls the rider down. Only its component along the track, ${\vec g\cdot\vec T}$, makes the rider speed up or slow down.
* **Normal force**, ${\vec N}$. The track can push the rider, but it cannot pull. This force is whatever is needed to keep the rider on the track. Its value is not given in advance. It follows from the perpendicular part of Newton's law (section 4).
* **Friction**, ${-\operatorname{sgn}(v)\,\mu\,|\vec N|\,\vec T}$. The Coulomb model says that sliding friction is proportional to the pressing force and opposes the motion. Here ${\operatorname{sgn}(v)}$ is ${+1}$ for ${v>0}$ and ${-1}$ for ${v<0}$.
* **Drag**, ${-m\,(k_L + k_R)\,v^2\,\vec T}$. Air resistance and roller losses grow with the square of the speed and oppose the motion. Dividing by ${m}$ gives the per-mass coefficients:
  * ${k_L = \frac{\rho\, c_w\, A}{2\,m}}$ for air resistance, the usual quadratic drag ${\tfrac12\rho c_w A v^2}$ per unit mass.
  * ${k_R = \frac{m_r}{m\,d}}$ for rollers, derived in section 5.

## 3. Newton's second law

Newton's second law says that mass times acceleration equals the sum of the forces:

$$
m\,\vec a = m\,\vec g + \vec N - \operatorname{sgn}(v)\,\mu\,|\vec N|\,\vec T - m\,(k_L + k_R)\,v^2\,\vec T .
$$

Because the track is curved, this is one vector equation with two independent directions: the tangent ${\vec T}$ and the plane perpendicular to it. It can be split into two scalar equations, one per direction. We use the fact that ${\vec N}$ has no component along ${\vec T}$ (friction is already accounted for separately).

## 4. Splitting into two equations

**(a) Along the track.** Take the dot product with ${\vec T}$. Using ${\vec T\cdot\vec T = 1}$ and ${\vec T\cdot\vec\kappa = 0}$ (the tangent has constant length, so its derivative is perpendicular to it), the curvature term drops out, and ${\vec N}$ drops out too:

$$
\ddot s = \vec g\cdot\vec T \;-\; \operatorname{sgn}(v)\,\frac{\mu\,|\vec N|}{m} \;-\; (k_L + k_R)\,v^2 .
$$

This is the equation of motion. Each term has a clear role:

* ${\vec g\cdot\vec T}$: gravity pulling along the track (positive when going downhill).
* ${-\operatorname{sgn}(v)\,\mu\,|\vec N|/m}$: friction, which slows the rider down.
* ${-(k_L + k_R)\,v^2}$: drag, which slows the rider down more at higher speed.

To solve it, we also need ${|\vec N|}$.

**(b) Perpendicular to the track.** Solve the full equation for ${\vec N}$. Subtracting the tangential part of ${m\vec g}$ and the tangential friction and drag, which are all along ${\vec T}$, leaves only the perpendicular part:

$$
\frac{\vec N}{m} = v^2\,\vec\kappa \;-\; \vec g_\perp ,\qquad \vec g_\perp = \vec g - (\vec g\cdot\vec T)\,\vec T .
$$

Each term has a clear meaning:

* ${v^2\,\vec\kappa}$: the centripetal term. A faster rider on a tighter bend needs a larger inward push. The track must provide it.
* ${\vec g_\perp}$: the part of gravity pointing into the track. The track must support it, so it adds to ${\vec N}$.

Taking the magnitude gives the friction input, ${|\vec N|/m = |v^2\vec\kappa - \vec g_\perp|}$.

**Why this matters.** The friction depends on ${|\vec N|}$, and ${|\vec N|}$ depends on ${v}$. So friction is not a fixed force: it grows with speed. On the spiral the centripetal term dominates, ${|\vec N|/m \approx v^2\kappa}$, so friction grows roughly with ${v^2}$.

## 5. The individual slides

**Slide 1 (straight ramp) and slide 3 (dip and hump).** These are planar curves, so they can lift off. If ${\vec N\cdot\hat n < 0}$, the track would have to pull the rider down, which it cannot do. The rider then leaves the track and moves ballistically under gravity and air drag. The rider lands when the flight path meets the track. On landing, the velocity is projected onto the new tangent ${\vec T}$. The component perpendicular to the track is lost, which is a fully inelastic landing.

**Slide 2 (roller cycloid).** The track is a cycloid, the curve traced by a point on a circle rolling along a line. The brachistochrone is the curve that takes the least time between two points under gravity, and it is a cycloid. A cycloid through the start ${(0, H)}$ and the end ${(L_{12}, 0)}$ has the parametric form

$$
x = R_{\text{cyc}}\,(\varphi - \sin\varphi), \qquad z = H - R_{\text{cyc}}\,(1 - \cos\varphi) ,
$$

with ${\varphi}$ the rolling angle. The end condition fixes ${\varphi_e}$ through ${L_{12}/H = (\varphi_e - \sin\varphi_e)/(1 - \cos\varphi_e)}$, which is solved numerically by bisection. Then ${R_{\text{cyc}} = H/(1 - \cos\varphi_e)}$.

The track is made of rollers that spin freely. Each roller is set spinning by the rider's sliding friction. A thin-walled roller has ${I = m_r r^2}$. For rolling without slipping, ${\omega = v/r}$.

* The roller gains kinetic energy ${\tfrac12 I\omega^2 = \tfrac12 m_r v^2}$.
* The same amount is lost as heat in the sliding contact, so each roller costs ${\Delta E = I\omega^2 = m_r v^2}$ in total.
* With roller spacing ${d}$, the energy lost per unit distance is ${F_{\text{rollers}} = m_r v^2/d}$. This is a force, and it is the rollers' drag.
* Dividing by ${m}$ gives ${k_R = m_r/(m\,d)}$, which is the value used in the equation of motion.

Because the rider no longer slides on a fixed surface, the sliding friction ${\mu}$ is replaced by the much smaller bearing friction ${\mu_{\text{bearing}}}$.

**Slide 4 (spiral).** The track is a helix with radius ${R_{\text{helix}}}$ and total height ${H}$ over ${N_{\text{turns}}}$ turns. Its curvature is

$$
\kappa = \frac{R_{\text{helix}}}{R_{\text{helix}}^2 + c^2}, \qquad c = \frac{H}{2\pi N_{\text{turns}}},
$$

where ${c}$ is the height gained per radian. The centripetal term keeps ${|\vec N|}$ large, so friction grows with speed. This gives a **terminal speed**. Setting ${\ddot s = 0}$ and using ${|\vec N|/m \approx v^2\kappa}$ gives a rough estimate:

$$
v_{\text{t}}^2 \approx \frac{\vec g\cdot\vec T}{\mu\,\kappa + k_L + k_R} .
$$

## 6. Integration

The equation of motion is solved with the symplectic (semi-implicit) Euler method with time step ${\Delta t = 10^{-4}\,\mathrm{s}}$:

1. Compute ${|\vec N|}$ and the forces at the current position.
2. Update the speed: ${v_{n+1} = v_n + \ddot s(s_n, v_n)\,\Delta t}$.
3. Update the position with the new speed: ${s_{n+1} = s_n + v_{n+1}\,\Delta t}$.

Using the new speed in step 3 keeps the energy error small over long runs, which is why it is preferred to the plain explicit Euler method.

Two special cases are handled explicitly:

* **Static friction.** When ${v = 0}$, the rider stays put if ${|\vec g\cdot\vec T| \le \mu|\vec N|}$, because static friction holds it.
* **Lift-off** is only checked above a small speed, ${v > 0.05\ \mathrm{m/s}}$, so that numerical noise does not trigger false take-offs.

## 7. Scenarios

**Ideal.** Set ${\mu = 0}$, no air resistance and no roller losses. Then friction and drag vanish, and energy is conserved:

$$
\tfrac12 v^2 = G\,(H - z) \qquad\Rightarrow\qquad v = \sqrt{2G(H - z)} .
$$

The time to the bottom is ${T = \int ds/v}$. The brachistochrone minimises this integral, so slide 2 wins. The only thing that matters is the shape of the track.

**Realistic.** Set ${\mu = 0.2}$ (denim on stainless steel), add air resistance, and use aluminium rollers with ${\mu_{\text{bearing}} = 0.02}$ and the roller drag ${k_R}$ from section 5. Friction and drag now slow the rider in different ways on each slide, so the ranking changes.

The parameter values are in `slides.py`.
