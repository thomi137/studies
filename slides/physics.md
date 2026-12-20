# Physics

The rider is modelled as a point mass sliding along a space curve $\vec r(s)$. The curve is one of the four slides in the image. We need to know how fast the rider moves along it, so we apply Newton's second law and split it into the direction along the track and the direction perpendicular to it.

## Notation

* $s$: arc length measured along the track; $\dot s$ and $\ddot s$ are speed and tangential acceleration.
* $\vec T = \dfrac{d\vec r}{ds}$: unit tangent (points along the track).
* $\vec\kappa = \dfrac{d\vec T}{ds}$: curvature vector (points towards the centre of curvature, length $\kappa = 1/R$).
* $m$: mass of the rider; $\vec g$: gravitational acceleration.
* $\vec N$: normal force, the contact force the track exerts on the rider perpendicular to the surface. It keeps the rider on the track. $|\vec N|$ is its magnitude.
* $\mu$: Coulomb friction coefficient. The friction force is $F_R = \mu\,|\vec N|$.
* $k_L$, $k_R$: drag terms per unit mass for air resistance and rollers (defined below).

## Derivation

The acceleration of the rider along the curve is

$$
\vec a = \ddot s\,\vec T + \dot s^{\,2}\,\vec\kappa .
$$

Newton's second law with the normal force, friction and gravity gives

$$
m\,\vec a = \vec N + m\,\vec g .
$$

**Perpendicular to the track.** The tangential part of $\vec a$ is removed by taking the component perpendicular to $\vec T$. Here $\vec N$ is the only force that can supply it, so $\vec N$ must be the force that makes the rider follow the curve:

$$
\frac{\vec N}{m} = \dot s^{\,2}\,\vec\kappa \;-\; \bigl(\vec g - (\vec g\cdot\vec T)\,\vec T\bigr)
$$

The first term is the centripetal acceleration needed to turn with the track. The second term is the part of gravity perpendicular to the track, which the track has to hold up.

**Along the track.** Projecting onto $\vec T$, the normal force contributes nothing. What remains is gravity along the track, minus friction and drag, which both oppose the motion:

$$
\ddot s = \vec g\cdot\vec T \;-\; \operatorname{sgn}(\dot s)\,\frac{\mu\,|\vec N|}{m} \;-\; (k_L + k_R)\,\dot s^{\,2}
$$

Substituting $\vec N$ from the perpendicular equation gives the equation of motion along the track. Because $|\vec N|$ depends on speed (through $\dot s^{\,2}\vec\kappa$), friction also depends on speed.

## Forces and effects

* **Coulomb friction:** $F_R = \mu\,|\vec N|$. On the spiral, $|\vec N|$ grows with $\dot s^{\,2}/R$, so friction grows quadratically with speed, which leads to a terminal speed.
* **Air resistance:** $k_L = \dfrac{\rho\, c_w\, A}{2\,m}$, where $\rho$ is air density, $c_w$ the drag coefficient and $A$ the frontal area.
* **Rollers (slide 2):** Each idle roller (thin-walled tube, $I = m_r r^2$, with mass $m_r$ and radius $r$) is accelerated by sliding friction to $\omega = v/r$. It gains $\tfrac12 I\omega^2$, and the same amount again is converted to heat (the classic "conveyor belt" result). Per roller, $\Delta E = I\omega^2 = m_r v^2$. With roller spacing $d$, the average force per roller is $F_{\text{rollers}} = m_r v^2 / d$. Dividing by $m$ gives $k_R = \dfrac{m_r}{m\,d}$. Instead of $\mu$, only the small bearing friction $\mu_{\text{bearing}}$ acts on the rollers.
* **Lift-off (slides 1–3, planar curves):** If $\vec N\cdot\hat n < 0$, where $\hat n$ is the surface normal pointing up, the track would have to pull the rider down. The rider instead flies ballistically until they meet the track again. On landing, the normal component of the velocity is lost (fully inelastic collision).

## Integration

Symplectic Euler method, time step $\Delta t = 10^{-4}\,\mathrm{s}$.

## Scenarios

* **Ideal:** $\mu = 0$, no air, no roller losses. The brachistochrone (slide 2) wins.
* **Realistic:** $\mu = 0.2$ (denim on stainless steel), air resistance, aluminium rollers. The result differs from the ideal case.
