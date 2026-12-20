# Physics

The rider is a point mass on a space curve $\vec r(s)$, where $s$ is arc length, $\vec T = \dfrac{d\vec r}{ds}$ is the unit tangent, and $\vec\kappa = \dfrac{d\vec T}{ds}$ is the curvature vector.

From

$$
m\,\vec a = \vec N + m\,\vec g \qquad\text{with}\qquad \vec a = \ddot s\,\vec T + \dot s^{\,2}\,\vec\kappa
$$

it follows that:

**Equation of motion (along the path):**

$$
\ddot s = \vec g\cdot\vec T \;-\; \operatorname{sgn}(\dot s)\,\frac{\mu\,|\vec N|}{m} \;-\; (k_L + k_R)\,\dot s^{\,2}
$$

**Constraint force per unit mass:**

$$
\frac{\vec N}{m} = \dot s^{\,2}\,\vec\kappa \;-\; \bigl(\vec g - (\vec g\cdot\vec T)\,\vec T\bigr)
$$

## Forces and effects

* **Coulomb friction:** $F_R = \mu\,|\vec N|$. On the spiral, $|\vec N|$ grows with $\dot s^{\,2}/R$, so friction grows quadratically with speed, which leads to a terminal speed.
* **Air resistance:** $k_L = \dfrac{\rho\, c_w\, A}{2\,m}$
* **Rollers (slide 2):** Each idle roller (thin-walled tube, $I = m_r r^2$) is accelerated by sliding friction to $\omega = v/r$. It gains $\tfrac12 I\omega^2$, and the same amount again is converted to heat (the classic "conveyor belt" result). Per roller, $\Delta E = I\omega^2 = m_r v^2$. With roller spacing $d$:

  $$
  F_{\text{rollers}} = \frac{m_r\, v^2}{d} \qquad\Rightarrow\qquad k_R = \frac{m_r}{m\,d}
  $$

  Instead of $\mu$, only the small bearing friction $\mu_{\text{bearing}}$ acts.
* **Lift-off (slides 1–3, planar curves):** If $\vec N\cdot\hat n < 0$ (where $\hat n$ is the surface normal pointing up), the slide would have to pull the rider down. The rider instead flies ballistically until they meet the track again. On landing, the normal component of the velocity is lost (fully inelastic collision).

## Integration

Symplectic Euler method, $\Delta t = 10^{-4}\,\text{s}$.

## Scenarios

* **Ideal:** $\mu = 0$, no air, no roller losses → the brachistochrone (2) wins.
* **Realistic:** $\mu = 0.2$ (denim on stainless steel), air resistance, aluminium rollers → a different result.
