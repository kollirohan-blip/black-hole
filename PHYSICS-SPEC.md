# Physics module spec (for the reference implementation)

We are building a real-time, physically based black hole renderer (light bending, photon ring, accretion disk with
Doppler beaming and gravitational redshift). The GPU shader takes shortcuts for speed, so we need a slow, careful,
**tested reference** in plain JavaScript (Node + browser, CommonJS-or-global like `physics/geodesic.js`) to check it against.

## Units
Schwarzschild black hole, G = c = 1, Schwarzschild radius **rs = 1** (so mass M = 0.5). Photon sphere at r = 1.5,
critical impact parameter **bc = 3*sqrt(3)/2 = 2.598076...**, innermost stable circular orbit (ISCO) at r = 3.
Accretion disk: thin, in the equatorial plane **y = 0**, from **rIn = 3** to **rOut = 15**.

## Exports from `physics/geodesic.js`
1. `deflection(b)` — total bending angle (radians) of a photon coming from infinity with impact parameter b, leaving to
   infinity. Return `null` if b <= bc (captured). Must be accurate to 1e-6 relative for b >= 2.7 and work up to b = 1e4.
   (Hint: the exact integral over u = 1/r with the turning point, using a substitution that removes the endpoint
   singularity, is more accurate than stepping an ODE.)
2. `traceRay(pos, dir, opts)` — pos and dir are [x, y, z] arrays (dir need not be normalised). Follows the exact null
   geodesic (the orbit lies in the plane through the origin containing pos and dir; use the Binet equation
   u'' + u = 1.5 * rs * u^2, or another exact method) and returns the first of:
   - `{ fate: 'disk', r, point: [x,y,z], hitDir: [dx,dy,dz] }` when it crosses y = 0 with rIn <= r <= rOut
     (hitDir = the photon's direction of travel at the crossing, unit length),
   - `{ fate: 'captured' }` when r drops below rs (or below 1.0001),
   - `{ fate: 'escaped', dir: [dx,dy,dz] }` when r exceeds `opts.rEscape` (default 1000), with the outgoing unit direction.
   Crossings of y = 0 outside the disk radii do not stop the ray.
3. `redshiftFactor(r, hitDir)` — g = nu_observed / nu_emitted for light emitted from a disk element on a prograde
   circular geodesic orbit at radius r (orbiting counter-clockwise when viewed from +y, i.e. angular momentum along +y),
   reaching a static observer at infinity, given the photon's travel direction at emission. Use conserved quantities:
   photon energy E and angular momentum about the y axis Lz. With M = 0.5: Omega = sqrt(M / r^3),
   u^t = 1 / sqrt(1 - 3M/r), and g = 1 / (u^t * (1 - Omega * Lz/E)). Derive Lz/E from the hit point and hitDir
   correctly in Schwarzschild coordinates (it is NOT just the flat-space cross product unless you account for the metric).
   State your derivation in comments.
4. `diskTemperature(r)` — relative temperature of a thin disk: T ∝ [ r^-3 * (1 - sqrt(rIn / r)) ]^(1/4), normalised so the
   maximum over [rIn, rOut] is 1. Return 0 outside the disk.
5. `blackbodyRGB(kelvin)` — the colour of a blackbody at that temperature as linear-light RGB [r, g, b] with max
   component 1 (integrate Planck's law against the CIE 1931 colour matching functions, or use a well-known accurate
   fit; say which).

## Tests (`test/physics.test.js`, run with `node test/physics.test.js`, print each check and exit 1 on failure)
At least these, plus any you think matter:
- `deflection(b)` is null at b = 2.598 and finite at 2.599; it grows without bound as b -> bc.
- Weak field: for b = 1000 and b = 100, deflection matches 2*rs/b + (15*pi/16)*(rs/b)^2 to the right order.
- A photon fired tangentially at r = 1.5 stays near r = 1.5 for at least one full loop (photon sphere).
- `traceRay` agrees with `deflection`: a ray from far away at impact parameter b leaves at angle pi - deflection(b)
  relative to... (work out the geometry) for several b.
- Radial ray toward the hole is captured; radial ray outward escapes.
- `redshiftFactor`: face-on emission (hitDir along ±y) gives g = sqrt(1 - 3M/r); emission straight along the orbital
  motion is blueshifted (g > 1 at r = 6) and against it redshifted; at large r it approaches the special-relativistic
  Doppler result.
- `diskTemperature` peaks at r = (49/36) * rIn, is 0 at rIn, and is 1 at the peak.
- `blackbodyRGB`: 6500 K is close to white, 3000 K orange-red (r > g > b), 15000 K bluish (b > r).
