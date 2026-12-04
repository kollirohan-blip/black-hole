/**
 * Reference Schwarzschild black hole physics module (G = c = 1, rs = 1, M = 0.5).
 *
 * Exports:
 *   - deflection(b)
 *   - traceRay(pos, dir, opts)
 *   - redshiftFactor(r, hitDir, point?)
 *   - diskTemperature(r)
 *   - blackbodyRGB(kelvin)
 *
 * CommonJS + browser global UMD wrapper.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.GeodesicPhysics = factory();
  }
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

  // Physical constants in geometric units (G = c = 1, Schwarzschild radius rs = 1)
  const RS = 1.0;
  const M = 0.5 * RS; // 0.5
  const R_PHOTON = 1.5 * RS; // 1.5
  const BC = 1.5 * Math.sqrt(3) * RS; // 3 * sqrt(3) / 2 = 2.598076211353316...
  const R_IN = 3.0 * RS; // ISCO = 6M = 3
  const R_OUT = 15.0 * RS; // Outer disk radius = 15
  const R_CAPTURE = 1.0001 * RS;

  /**
   * Carlson symmetric elliptic integral of the first kind:
   *   R_F(x, y, z) = (1/2) * integral_0^inf dt / sqrt((t+x)(t+y)(t+z))
   * using the duplication theorem (DLMF 19.36).
   * Accurate to machine precision (~1e-16) for x, y, z >= 0 (at most one zero).
   */
  function carlsonRF(x, y, z) {
    for (let i = 0; i < 40; i++) {
      const sx = Math.sqrt(x);
      const sy = Math.sqrt(y);
      const sz = Math.sqrt(z);
      const lam = sx * sy + sy * sz + sz * sx;
      x = 0.25 * (x + lam);
      y = 0.25 * (y + lam);
      z = 0.25 * (z + lam);
      const mu = (x + y + z) / 3;
      const X = (mu - x) / mu;
      const Y = (mu - y) / mu;
      const Z = (mu - z) / mu;
      if (Math.max(Math.abs(X), Math.abs(Y), Math.abs(Z)) < 0.0025) {
        const e2 = X * Y - Z * Z;
        const e3 = X * Y * Z;
        return (
          (1 - e2 / 10 + e3 / 14 + (e2 * e2) / 24 - (3 * e2 * e3) / 44) /
          Math.sqrt(mu)
        );
      }
    }
    return 1 / Math.sqrt((x + y + z) / 3);
  }

  /**
   * 1. deflection(b)
   *
   * Total bending angle (radians) of a photon coming from infinity with impact
   * parameter b, leaving to infinity. Returns null if b <= bc (captured).
   *
   * Exact integral in u = rs / r (here rs = 1):
   *   Delta_phi = 2 * integral_0^{u1} du / sqrt(1/b^2 - u^2 + u^3)
   *   deflection(b) = Delta_phi - pi
   *
   * Factoring the cubic u^3 - u^2 + 1/b^2 = (u - u0)(u - u1)(u - u2) with
   * roots u0 < 0 < u1 < 2/3 < u2 via the trigonometric solution:
   *   cos(3*theta) = 1 - 2*(bc/b)^2  =>  theta = (2/3)*asin(bc/b) in (0, pi/3)
   *   u_k = 1/3 + (2/3)*cos(theta + 2*pi*k/3)
   * Expressing u1, -u0, and root differences with sin(theta), sin(theta/2),
   * and psi = pi/3 - theta = (4/3)*asin(sqrt((b - bc)/(2b))) avoids
   * floating-point cancellation both as b -> bc+ and as b -> infinity.
   * Reducing to Legendre's incomplete elliptic integral F(phi0, k) and
   * evaluating via Carlson's R_F removes the endpoint singularity analytically.
   */
  function deflection(b) {
    if (typeof b !== 'number' || Number.isNaN(b) || b <= BC) {
      return null;
    }
    if (!Number.isFinite(b)) {
      return 0;
    }

    const eta = BC / b;
    let theta;
    let psi;
    if (eta > 0.5) {
      const delta = (b - BC) / b;
      psi = (4 / 3) * Math.asin(Math.sqrt(0.5 * delta));
      theta = Math.PI / 3 - psi;
    } else {
      theta = (2 / 3) * Math.asin(eta);
      psi = Math.PI / 3 - theta;
    }

    const sTheta = Math.sin(theta);
    const sHalf = Math.sin(0.5 * theta);
    const invSqrt3 = 1 / Math.sqrt(3);

    const u1 = (2 / 3) * sHalf * sHalf + sTheta * invSqrt3;
    const negU0 = sTheta * invSqrt3 - (2 / 3) * sHalf * sHalf;
    const u2 = 1 - (4 / 3) * sHalf * sHalf;

    const u2MinusU1 = 2 * invSqrt3 * Math.sin(psi);
    const u1MinusU0 = 2 * invSqrt3 * sTheta;
    const u2MinusU0 = 2 * invSqrt3 * Math.sin(Math.PI / 3 + theta);

    const sin2Phi0 = (u2MinusU0 * u1) / (u1MinusU0 * u2);
    const cos2Phi0 = (u2MinusU1 * negU0) / (u1MinusU0 * u2);

    const deltaPhi =
      ((4 * Math.sqrt(sin2Phi0)) / Math.sqrt(u2MinusU0)) *
      carlsonRF(cos2Phi0, u2MinusU1 / u2, 1);

    return deltaPhi - Math.PI;
  }

  /**
   * Single RK4 step for the Binet null geodesic ODE:
   *   du/dphi = v
   *   dv/dphi = 1.5 * rs * u^2 - u
   */
  function rk4StepBinet(u, v, h) {
    const f1 = v;
    const g1 = 1.5 * RS * u * u - u;

    const u2 = u + 0.5 * h * f1;
    const v2 = v + 0.5 * h * g1;
    const f2 = v2;
    const g2 = 1.5 * RS * u2 * u2 - u2;

    const u3 = u + 0.5 * h * f2;
    const v3 = v + 0.5 * h * g2;
    const f3 = v3;
    const g3 = 1.5 * RS * u3 * u3 - u3;

    const u4 = u + h * f3;
    const v4 = v + h * g3;
    const f4 = v4;
    const g4 = 1.5 * RS * u4 * u4 - u4;

    return [
      u + (h / 6) * (f1 + 2 * f2 + 2 * f3 + f4),
      v + (h / 6) * (g1 + 2 * g2 + 2 * g3 + g4),
    ];
  }

  function unitDirAtPhi(phi, u, v, e1, e2) {
    const c = Math.cos(phi);
    const s = Math.sin(phi);
    // r_hat = c * e1 + s * e2, phi_hat = -s * e1 + c * e2
    // dx/dphi proportional to -v * r_hat + u * phi_hat
    const vx = -v * (c * e1[0] + s * e2[0]) + u * (-s * e1[0] + c * e2[0]);
    const vy = -v * (c * e1[1] + s * e2[1]) + u * (-s * e1[1] + c * e2[1]);
    const vz = -v * (c * e1[2] + s * e2[2]) + u * (-s * e1[2] + c * e2[2]);
    const len = Math.hypot(vx, vy, vz);
    return [vx / len, vy / len, vz / len];
  }

  function posAtPhi(phi, r, e1, e2) {
    const c = Math.cos(phi);
    const s = Math.sin(phi);
    return [
      r * (c * e1[0] + s * e2[0]),
      r * (c * e1[1] + s * e2[1]),
      r * (c * e1[2] + s * e2[2]),
    ];
  }

  /**
   * 2. traceRay(pos, dir, opts)
   *
   * Traces an exact Schwarzschild null geodesic from pos in coordinate direction dir
   * using the Binet equation u'' + u = 1.5 * rs * u^2 integrated with RK4 in the
   * orbital plane spanned by pos and dir.
   *
   * Returns the first of:
   *   - { fate: 'disk', r, point: [x, y, z], hitDir: [dx, dy, dz] }
   *   - { fate: 'captured' }
   *   - { fate: 'escaped', dir: [dx, dy, dz] }
   */
  function traceRay(pos, dir, opts) {
    const options = opts || {};
    const rEscape = options.rEscape !== undefined ? options.rEscape : 1000;
    const maxPhi = options.maxPhi !== undefined ? options.maxPhi : 20 * Math.PI;
    const onStep = typeof options.onStep === 'function' ? options.onStep : null;

    const r0 = Math.hypot(pos[0], pos[1], pos[2]);
    if (r0 <= R_CAPTURE) {
      return { fate: 'captured' };
    }

    const dLen = Math.hypot(dir[0], dir[1], dir[2]);
    if (dLen === 0) {
      throw new Error('traceRay: dir must be non-zero');
    }
    const dHat = [dir[0] / dLen, dir[1] / dLen, dir[2] / dLen];
    const e1 = [pos[0] / r0, pos[1] / r0, pos[2] / r0];

    const dr = e1[0] * dHat[0] + e1[1] * dHat[1] + e1[2] * dHat[2];
    const dPerpVec = [
      dHat[0] - dr * e1[0],
      dHat[1] - dr * e1[1],
      dHat[2] - dr * e1[2],
    ];
    const dPerp = Math.hypot(dPerpVec[0], dPerpVec[1], dPerpVec[2]);

    // Check immediate escape if already beyond rEscape and moving outward
    if (r0 > rEscape && dr >= 0) {
      return { fate: 'escaped', dir: dHat };
    }

    // Purely radial ray (b = 0)
    if (dPerp < 1e-13) {
      if (dr < 0) {
        return { fate: 'captured' };
      }
      return { fate: 'escaped', dir: e1 };
    }

    const e2 = [
      dPerpVec[0] / dPerp,
      dPerpVec[1] / dPerp,
      dPerpVec[2] / dPerp,
    ];

    const uCap = 1 / R_CAPTURE;
    const uEsc = 1 / rEscape;

    let phi = 0;
    let u = 1 / r0;
    // dr/dphi = r0 * dr / dPerp  =>  u'(0) = -r'(0)/r0^2 = -u * dr / dPerp
    let v = (-u * dr) / dPerp;

    if (onStep) {
      onStep(r0, phi, [pos[0], pos[1], pos[2]]);
    }

    const maxSteps = 200000;
    for (let step = 0; step < maxSteps && phi < maxPhi; step++) {
      // Adaptive phi step: tight near strong field, logarithmic as u -> 0
      const hMax = 0.005;
      const hScale = (0.08 * Math.max(u, uEsc)) / Math.max(Math.abs(v), 1e-12);
      let h = Math.min(hMax, hScale, maxPhi - phi);
      if (h <= 0) break;

      const [uNext, vNext] = rk4StepBinet(u, v, h);
      const phiNext = phi + h;

      // Check y = 0 crossing in (phi, phiNext]
      // y(phi) = r(phi) * s(phi), where s(phi) = e1[1]*cos(phi) + e2[1]*sin(phi).
      // Rays strictly confined to y = 0 (e1[1] === 0 && e2[1] === 0) do not cross y = 0.
      const s0 = e1[1] * Math.cos(phi) + e2[1] * Math.sin(phi);
      const s1 = e1[1] * Math.cos(phiNext) + e2[1] * Math.sin(phiNext);
      const crossedY0 =
        s0 !== 0 && ((s0 > 0 && s1 <= 0) || (s0 < 0 && s1 >= 0));

      if (crossedY0) {
        const s0p = -e1[1] * Math.sin(phi) + e2[1] * Math.cos(phi);
        let delta = Math.atan(-s0 / s0p);
        if (delta < 0) delta = 0;
        if (delta > h) delta = h;

        const [uCross, vCross] = rk4StepBinet(u, v, delta);
        const phiCross = phi + delta;

        if (uCross >= uCap) {
          return { fate: 'captured' };
        }
        if (uCross <= uEsc && vCross < 0) {
          return {
            fate: 'escaped',
            dir: unitDirAtPhi(phiCross, uCross, vCross, e1, e2),
          };
        }

        const rCross = 1 / uCross;
        if (rCross >= R_IN && rCross <= R_OUT) {
          const point = posAtPhi(phiCross, rCross, e1, e2);
          point[1] = 0;
          return {
            fate: 'disk',
            r: rCross,
            point,
            hitDir: unitDirAtPhi(phiCross, uCross, vCross, e1, e2),
          };
        }
      }

      // Check capture (r <= 1.0001)
      if (uNext >= uCap) {
        return { fate: 'captured' };
      }

      // Check escape (r > rEscape while moving outward, v < 0)
      if (uNext <= uEsc && vNext < 0) {
        // Refine the exact crossing of u = uEsc within [0, h] via bisection
        let lo = 0;
        let hi = h;
        let uMid = uNext;
        let vMid = vNext;
        for (let iter = 0; iter < 24; iter++) {
          const mid = 0.5 * (lo + hi);
          const [um, vm] = rk4StepBinet(u, v, mid);
          uMid = um;
          vMid = vm;
          if (um > uEsc) {
            lo = mid;
          } else {
            hi = mid;
          }
        }
        const phiEsc = phi + 0.5 * (lo + hi);
        return {
          fate: 'escaped',
          dir: unitDirAtPhi(phiEsc, uMid, vMid, e1, e2),
        };
      }

      phi = phiNext;
      u = uNext;
      v = vNext;

      if (onStep) {
        const rCurr = 1 / u;
        onStep(rCurr, phi, posAtPhi(phi, rCurr, e1, e2));
      }
    }

    // Photon remained bound near the photon sphere (r = 1.5) past maxPhi
    return { fate: 'captured' };
  }

  /**
   * 3. redshiftFactor(r, hitDir, point?)
   *
   * Computes g = nu_observed / nu_emitted for light emitted from a disk element
   * in a prograde circular geodesic orbit in the equatorial plane y = 0 (angular
   * momentum along +y, i.e., counter-clockwise when viewed from +y), reaching a
   * static observer at infinity.
   *
   * Derivation of L_y / E in Schwarzschild coordinates (t, r, theta, phi):
   *   Metric in equatorial plane (theta = pi/2, dtheta = dy / r):
   *     ds^2 = -f(r) dt^2 + dr^2 / f(r) + r^2 dtheta^2 + r^2 dphi^2
   *   where f(r) = 1 - rs/r = 1 - 2M/r (rs = 1, M = 0.5).
   *
   *   Let the photon's 4-momentum be k^mu = dx^mu / dlambda, and let hitDir =
   *   d_hat = (dx/dlambda) / |dx/dlambda|_Eucl be the Euclidean unit spatial
   *   coordinate velocity vector at the emission point p = (x, 0, z) with |p| = r:
   *     k^r       = alpha * d_r,    where d_r   = (p / r) . d_hat
   *     r k^phi   = alpha * d_phi,  where d_phi = (y_hat x (p / r)) . d_hat
   *                                             = (z * d_hat_x - x * d_hat_z) / r
   *     r k^theta = alpha * d_y,    where d_y   = -d_hat_y (with d_r^2 + d_phi^2 + d_y^2 = 1)
   *
   *   Notice that the flat-space cross product (p x d_hat)_y = z*dx - x*dz gives
   *   r * d_phi = L_y / alpha, NOT L_y / E! To find E = -k_t = f(r) k^t, impose
   *   the null condition g_{mu nu} k^mu k^nu = 0:
   *     -f(r) (k^t)^2 + alpha^2 * [ d_r^2 / f(r) + (1 - d_r^2) ] = 0
   *     => E^2 = f(r)^2 (k^t)^2 = alpha^2 * [ d_r^2 + f(r)(1 - d_r^2) ]
   *                             = alpha^2 * [ 1 - (rs / r)(1 - d_r^2) ].
   *
   *   Therefore the conserved impact parameter about the +y axis is:
   *     L_y / E = (r * d_phi) / sqrt(1 - (rs / r) * (1 - d_r^2))
   *             = (z * d_hat_x - x * d_hat_z) / sqrt(1 - (rs / r) * (1 - d_r^2)).
   *
   *   For a prograde circular geodesic emitter at radius r:
   *     Omega = dphi/dt = sqrt(M / r^3),   u^t = 1 / sqrt(1 - 3M / r),
   *     g = nu_obs / nu_emit = 1 / (u^t * (1 - Omega * L_y / E)).
   *
   * Call signatures supported:
   *   - redshiftFactor(r, hitDir): scalar r, assumes canonical point [r, 0, 0]
   *     (where prograde orbital velocity is along -z: [0, 0, -1]).
   *   - redshiftFactor(r, hitDir, point): scalar r and explicit point [x, 0, z].
   *   - redshiftFactor(point, hitDir): point array [x, y, z] as first argument.
   */
  function redshiftFactor(rOrPoint, hitDir, pointOpt) {
    let r;
    let point;
    if (Array.isArray(rOrPoint)) {
      point = rOrPoint;
      r = Math.hypot(point[0], point[1], point[2]);
    } else {
      r = rOrPoint;
      point = Array.isArray(pointOpt) ? pointOpt : [r, 0, 0];
    }

    if (r <= R_PHOTON) {
      throw new Error('redshiftFactor: circular orbit requires r > 1.5');
    }

    const dLen = Math.hypot(hitDir[0], hitDir[1], hitDir[2]);
    if (dLen === 0) {
      throw new Error('redshiftFactor: hitDir must be non-zero');
    }
    const dx = hitDir[0] / dLen;
    const dy = hitDir[1] / dLen;
    const dz = hitDir[2] / dLen;

    const pLen = Math.hypot(point[0], point[1], point[2]);
    const rx = point[0] / pLen;
    const ry = point[1] / pLen;
    const rz = point[2] / pLen;

    const dr = rx * dx + ry * dy + rz * dz;
    // (p x d_hat)_y = z * dx - x * dz (projected along +y angular momentum axis)
    const rDPhi = point[2] * dx - point[0] * dz;

    const metricDenom = Math.sqrt(1 - (RS / r) * (1 - dr * dr));
    const lzOverE = rDPhi / metricDenom;

    const omega = Math.sqrt(M / (r * r * r));
    const ut = 1 / Math.sqrt(1 - (3 * M) / r);

    return 1 / (ut * (1 - omega * lzOverE));
  }

  /**
   * 4. diskTemperature(r)
   *
   * Novikov-Thorne / Shakura-Sunyaev thin disk relative temperature profile:
   *   T(r) propto [ r^-3 * (1 - sqrt(rIn / r)) ]^(1/4)
   * Normalized so max over [rIn, rOut] is 1 (peak at r_peak = (49/36) * rIn).
   * Returns 0 outside [rIn, rOut].
   */
  const R_PEAK = (49 / 36) * R_IN;
  const PEAK_TERM = Math.pow(R_PEAK, -3) * (1 - Math.sqrt(R_IN / R_PEAK));

  function diskTemperature(r) {
    if (typeof r !== 'number' || Number.isNaN(r) || r <= R_IN || r > R_OUT) {
      return 0;
    }
    const term = Math.pow(r, -3) * (1 - Math.sqrt(R_IN / r));
    return Math.pow(term / PEAK_TERM, 0.25);
  }

  // Analytic CIE 1931 2-degree Color Matching Functions
  // (Wyman, Sloan & Shirley 2013, JCGT Vol. 2, No. 2)
  function cieX(lambdaNm) {
    const t1 = (lambdaNm - 599.8) * (lambdaNm < 599.8 ? 0.0264 : 0.0323);
    const t2 = (lambdaNm - 442.0) * (lambdaNm < 442.0 ? 0.0624 : 0.0374);
    const t3 = (lambdaNm - 501.1) * (lambdaNm < 501.1 ? 0.049 : 0.0382);
    return (
      1.056 * Math.exp(-0.5 * t1 * t1) +
      0.362 * Math.exp(-0.5 * t2 * t2) -
      0.065 * Math.exp(-0.5 * t3 * t3)
    );
  }

  function cieY(lambdaNm) {
    const t1 = (lambdaNm - 568.8) * (lambdaNm < 568.8 ? 0.0213 : 0.0247);
    const t2 = (lambdaNm - 530.9) * (lambdaNm < 530.9 ? 0.0613 : 0.0322);
    return 0.821 * Math.exp(-0.5 * t1 * t1) + 0.286 * Math.exp(-0.5 * t2 * t2);
  }

  function cieZ(lambdaNm) {
    const t1 = (lambdaNm - 437.0) * (lambdaNm < 437.0 ? 0.0845 : 0.0278);
    const t2 = (lambdaNm - 459.0) * (lambdaNm < 459.0 ? 0.0385 : 0.0725);
    return 1.217 * Math.exp(-0.5 * t1 * t1) + 0.681 * Math.exp(-0.5 * t2 * t2);
  }

  /**
   * 5. blackbodyRGB(kelvin)
   *
   * Integrates Planck's law over 380-780 nm (2 nm trapezoidal rule) against the
   * Wyman, Sloan & Shirley (2013) analytic CIE 1931 2-degree color matching
   * functions, converts CIE XYZ to linear sRGB (IEC 61966-2-1 D65 matrix),
   * clamps negative out-of-gamut components to 0, and normalizes so max = 1.
   */
  function blackbodyRGB(kelvin) {
    if (
      typeof kelvin !== 'number' ||
      !Number.isFinite(kelvin) ||
      kelvin <= 0
    ) {
      return [0, 0, 0];
    }

    // Second radiation constant c2 = h*c/k_B in nm * K
    const C2 = 1.438776877e7;
    const lambdaMin = 380;
    const lambdaMax = 780;
    const step = 2;
    // Factor out exp(aMin) at lambdaMax to prevent underflow/overflow at extreme T
    const aMin = C2 / (lambdaMax * kelvin);

    let X = 0;
    let Y = 0;
    let Z = 0;

    for (let lam = lambdaMin; lam <= lambdaMax; lam += step) {
      const w = lam === lambdaMin || lam === lambdaMax ? 0.5 : 1.0;
      const x = C2 / (lam * kelvin);
      const b =
        (Math.exp(aMin - x) / (Math.pow(lam, 5) * -Math.expm1(-x))) * w;
      X += b * cieX(lam);
      Y += b * cieY(lam);
      Z += b * cieZ(lam);
    }

    // CIE XYZ -> linear sRGB (D65)
    let r = 3.2404542 * X - 1.5371385 * Y - 0.4985314 * Z;
    let g = -0.969266 * X + 1.8760108 * Y + 0.041556 * Z;
    let b = 0.0556434 * X - 0.2040259 * Y + 1.0572252 * Z;

    r = Math.max(0, r);
    g = Math.max(0, g);
    b = Math.max(0, b);

    const maxComp = Math.max(r, g, b);
    if (maxComp === 0) {
      return [0, 0, 0];
    }
    return [r / maxComp, g / maxComp, b / maxComp];
  }

  return {
    RS,
    M,
    R_PHOTON,
    BC,
    R_IN,
    R_OUT,
    deflection,
    traceRay,
    redshiftFactor,
    diskTemperature,
    blackbodyRGB,
  };
});
