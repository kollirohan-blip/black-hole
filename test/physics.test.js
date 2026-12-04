'use strict';

const {
  RS,
  M,
  BC,
  R_IN,
  R_OUT,
  deflection,
  traceRay,
  redshiftFactor,
  diskTemperature,
  blackbodyRGB,
} = require('../physics/geodesic.js');

let passed = 0;
let failed = 0;

function check(name, condition, detail) {
  if (condition) {
    passed++;
    console.log(`PASS: ${name}`);
  } else {
    failed++;
    console.error(`FAIL: ${name}${detail ? ' -- ' + detail : ''}`);
  }
}

function approxEq(a, b, tol) {
  return Math.abs(a - b) <= tol;
}

function relEq(a, b, relTol) {
  const denom = Math.max(Math.abs(a), Math.abs(b), 1e-30);
  return Math.abs(a - b) / denom <= relTol;
}

// Independent numerical quadrature reference for deflection(b) using
// Gauss-Legendre-like composite Simpson on u = u1 * (1 - t^2) in [0, 1]
function independentDeflection(b) {
  // Solve u^3 - u^2 + 1/b^2 = 0 for smallest positive root u1 in (0, 2/3)
  let lo = 0;
  let hi = 2 / 3;
  const invB2 = 1 / (b * b);
  for (let i = 0; i < 80; i++) {
    const mid = 0.5 * (lo + hi);
    const val = invB2 - mid * mid + mid * mid * mid;
    if (val > 0) lo = mid;
    else hi = mid;
  }
  const u1 = 0.5 * (lo + hi);
  // Factor f(u) = (u1 - u)(u^2 + (u1 - 1)*u + u1*(u1 - 1)?)
  // Exact quadratic quotient: f(u)/(u1 - u) = u1^2 - u1 + (u1 - 1)*u + ... wait:
  // (1/b^2 - u^2 + u^3) = (u1 - u) * (u1^2/u1?):
  // Since u1^3 - u1^2 + 1/b^2 = 0 => 1/b^2 = u1^2 - u1^3,
  // 1/b^2 - u^2 + u^3 = (u1^2 - u^2) - (u1^3 - u^3)
  //                   = (u1 - u) * [ (u1 + u) - (u1^2 + u1*u + u^2) ].
  // With u = u1*(1 - t^2), u1 - u = u1*t^2, du = -2*u1*t dt:
  // integral = 2*sqrt(u1) * int_0^1 dt / sqrt(u1 + u - u1^2 - u1*u - u^2)
  const N = 4000;
  const dt = 1 / N;
  let sum = 0;
  for (let i = 0; i <= N; i++) {
    const t = i * dt;
    const w = i === 0 || i === N ? 1 : i % 2 === 1 ? 4 : 2;
    const u = u1 * (1 - t * t);
    const q = u1 + u - (u1 * u1 + u1 * u + u * u);
    sum += w / Math.sqrt(q);
  }
  const integral = 2 * Math.sqrt(u1) * (sum * dt) / 3;
  return 2 * integral - Math.PI;
}

// ---------------------------------------------------------------------------
// 1. deflection(b)
// ---------------------------------------------------------------------------
console.log('\n--- deflection(b) ---');

check('deflection(2.598) is null (captured)', deflection(2.598) === null);
check('deflection(bc) is null (captured)', deflection(BC) === null);
check('deflection(0) is null (captured)', deflection(0) === null);

const d2599 = deflection(2.599);
check(
  'deflection(2.599) is finite and positive',
  typeof d2599 === 'number' && Number.isFinite(d2599) && d2599 > 0,
  `got ${d2599}`
);

const d27 = deflection(2.7);
const d261 = deflection(2.61);
const d25981 = deflection(2.5981);
check(
  'deflection grows monotonically and without bound as b -> bc+',
  d27 < d261 && d261 < d2599 && d2599 < d25981 && d25981 > 10,
  `d(2.7)=${d27.toFixed(3)}, d(2.61)=${d261.toFixed(3)}, d(2.599)=${d2599.toFixed(3)}, d(2.5981)=${d25981.toFixed(3)}`
);

for (const b of [2.7, 3, 5, 10, 100, 1000, 10000]) {
  const got = deflection(b);
  const ref = independentDeflection(b);
  const rel = Math.abs(got - ref) / ref;
  check(
    `deflection(${b}) matches independent quadrature to < 1e-8 relative`,
    rel < 1e-8,
    `got=${got}, ref=${ref}, rel=${rel.toExponential(2)}`
  );
}

// Weak field: 2*rs/b + (15*pi/16)*(rs/b)^2, error is O((rs/b)^3)
for (const b of [100, 1000, 10000]) {
  const got = deflection(b);
  const weak2 = (2 * RS) / b + ((15 * Math.PI) / 16) * Math.pow(RS / b, 2);
  const nextOrder = (16 / 3) * Math.pow(RS / b, 3);
  const diff = Math.abs(got - weak2);
  check(
    `deflection(${b}) matches weak-field 2nd-order expansion to O((rs/b)^3)`,
    relEq(diff, nextOrder, 0.05),
    `diff=${diff.toExponential(4)}, expected O(3rd)=${nextOrder.toExponential(4)}`
  );
}

// ---------------------------------------------------------------------------
// 2. traceRay: photon sphere, deflection agreement, radial rays, disk hits
// ---------------------------------------------------------------------------
console.log('\n--- traceRay(pos, dir, opts) ---');

// Photon sphere: tangential launch at r = 1.5 stays near r = 1.5 for >= 1 full loop
{
  let maxErr = 0;
  let maxPhiSeen = 0;
  const res = traceRay([1.5, 0, 0], [0, 0, -1], {
    maxPhi: 4 * Math.PI,
    onStep: (r, phi) => {
      if (phi <= 2 * Math.PI + 0.01) {
        maxErr = Math.max(maxErr, Math.abs(r - 1.5));
      }
      maxPhiSeen = Math.max(maxPhiSeen, phi);
    },
  });
  check(
    'photon fired tangentially at r=1.5 stays within 1e-6 of r=1.5 for >= 1 full loop',
    maxPhiSeen >= 2 * Math.PI && maxErr < 1e-6,
    `maxPhi=${maxPhiSeen.toFixed(3)}, maxErr=${maxErr.toExponential(2)}, fate=${res.fate}`
  );
}

// Photon fired tangentially at r = 1.5 + 1e-4 completes > 1 full loop before escaping
{
  let maxPhiSeen = 0;
  const res = traceRay([1.5 + 1e-4, 0, 0], [0, 0, -1], {
    maxPhi: 20 * Math.PI,
    rEscape: 200,
    onStep: (_r, phi) => {
      maxPhiSeen = Math.max(maxPhiSeen, phi);
    },
  });
  check(
    'photon fired tangentially at r=1.5+1e-4 loops > 2*pi before escaping',
    res.fate === 'escaped' && maxPhiSeen > 2 * Math.PI,
    `fate=${res.fate}, maxPhi=${maxPhiSeen.toFixed(3)}`
  );
}

// traceRay agrees with deflection(b) for several b
// Launch in y = 0 plane from pos = [-R, 0, b] with dir = [1, 0, 0] (R = 1e5).
// Incoming ray travels along +x at z = +b, bends toward the black hole (-z),
// and asymptotically leaves along [cos(alpha), 0, -sin(alpha)], i.e., at angle
// (pi - alpha) relative to the incoming radial vector [-1, 0, 0].
{
  const R = 1e5;
  for (const b of [2.7, 3.5, 5, 10, 50, 100]) {
    const res = traceRay([-R, 0, b], [1, 0, 0], { rEscape: R });
    const alpha = deflection(b);
    const expectedDir = [Math.cos(alpha), 0, -Math.sin(alpha)];
    const dot =
      res.dir[0] * expectedDir[0] +
      res.dir[1] * expectedDir[1] +
      res.dir[2] * expectedDir[2];
    const angleErr = Math.acos(Math.max(-1, Math.min(1, dot)));
    // Finite-R geometry correction is O(b/R + rs/R) <= 1e-3 at b=100, <= 1e-4 at b<=10
    const tol = (2 * b + 4) / R + 1e-5;
    check(
      `traceRay agrees with deflection(${b}) (angle error < ${tol.toExponential(1)})`,
      res.fate === 'escaped' && angleErr < tol,
      `fate=${res.fate}, alpha=${alpha.toFixed(6)}, angleErr=${angleErr.toExponential(2)}`
    );
  }

  // Inclined 3D orbital plane (b = 20 > rOut so it does not intersect the disk)
  const bInc = 20;
  const tilt = 0.6; // radians around x-axis
  const posInc = [-R, -bInc * Math.sin(tilt), bInc * Math.cos(tilt)];
  const resInc = traceRay(posInc, [1, 0, 0], { rEscape: R });
  const alphaInc = deflection(bInc);
  const expectedInc = [
    Math.cos(alphaInc),
    Math.sin(tilt) * Math.sin(alphaInc),
    -Math.cos(tilt) * Math.sin(alphaInc),
  ];
  const dotInc =
    resInc.dir[0] * expectedInc[0] +
    resInc.dir[1] * expectedInc[1] +
    resInc.dir[2] * expectedInc[2];
  const errInc = Math.acos(Math.max(-1, Math.min(1, dotInc)));
  check(
    'traceRay in inclined 3D plane agrees with deflection(20)',
    resInc.fate === 'escaped' && errInc < 1e-3,
    `fate=${resInc.fate}, angleErr=${errInc.toExponential(2)}`
  );
}

// Radial rays
{
  const cap1 = traceRay([10, 0, 0], [-1, 0, 0]);
  const cap2 = traceRay([3, 4, 5], [-3, -4, -5]);
  check('radial ray inward on +x is captured', cap1.fate === 'captured');
  check('radial ray inward (3D diagonal) is captured', cap2.fate === 'captured');

  const esc1 = traceRay([10, 0, 0], [1, 0, 0]);
  const esc2 = traceRay([3, 4, 5], [3, 4, 5]);
  const norm = Math.hypot(3, 4, 5);
  check(
    'radial ray outward on +x escapes along +x',
    esc1.fate === 'escaped' &&
      approxEq(esc1.dir[0], 1, 1e-12) &&
      approxEq(esc1.dir[1], 0, 1e-12) &&
      approxEq(esc1.dir[2], 0, 1e-12)
  );
  check(
    'radial ray outward (3D diagonal) escapes along radial direction',
    esc2.fate === 'escaped' &&
      approxEq(esc2.dir[0], 3 / norm, 1e-12) &&
      approxEq(esc2.dir[1], 4 / norm, 1e-12) &&
      approxEq(esc2.dir[2], 5 / norm, 1e-12)
  );
}

// Disk intersection & non-disk crossings
{
  // Ray crossing y = 0 inside disk [3, 15]
  const hit = traceRay([8, 10, 0], [0, -1, 0]);
  check(
    'vertical ray at x=8 hits disk with y=0, r in [3,15], unit hitDir',
    hit.fate === 'disk' &&
      hit.r >= R_IN &&
      hit.r <= R_OUT &&
      hit.point[1] === 0 &&
      approxEq(Math.hypot(...hit.hitDir), 1, 1e-12),
    `fate=${hit.fate}, r=${hit.r}`
  );

  // Ray crossing y = 0 outside rOut (> 15) should NOT stop at disk
  const missOut = traceRay([25, 10, 0], [0, -1, 0]);
  check(
    'vertical ray at x=25 crosses y=0 outside rOut and escapes',
    missOut.fate === 'escaped',
    `fate=${missOut.fate}`
  );

  // Ray crossing y = 0 inside rIn (< 3) should NOT stop at disk (gets captured for b < bc)
  const missIn = traceRay([2, 10, 0], [0, -1, 0]);
  check(
    'vertical ray at x=2 crosses y=0 inside rIn and is captured',
    missIn.fate === 'captured',
    `fate=${missIn.fate}`
  );
}

// ---------------------------------------------------------------------------
// 3. redshiftFactor(r, hitDir)
// ---------------------------------------------------------------------------
console.log('\n--- redshiftFactor(r, hitDir) ---');

for (const r of [3, 6, 15]) {
  const expected = Math.sqrt(1 - (3 * M) / r);
  const gPlusY = redshiftFactor(r, [0, 1, 0]);
  const gMinusY = redshiftFactor(r, [0, -1, 0]);
  check(
    `redshiftFactor(${r}, [0, ±1, 0]) face-on = sqrt(1 - 3M/r)`,
    approxEq(gPlusY, expected, 1e-12) && approxEq(gMinusY, expected, 1e-12),
    `g+=${gPlusY}, g-=${gMinusY}, expected=${expected}`
  );
}

// At canonical point [r, 0, 0], CCW motion viewed from +y is along -z ([0, 0, -1])
{
  const gAlong = redshiftFactor(6, [0, 0, -1]);
  const gAgainst = redshiftFactor(6, [0, 0, 1]);
  check(
    'emission straight along orbital motion at r=6 is blueshifted (g > 1)',
    gAlong > 1,
    `gAlong=${gAlong}`
  );
  check(
    'emission straight against orbital motion at r=6 is redshifted (g < 1)',
    gAgainst < 1,
    `gAgainst=${gAgainst}`
  );

  // Explicit 3D point consistency: at [0, 0, 6] (+z), CCW motion is along +x ([1, 0, 0])
  const gAlongZ = redshiftFactor(6, [1, 0, 0], [0, 0, 6]);
  check(
    'redshiftFactor with explicit point [0,0,6] matches canonical [6,0,0]',
    approxEq(gAlongZ, gAlong, 1e-12),
    `gAlongZ=${gAlongZ}, gAlong=${gAlong}`
  );
}

// Large-r limit approaches special-relativistic Doppler factor 1 / (gamma * (1 - beta * cosTheta))
// Note: gravitational redshift is M/r = 0.5/r, so at r = 1e7 (M/r = 5e-8) GR and SR agree to < 1e-6;
// at intermediate large r = 1e5, GR matches sqrt(1 - 2M/r) * srDoppler to < 1e-8.
{
  const rLarge = 1e7;
  const beta = Math.sqrt(M / rLarge);
  const gamma = 1 / Math.sqrt(1 - beta * beta);
  const dirs = [
    [0, 0, -1],
    [0, 0, 1],
    [1, 1, -1],
    [-2, 1, 3],
  ];
  for (const d of dirs) {
    const len = Math.hypot(...d);
    const cosTheta = -d[2] / len; // dot with orbital motion [0, 0, -1]
    const srDoppler = 1 / (gamma * (1 - beta * cosTheta));
    const grFactor = redshiftFactor(rLarge, d);
    check(
      `redshiftFactor at r=${rLarge} for dir [${d}] matches SR Doppler to < 1e-6`,
      relEq(grFactor, srDoppler, 1e-6),
      `gr=${grFactor}, sr=${srDoppler}`
    );
  }
}

// End-to-end camera -> disk -> redshiftFactor asymmetry check:
// Camera at [0, 15, 40]: photons emitted from approaching side (-x, velocity +z toward camera)
// are blueshifted compared to receding side (+x, velocity -z away from camera).
{
  const cam = [0, 15, 40];
  const targetApp = [-6, 0, 0];
  const targetRec = [6, 0, 0];
  const dirApp = [targetApp[0] - cam[0], targetApp[1] - cam[1], targetApp[2] - cam[2]];
  const dirRec = [targetRec[0] - cam[0], targetRec[1] - cam[1], targetRec[2] - cam[2]];
  const hitApp = traceRay(cam, dirApp);
  const hitRec = traceRay(cam, dirRec);
  // traceRay goes camera -> disk, so photon emission direction (disk -> camera) is -hitDir
  const gApp = redshiftFactor(
    hitApp.r,
    [-hitApp.hitDir[0], -hitApp.hitDir[1], -hitApp.hitDir[2]],
    hitApp.point
  );
  const gRec = redshiftFactor(
    hitRec.r,
    [-hitRec.hitDir[0], -hitRec.hitDir[1], -hitRec.hitDir[2]],
    hitRec.point
  );
  check(
    'end-to-end traceRay -> redshiftFactor: approaching side (-x) is blueshifted relative to receding side (+x)',
    hitApp.fate === 'disk' && hitRec.fate === 'disk' && gApp > gRec && gApp > 1 && gRec < 1,
    `gApp=${gApp.toFixed(4)}, gRec=${gRec.toFixed(4)}`
  );
}

// ---------------------------------------------------------------------------
// 4. diskTemperature(r)
// ---------------------------------------------------------------------------
console.log('\n--- diskTemperature(r) ---');

const rPeak = (49 / 36) * R_IN;
check('diskTemperature(rIn) === 0', diskTemperature(R_IN) === 0);
check('diskTemperature(2.5) === 0 (inside rIn)', diskTemperature(2.5) === 0);
check('diskTemperature(15.5) === 0 (outside rOut)', diskTemperature(15.5) === 0);
check(
  'diskTemperature peaks at (49/36)*rIn with value 1',
  approxEq(diskTemperature(rPeak), 1, 1e-12) &&
    diskTemperature(rPeak - 0.01) < 1 &&
    diskTemperature(rPeak + 0.01) < 1,
  `T(peak)=${diskTemperature(rPeak)}`
);
check(
  'diskTemperature(rOut) is positive and < 1',
  diskTemperature(R_OUT) > 0 && diskTemperature(R_OUT) < 1
);

// ---------------------------------------------------------------------------
// 5. blackbodyRGB(kelvin)
// ---------------------------------------------------------------------------
console.log('\n--- blackbodyRGB(kelvin) ---');

const rgb6500 = blackbodyRGB(6500);
check(
  'blackbodyRGB(6500) is close to white (all components > 0.9, max === 1)',
  approxEq(Math.max(...rgb6500), 1, 1e-12) &&
    rgb6500[0] > 0.9 &&
    rgb6500[1] > 0.9 &&
    rgb6500[2] > 0.9,
  `rgb=${rgb6500.map((c) => c.toFixed(4))}`
);

const rgb3000 = blackbodyRGB(3000);
check(
  'blackbodyRGB(3000) is orange-red (r > g > b, max === 1)',
  approxEq(Math.max(...rgb3000), 1, 1e-12) &&
    rgb3000[0] > rgb3000[1] &&
    rgb3000[1] > rgb3000[2],
  `rgb=${rgb3000.map((c) => c.toFixed(4))}`
);

const rgb15000 = blackbodyRGB(15000);
check(
  'blackbodyRGB(15000) is bluish (b > g > r, max === 1)',
  approxEq(Math.max(...rgb15000), 1, 1e-12) &&
    rgb15000[2] > rgb15000[1] &&
    rgb15000[1] > rgb15000[0],
  `rgb=${rgb15000.map((c) => c.toFixed(4))}`
);

const rgbZero = blackbodyRGB(0);
check(
  'blackbodyRGB(0) returns [0, 0, 0]',
  rgbZero[0] === 0 && rgbZero[1] === 0 && rgbZero[2] === 0
);

const rgbCold = blackbodyRGB(100);
const rgbHot = blackbodyRGB(100000);
check(
  'blackbodyRGB handles extreme temperatures (100 K and 100000 K) without NaN/Inf',
  rgbCold.every((c) => Number.isFinite(c) && c >= 0 && c <= 1) &&
    approxEq(Math.max(...rgbCold), 1, 1e-12) &&
    rgbHot.every((c) => Number.isFinite(c) && c >= 0 && c <= 1) &&
    approxEq(Math.max(...rgbHot), 1, 1e-12)
);

// ---------------------------------------------------------------------------
// Summary
// ---------------------------------------------------------------------------
console.log(`\nTotal: ${passed} passed, ${failed} failed`);
if (failed > 0) {
  process.exit(1);
}
