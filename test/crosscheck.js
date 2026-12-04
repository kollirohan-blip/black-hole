// Checks the GPU shader's light tracing (via its line-for-line JS copy, physics/shader-mirror.js) against Gemini's exact
// reference (physics/geodesic.js). Fires a grid of camera rays from several camera positions and compares, ray by ray:
// what the ray hits (disk, hole or sky), where it hits the disk, the redshift there, and the direction it leaves in.
// Run: node test/crosscheck.js   (exits 1 if the shader is off by more than the limits below)
'use strict';
const mirror = require('../physics/shader-mirror.js');
const exact = require('../physics/geodesic.js');

const norm = (a) => { const l = Math.hypot(...a); return a.map((x) => x / l); };
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const angle = (a, b) => Math.acos(Math.min(1, Math.max(-1, norm(a).reduce((s, x, i) => s + x * norm(b)[i], 0))));

// Camera setups like the page's: default view, closer, and deep in the dive (fov 1.1 when distance < 6).
const cams = [
  { name: 'default (d=30, 10 deg above disk)', dist: 30, el: 10, fov: 0.62 },
  { name: 'close (d=12, 25 deg above)', dist: 12, el: 25, fov: 0.62 },
  { name: 'edge-on (d=20, 1 deg above)', dist: 20, el: 1, fov: 0.62 },
  { name: 'diving (d=4, 15 deg above)', dist: 4, el: 15, fov: 1.1 },
];
const N = 61; // rays per side

let worst = { rErr: 0, gErr: 0, escErr: 0 };
let fail = false;

// The comparison below starts both tracers from the shader's start direction, so check that direction on its own.
// A static observer at radius r who sees light arrive at angle a from the radial direction has, in Schwarzschild
// coordinates, dr : r dphi = sqrt(1 - rs/r) cos a : sin a, and impact parameter b = r sin a / sqrt(1 - rs/r).
{
  let worstDir = 0, worstB = 0;
  for (const r of [1.8, 2.5, 4, 12, 30]) for (let k = 1; k < 90; k++) {
    const a = k * Math.PI / 90, cam = [0, 0, r], d = [Math.sin(a), 0, -Math.cos(a)]; // a measured from inward radial
    const v = mirror.startVelocity(cam, d), f = Math.sqrt(1 - 1 / r);
    const want = [Math.sin(a), 0, -f * Math.cos(a)];
    worstDir = Math.max(worstDir, angle(v, want));
    // The shader's equation conserves h = |x cross v| and |v|^2 - h^2/r^3 (= speed at infinity squared), so b = h / v_inf.
    const h = Math.hypot(...cross(cam, v)), vinf = Math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2 - h * h / r ** 3);
    const b = h / vinf;
    worstB = Math.max(worstB, Math.abs(b - r * Math.sin(a) / f) / (r * Math.sin(a) / f));
  }
  console.log(`start direction vs static-observer formula: worst angle ${worstDir.toExponential(2)} rad, worst impact parameter ${worstB.toExponential(2)} rel`);
  if (worstDir > 1e-6 || worstB > 1e-9) fail = true;
}
for (const c of cams) {
  const e = c.el * Math.PI / 180;
  const cam = [0, c.dist * Math.sin(e), c.dist * Math.cos(e)];
  const fwd = norm(cam.map((x) => -x)), right = norm(cross(fwd, [0, 1, 0])), up = cross(right, fwd);
  const s = { rays: 0, same: 0, diff: [], diskN: 0, rErrs: [], gErrs: [], gRel: [], escErrs: [] };
  for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) {
    const sx = (i / (N - 1) - 0.5) * 2 * Math.tan(c.fov), sy = (j / (N - 1) - 0.5) * 2 * Math.tan(c.fov);
    const d = norm([0, 1, 2].map((k) => fwd[k] + sx * right[k] + sy * up[k]));
    const m = mirror.trace(cam, d, { firstHitOnly: true, maxSteps: 700 });
    const v = mirror.startVelocity(cam, d);
    const mFate = m.hits.length ? 'disk' : m.fate;
    const x = exact.traceRay(cam, v, { rEscape: m.fate === 'escaped' ? Math.hypot(...m.pos) : 1000 });
    s.rays++;
    if (mFate !== x.fate) { s.diff.push({ i, j, mirror: mFate, exact: x.fate, r: m.hits[0] && m.hits[0].r }); continue; }
    s.same++;
    if (x.fate === 'disk') {
      const h = m.hits[0];
      s.diskN++;
      s.rErrs.push(Math.abs(h.r - x.r));
      // The reference gives g for an observer at infinity; the camera hovers at distance c.dist and sees light
      // blueshifted by 1 / sqrt(1 - 1/r_cam) on top of that.
      const gExact = exact.redshiftFactor(x.point, x.hitDir.map((q) => -q)) / Math.sqrt(1 - 1 / c.dist);
      s.gErrs.push(Math.abs(h.g - gExact));
      s.gRel.push(Math.abs(h.g - gExact) / gExact);
    } else if (x.fate === 'escaped') {
      s.escErrs.push(angle(m.dir, x.dir));
    }
  }
  const max = (a) => a.length ? Math.max(...a) : 0;
  const pct = (a, p) => { if (!a.length) return 0; const b = [...a].sort((u, w) => u - w); return b[Math.floor(p * (b.length - 1))]; };
  console.log('\n== ' + c.name + ' ==');
  console.log(`  same fate: ${s.same}/${s.rays} (${(100 * s.same / s.rays).toFixed(2)}%)`);
  const kinds = {};
  for (const q of s.diff) { const k = q.mirror + '->' + q.exact; kinds[k] = (kinds[k] || 0) + 1; }
  if (s.diff.length) console.log('  disagreements (shader -> exact):', JSON.stringify(kinds));
  console.log(`  disk hits: ${s.diskN}; radius error median ${pct(s.rErrs, .5).toExponential(2)}, 99% ${pct(s.rErrs, .99).toExponential(2)}, max ${max(s.rErrs).toExponential(2)}`);
  console.log(`  redshift g error median ${pct(s.gRel, .5).toExponential(2)} rel, 99% ${pct(s.gRel, .99).toExponential(2)}, max ${max(s.gRel).toExponential(2)}`);
  console.log(`  escape direction error median ${pct(s.escErrs, .5).toExponential(2)} rad, 99% ${pct(s.escErrs, .99).toExponential(2)}, max ${max(s.escErrs).toExponential(2)}`);
  worst.rErr = Math.max(worst.rErr, pct(s.rErrs, .99));
  worst.gErr = Math.max(worst.gErr, pct(s.gRel, .99));
  worst.escErr = Math.max(worst.escErr, pct(s.escErrs, .99));
  if (s.same / s.rays < 0.99) fail = true;
}
// Limits: one pixel at 1600 px across a 0.62 rad half-fov is ~8e-4 rad; colour shifts under 1% are invisible.
console.log('\nworst 99th percentile: radius', worst.rErr.toExponential(2), '| g', worst.gErr.toExponential(2), '| escape angle', worst.escErr.toExponential(2), 'rad');
if (worst.rErr > 0.05 || worst.gErr > 0.01 || worst.escErr > 8e-4) fail = true;
console.log(fail ? 'FAIL' : 'PASS');
process.exit(fail ? 1 : 0);
