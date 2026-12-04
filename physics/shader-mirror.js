// A line-for-line JavaScript copy of the GPU shader's light tracing in index.html (same start-up, step size, RK4 step,
// disk test and redshift formula). It exists so the shader's shortcuts can be checked against the exact reference
// in physics/geodesic.js. If you change the shader, change this too.
'use strict';
const RIN = 3.0, ROUT = 15.0, M = 0.5, ESC = 120.0;
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const sc = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const len = (a) => Math.sqrt(dot(a, a));
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const mix = (a, b, t) => add(a, sc(add(b, sc(a, -1)), t));

function accel(x, h2, lensing) { const r = len(x); return sc(x, -1.5 * h2 / (r * r * r * r * r) * lensing); }

// Traces one camera ray exactly as the shader does. d is the direction the static camera sees (unit).
// Returns the first disk hit (with redshift g) or the final fate.
function trace(camPos, d, opts = {}) {
  const lensing = opts.lensing === undefined ? 1 : opts.lensing;
  const maxSteps = opts.maxSteps || 360;
  let p = camPos.slice(), r = len(p), v = d.slice();
  if (lensing > 0.5) {
    const rh = sc(p, 1 / r), ca = dot(d, rh), t = add(d, sc(rh, -ca));
    v = add(sc(rh, ca), sc(t, 1 / Math.sqrt(Math.max(1 - 1 / r, 1e-4))));
  }
  const hv = cross(p, v), h2 = dot(hv, hv);
  const hits = [];
  for (let i = 0; i < 700; i++) {
    if (i >= maxSteps) return { fate: 'maxsteps', hits, steps: i };
    r = len(p);
    const dt = Math.min(Math.max(0.07 * r, 0.015), 6.0) * (r < 3.0 ? 0.5 : 1.0);
    const p0 = p, v0 = v;
    const k1v = accel(p, h2, lensing), k1p = v;
    const k2v = accel(add(p, sc(k1p, 0.5 * dt)), h2, lensing), k2p = add(v, sc(k1v, 0.5 * dt));
    const k3v = accel(add(p, sc(k2p, 0.5 * dt)), h2, lensing), k3p = add(v, sc(k2v, 0.5 * dt));
    const k4v = accel(add(p, sc(k3p, dt)), h2, lensing), k4p = add(v, sc(k3v, dt));
    p = add(p, sc(add(add(k1p, sc(k2p, 2)), add(sc(k3p, 2), k4p)), dt / 6));
    v = add(v, sc(add(add(k1v, sc(k2v, 2)), add(sc(k3v, 2), k4v)), dt / 6));
    if (p0[1] * p[1] < 0) {
      const t = p0[1] / (p0[1] - p[1]);
      const hit = mix(p0, p, t), rr = len(hit);
      if (rr > RIN && rr < ROUT) {
        const vh = mix(v0, v, t);
        const Om = Math.sqrt(M / (rr * rr * rr));
        const Lz = -cross(hit, vh)[1];
        const obsZ = Math.sqrt(Math.max(1 - 1 / len(camPos), 1e-4)); // the hovering camera's own blueshift
        const g = Math.sqrt(1 - 3 * M / rr) / (obsZ * (1 - Om * Lz));
        hits.push({ r: rr, point: hit, photonDir: sc(vh, -1 / len(vh)), g });
        if (opts.firstHitOnly) return { fate: 'disk', hits, steps: i + 1 };
      }
    }
    if (len(p) < 1.0) return { fate: 'captured', hits, steps: i + 1 };
    if (len(p) > ESC && dot(p, v) > 0) return { fate: 'escaped', dir: sc(v, 1 / len(v)), pos: p, hits, steps: i + 1 };
  }
  return { fate: 'maxsteps', hits, steps: 700 };
}

// The coordinate direction the shader actually integrates for a camera ray (static-observer aberration applied).
function startVelocity(camPos, d) {
  const r = len(camPos), rh = sc(camPos, 1 / r), ca = dot(d, rh), t = add(d, sc(rh, -ca));
  return add(sc(rh, ca), sc(t, 1 / Math.sqrt(Math.max(1 - 1 / r, 1e-4))));
}

module.exports = { trace, startVelocity, RIN, ROUT };
