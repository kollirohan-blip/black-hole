// Colour of a blackbody: Planck's law integrated against the CIE 1931 2-degree colour matching functions
// (Wyman, Sloan & Shirley 2013 multi-lobe Gaussian fit), converted from XYZ to linear sRGB, scaled so the largest
// channel is 1. Works in the browser (window.Blackbody) and in Node (require).
(function (root) {
  function g(x, mu, s1, s2) { const t = (x - mu) / (x < mu ? s1 : s2); return Math.exp(-0.5 * t * t); }
  function cmf(lnm) {
    const x = 1.056 * g(lnm, 599.8, 37.9, 31.0) + 0.362 * g(lnm, 442.0, 16.0, 26.7) - 0.065 * g(lnm, 501.1, 20.4, 26.2);
    const y = 0.821 * g(lnm, 568.8, 46.9, 40.5) + 0.286 * g(lnm, 530.9, 16.3, 31.1);
    const z = 1.217 * g(lnm, 437.0, 11.8, 36.0) + 0.681 * g(lnm, 459.0, 26.0, 13.8);
    return [x, y, z];
  }
  function planck(lnm, T) { // spectral radiance up to a constant
    const l = lnm * 1e-9, c2 = 1.4387769e-2;
    return 1 / (Math.pow(l, 5) * (Math.exp(c2 / (l * T)) - 1));
  }
  function xyz(T) {
    let X = 0, Y = 0, Z = 0;
    for (let l = 380; l <= 780; l += 2) { const p = planck(l, T), c = cmf(l); X += p * c[0]; Y += p * c[1]; Z += p * c[2]; }
    return [X, Y, Z];
  }
  function rgb(T) {
    const [X, Y, Z] = xyz(T);
    let r = 3.2406 * X - 1.5372 * Y - 0.4986 * Z;
    let gg = -0.9689 * X + 1.8758 * Y + 0.0415 * Z;
    let b = 0.0557 * X - 0.2040 * Y + 1.0570 * Z;
    r = Math.max(r, 0); gg = Math.max(gg, 0); b = Math.max(b, 0);
    const m = Math.max(r, gg, b) || 1;
    return [r / m, gg / m, b / m];
  }
  const api = { rgb, xyz };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.Blackbody = api;
})(this);
