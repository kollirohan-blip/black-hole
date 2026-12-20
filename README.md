# Black hole, ray-traced live

**[Open it live](https://kollirohan-blip.github.io/black-hole/)**: it runs in the browser, with nothing to install.

[![Screenshot](docs/screenshot.jpg)](https://kollirohan-blip.github.io/black-hole/)

A real-time, physically based picture of a non-spinning (Schwarzschild) black hole in the browser. Every pixel traces
a beam of light backwards through curved spacetime on the GPU (WebGL2), so the shadow, the photon ring, the disk bent
over the top and under the bottom, the bright approaching side and the lensed stars all come out of the physics.

Open `index.html` through any local web server (it loads `physics/blackbody.js`), e.g. `npx serve .`.

## What's physical
- **Light paths:** exact Schwarzschild null geodesics, written as x'' = -1.5 h² x / r⁵ and stepped with RK4.
- **Camera:** a static observer at finite distance. Its view directions are aberrated, and the light it sees is blueshifted.
- **Disk:** a thin Keplerian disk from the innermost stable orbit (r = 3 rs) to 15 rs. Temperature follows the
  standard thin-disk profile (no torque at the inner edge) T ∝ [r⁻³(1 − √(rIn/r))]^¼.
- **Colour:** g = ν_obs/ν_emit from conserved E and L_z, including gravitational redshift and Doppler shift. Brightness ∝ (gT)⁴, and the colour
  is Planck's law integrated against the CIE 1931 curves.
- **Artistic choices:** the disk's streaky texture, the star field, bloom and tone mapping.

## How it was checked
- `node test/physics.test.js`: 52 tests of the exact reference (`physics/geodesic.js`), covering deflection angles from
  elliptic integrals, the photon sphere, weak-field limits, redshift limits and blackbody colours. Gemini (Antigravity CLI)
  wrote the module and its tests from `PHYSICS-SPEC.md`, and ran them itself in a sandbox.
- `node test/crosscheck.js`: compares the shader's tracing (through its JavaScript copy, `physics/shader-mirror.js`)
  with the exact reference over about 15,000 camera rays from four camera positions:
  - same fate (disk, hole or sky) for 100% of rays;
  - disk-hit radius within 0.0013 rs;
  - redshift within 0.03%;
  - escape direction within 2e-5 rad.

  The cross-check catches planted errors such as 7% weaker bending, a missing aberration, or a disk spinning backwards.

## Controls
- **Move the camera:** drag to orbit; scroll or pinch to zoom; arrow keys and +/− also work.
- **Toggles:** "Light bending" and "Doppler & redshift" switch each effect off to show what it does.
- **Fall in:** dives to 1.75 rs, just outside the photon sphere. The camera turns so the shadow's edge stays in view.
