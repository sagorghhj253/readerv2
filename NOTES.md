# Implementation Notes — Colorimetric μPAD Interface

These are the concrete choices made in the code, flagged here so they can be
checked against your actual assay protocol before this is used for real data
or cited in a methods section.

## 1. Colour signal extraction (`app.js` → `analyzeImageDataUrl`)
- Each captured/uploaded photo is drawn to an off-screen `<canvas>` and pixel
  values are read with `getImageData`.
- Only the **centre 60% × 60%** region of the frame is averaged, to reduce
  contamination from background/strip edges. If your capture rig already
  crops tightly to the reaction zone, you may want to widen this to ~90% or
  remove the crop entirely — see the `cropFrac` constant.
- "Yellow intensity" is computed as `Y = max(0, (R+G)/2 − B)`, averaged over
  the ROI. This is a simple, defensible proxy for yellowness (yellow light ≈
  red + green, with little blue), consistent with the yellow TMB/HRP
  stop-product used in the sandwich ELISA. **It is a proxy, not a
  spectrophotometric absorbance value** — if you need OD450-equivalent
  values, you'll want to calibrate this Y metric against a plate reader on a
  shared set of standards and report that correlation, rather than treating Y
  as absorbance directly.

## 2. Calibration curve (`fit4PL` / `inverse4PL`)
- A real 4-parameter logistic (4PL) curve, `y = D + (A−D)/(1+(x/C)^B)`, is
  fit to (concentration, yellow intensity) pairs using Levenberg–Marquardt
  with a numerically estimated Jacobian. This is an actual iterative
  nonlinear least-squares solver — no placeholder or pseudo-scoring.
- The fit only runs once **≥ 4 standards** have been collected
  (`MIN_POINTS_FOR_CURVE` in `app.js`). 4 points is the bare minimum for 4
  free parameters; 5–7 standards spanning your expected clinical range is
  strongly recommended for a stable, publishable curve. Below that, R² will
  be reported but should not be trusted.
- `inverse4PL` solves the curve for concentration given a measured signal. If
  a sample's signal falls outside the calibrated response range (at or
  below the curve floor), it returns `0` and the UI displays "< LOD" rather
  than a numeric value — this still needs a proper LOD/LOQ calculation (e.g.
  blank mean + 3×SD) for your manuscript; the app does not currently compute
  a formal LOD.

## 3. Positive/Negative cutoff
- The cutoff is a single user-entered value (Page 4), compared directly
  against the estimated concentration. There is no built-in cutoff
  derivation (e.g. negative-control mean + 2SD, ROC-derived cutoff). You
  should set this from your validation data, not arbitrarily — your earlier
  ROC-AUC validation framework is the right place to derive it.

## 4. Storage / data handling
- All state (calibration points, fitted curve, cutoff, last test result,
  including the captured image as a base64 data URL) lives in
  `localStorage` on the device. This is fine for a single-device prototype
  but:
  - It is **per-browser/per-device** — there is no sync or backend.
  - Large photos can hit localStorage's ~5–10 MB limit; consider
    downscaling images before storage if you hit errors.
  - Nothing is currently exported (no CSV/JSON download of calibration
    points or test history) — flag if you want that added for record-keeping
    or for feeding into your downstream statistics pipeline.

## 5. Files
- `index.html` … `page8.html` — the eight screens, matching your wireframe.
- `styles.css` — shared styling.
- `app.js` — shared storage, image analysis, and 4PL curve logic (the only
  file with real "science" in it; the HTML files are mostly UI plumbing).

## 6. One deviation from the wireframe
The wireframe's Page 4 ("Calibration is Completed") only shows a single
"Next →". Since a 4PL curve needs multiple standards, I added an **"Add
Another Standard"** button there (loops back to Page 2) plus an optional
cutoff input, so the calibration loop can actually be completed before
moving to Test Mode. If you'd rather enforce a minimum number of standards
before "Next" is clickable, that's a small change in `page4.html`.
