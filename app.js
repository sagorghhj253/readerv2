/*
 * app.js -- shared logic for the Anti-dsDNA Antibody Colorimetric Detection app.
 *
 * Two modes:
 *   Calibration Mode: capture/upload an image of a standard of known
 *   concentration -> extract colour intensity -> fit a 4-parameter
 *   logistic (4PL) curve once >= 4 standards are collected.
 *
 *   Test Mode: capture/upload an image of an unknown sample -> extract
 *   colour intensity -> invert the fitted 4PL curve to estimate
 *   concentration -> classify Positive/Negative against a cutoff.
 *
 * All state is kept in localStorage so it survives navigation between
 * the separate HTML pages.
 */

const STORAGE_KEYS = {
  CALIB_POINTS: 'dsdna_calibration_points',
  CALIB_CURVE: 'dsdna_calibration_curve',
  CALIB_CUTOFF: 'dsdna_cutoff',
  PENDING_CALIB_IMAGE: 'dsdna_pending_calib_image',
  PENDING_CALIB_CONC: 'dsdna_pending_calib_conc',
  PENDING_TEST_IMAGE: 'dsdna_pending_test_image',
  PENDING_TEST_NO: 'dsdna_pending_test_no',
  PENDING_TEST_WELL: 'dsdna_pending_test_well',
  LAST_CALIB_RESULT: 'dsdna_last_calib_result',
  LAST_TEST_RESULT: 'dsdna_last_test_result',
  TEST_HISTORY: 'dsdna_test_history'
};

// ---------------------------------------------------------------------
// Plate / well helpers
// ---------------------------------------------------------------------

const PLATE_ROWS = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H'];
const PLATE_COLS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12];

/**
 * Returns the test history as an object keyed by well ID (e.g. "A1").
 * Each value: { well, testNo, concentration, classification, yellow, timestamp }
 */
function getTestHistory() {
  return getJSON(STORAGE_KEYS.TEST_HISTORY, {});
}

function saveWellResult(wellId, data) {
  const history = getTestHistory();
  history[wellId] = Object.assign({ well: wellId, timestamp: new Date().toISOString() }, data);
  setJSON(STORAGE_KEYS.TEST_HISTORY, history);
  return history;
}

/**
 * Finds the first empty well (row-major, A1, A2, ... A12, B1, ...) that
 * has not yet been used, for defaulting the well-picker on Test Mode.
 */
function firstEmptyWell() {
  const history = getTestHistory();
  for (const r of PLATE_ROWS) {
    for (const c of PLATE_COLS) {
      const id = r + c;
      if (!history[id]) return id;
    }
  }
  return 'A1';
}

function getJSON(key, fallback) {
  try {
    const v = localStorage.getItem(key);
    return v ? JSON.parse(v) : fallback;
  } catch (e) {
    return fallback;
  }
}

function setJSON(key, value) {
  localStorage.setItem(key, JSON.stringify(value));
}

// ---------------------------------------------------------------------
// File / image helpers
// ---------------------------------------------------------------------

function readFileAsDataURL(file) {
  return new Promise((resolve, reject) => {
    const reader = new FileReader();
    reader.onload = () => resolve(reader.result);
    reader.onerror = reject;
    reader.readAsDataURL(file);
  });
}

/**
 * Analyse a captured/uploaded image.
 *
 * Samples the centre 60% x 60% region of the frame only, to reduce the
 * influence of background / strip edges on the reading. Returns mean
 * R, G, B over that region plus a derived "yellow intensity" channel,
 * computed as yellow = (R + G) / 2 - B, clamped at 0.
 *
 * Rationale: yellow light is an additive mix of red and green with
 * little blue, so (R+G)/2 - B rises as a sample becomes more yellow
 * and falls as it becomes more blue. This tracks the TMB/HRP
 * yellow stop-product used in the sandwich ELISA -- intensity
 * increases with anti-dsDNA antibody concentration. If your assay
 * uses a different chromogen/colour relationship, adjust this formula
 * accordingly.
 */
function analyzeImageDataUrl(dataUrl) {
  return new Promise((resolve, reject) => {
    const img = new Image();
    img.onload = () => {
      try {
        const canvas = document.createElement('canvas');
        canvas.width = img.naturalWidth;
        canvas.height = img.naturalHeight;
        const ctx = canvas.getContext('2d');
        ctx.drawImage(img, 0, 0);

        const w = canvas.width, h = canvas.height;
        const cropFrac = 0.6;
        const rx = Math.floor(w * (1 - cropFrac) / 2);
        const ry = Math.floor(h * (1 - cropFrac) / 2);
        const rw = Math.max(1, Math.floor(w * cropFrac));
        const rh = Math.max(1, Math.floor(h * cropFrac));

        const data = ctx.getImageData(rx, ry, rw, rh).data;
        let rSum = 0, gSum = 0, bSum = 0, n = 0;
        for (let i = 0; i < data.length; i += 4) {
          rSum += data[i];
          gSum += data[i + 1];
          bSum += data[i + 2];
          n++;
        }
        const r = rSum / n;
        const g = gSum / n;
        const b = bSum / n;
        const yellow = Math.max(0, (r + g) / 2 - b);

        resolve({ r, g, b, yellow, width: w, height: h });
      } catch (err) {
        reject(err);
      }
    };
    img.onerror = reject;
    img.src = dataUrl;
  });
}

// ---------------------------------------------------------------------
// 4-Parameter Logistic (4PL) regression: y = D + (A-D) / (1 + (x/C)^B)
//   x = standard concentration, y = measured signal (yellow intensity)
//   A = response at x->0, D = response at x->inf, C = EC50, B = slope
// Fitted with a Levenberg-Marquardt least-squares solver (numeric
// Jacobian). This is a real iterative non-linear fit -- not a
// placeholder/approximate score.
// ---------------------------------------------------------------------

function fourPL(params, x) {
  const [A, B, C, D] = params;
  if (x <= 0) return A;
  return D + (A - D) / (1 + Math.pow(x / C, B));
}

function solveLinearSystem(A, b) {
  const n = A.length;
  const M = A.map((row, i) => [...row, b[i]]);
  for (let col = 0; col < n; col++) {
    let pivot = col;
    for (let r = col + 1; r < n; r++) {
      if (Math.abs(M[r][col]) > Math.abs(M[pivot][col])) pivot = r;
    }
    if (Math.abs(M[pivot][col]) < 1e-12) return null;
    [M[col], M[pivot]] = [M[pivot], M[col]];
    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const factor = M[r][col] / M[col][col];
      for (let c = col; c <= n; c++) M[r][c] -= factor * M[col][c];
    }
  }
  return M.map((row, i) => row[n] / row[i]);
}

function fit4PL(xs, ys) {
  const yMin = Math.min(...ys), yMax = Math.max(...ys);
  const positiveXs = xs.filter((v) => v > 0);
  const xMin = positiveXs.length ? Math.min(...positiveXs) : 0.001;
  const xMax = Math.max(...xs);

  let params = [yMax, 1, Math.sqrt(Math.max(xMin, 1e-6) * Math.max(xMax, xMin + 1e-6)), yMin];

  const residuals = (p) => xs.map((x, i) => fourPL(p, x) - ys[i]);
  const sse = (p) => residuals(p).reduce((s, r) => s + r * r, 0);

  let lambda = 0.01;
  let currentSSE = sse(params);
  const h = 1e-6;

  for (let iter = 0; iter < 200; iter++) {
    const r0 = residuals(params);
    const J = r0.map(() => [0, 0, 0, 0]);

    for (let p = 0; p < 4; p++) {
      const stepped = params.slice();
      const step = Math.max(Math.abs(params[p]) * h, h);
      stepped[p] += step;
      const r1 = residuals(stepped);
      for (let i = 0; i < r1.length; i++) {
        J[i][p] = (r1[i] - r0[i]) / step;
      }
    }

    const JTJ = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
    const JTr = [0, 0, 0, 0];
    for (let i = 0; i < J.length; i++) {
      for (let a = 0; a < 4; a++) {
        JTr[a] += J[i][a] * r0[i];
        for (let b = 0; b < 4; b++) {
          JTJ[a][b] += J[i][a] * J[i][b];
        }
      }
    }

    const A_lm = JTJ.map((row, a) => row.map((v, b) => v + (a === b ? lambda * v : 0)));
    const delta = solveLinearSystem(A_lm, JTr.map((v) => -v));
    if (!delta) break;

    const newParams = params.map((p, i) => p + delta[i]);
    const newSSE = sse(newParams);

    if (newSSE < currentSSE) {
      params = newParams;
      const improvement = currentSSE - newSSE;
      currentSSE = newSSE;
      lambda = Math.max(lambda / 3, 1e-7);
      if (improvement < 1e-10) break;
    } else {
      lambda *= 3;
      if (lambda > 1e7) break;
    }
  }

  const yMean = ys.reduce((s, v) => s + v, 0) / ys.length;
  const ssTot = ys.reduce((s, v) => s + (v - yMean) ** 2, 0);
  const rSquared = ssTot > 0 ? 1 - currentSSE / ssTot : 1;

  return { A: params[0], B: params[1], C: params[2], D: params[3], rSquared, sse: currentSSE };
}

/**
 * Invert the fitted 4PL curve to estimate concentration from a
 * measured signal y. Returns 0 if the signal falls outside the
 * calibrated response range (i.e. at or below the curve's floor),
 * meaning the true value is below the lowest reliably distinguishable
 * concentration -- treat as "< limit of detection" in the UI.
 */
function inverse4PL(curve, y) {
  const { A, B, C, D } = curve;
  const ratio = (A - D) / (y - D) - 1;
  if (!isFinite(ratio) || ratio <= 0) return 0;
  return C * Math.pow(ratio, 1 / B);
}

// ---------------------------------------------------------------------
// Calibration point management
// ---------------------------------------------------------------------

const MIN_POINTS_FOR_CURVE = 4;

function addCalibrationPoint(concentration, analysis) {
  const points = getJSON(STORAGE_KEYS.CALIB_POINTS, []);
  points.push({
    concentration,
    yellow: analysis.yellow,
    r: analysis.r,
    g: analysis.g,
    b: analysis.b,
    timestamp: new Date().toISOString()
  });
  setJSON(STORAGE_KEYS.CALIB_POINTS, points);
  return points;
}

function recomputeCalibrationCurve() {
  const points = getJSON(STORAGE_KEYS.CALIB_POINTS, []);
  if (points.length < MIN_POINTS_FOR_CURVE) return null;
  const xs = points.map((p) => p.concentration);
  const ys = points.map((p) => p.yellow);
  const curve = fit4PL(xs, ys);
  setJSON(STORAGE_KEYS.CALIB_CURVE, curve);
  return curve;
}

function classify(concentration) {
  const cutoff = getJSON(STORAGE_KEYS.CALIB_CUTOFF, null);
  if (cutoff === null || cutoff === undefined || isNaN(cutoff)) return null;
  return concentration >= cutoff ? 'Positive' : 'Negative';
}
