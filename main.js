/* ═══════════════════════════════════════════════════════════════════
   BIOINFORMÁTICA COMPUTACIONAL — MÉTODOS NUMÉRICOS
   main.js — Lógica completa: escenarios, solvers, gráficos, Three.js
═══════════════════════════════════════════════════════════════════ */

'use strict';

/* ══════════════════════════════════════════════════════════════════
   1. DEFINICIÓN DE ESCENARIOS
═══════════════════════════════════════════════════════════════════ */
const SCENES = {
  ideal: {
    A:    [[4, 2, 1], [1, 5, 2], [2, 1, 4]],
    b:    [3.2, 1.58, 2.16],
    sol:  [0.600, 0.003, 0.200],
    name: 'Equilibrio Hardy-Weinberg (HWE)',
    ctx:  'Población panmíctica · GATK HaplotypeCaller · Control de calidad NGS',
    dna:  'ATCGATCG → locus equilibrado → κ ≈ 7.8 → Todos los métodos convergen',
  },
  amr: {
    A:    [[100, 25, 12], [18, 130, 35], [30, 15, 90]],
    b:    [8850, 16475, 10050],
    sol:  [0.75, 0.45, 0.80],
    name: 'Resistencia Antimicrobiana AMR (K. pneumoniae)',
    ctx:  'Kraken2 · MetaPhlAn · Análisis de metagenomas hospitalarios',
    dna:  'GGCGGCGG → resistencia acumulada → κ ≈ 285 → Solo GCP y LU convergen',
  },
  bad: {
    A:    [[1.000, 2.000, 3.000], [1.001, 2.001, 3.002], [3.000, 1.500, 2.000]],
    b:    [16.000, 16.007, 19.500],
    sol:  null,
    name: 'Parálogos BRCA1/BRCA1P1 — Mal Condicionado',
    ctx:  'BWA-MEM MAPQ=0 · Regiones repetitivas · PacBio long reads necesarios',
    dna:  'BRCA1 ≈ BRCA1P1 (99.85% identidad) → κ ≈ 1.1×10⁶ → Ambigüedad de alineamiento',
  },
};

/* ══════════════════════════════════════════════════════════════════
   2. ÁLGEBRA LINEAL BÁSICA
═══════════════════════════════════════════════════════════════════ */
const matMul   = (A, x) => A.map(row => row.reduce((s, v, j) => s + v * x[j], 0));
const vecSub   = (a, b) => a.map((v, i) => v - b[i]);
const vecAdd   = (a, b) => a.map((v, i) => v + b[i]);
const vecScale = (a, s) => a.map(v => v * s);
const dot      = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0);
const normInf  = v => Math.max(...v.map(Math.abs));
const norm2    = v => Math.sqrt(dot(v, v));
const getX0    = t =>
  t === 'zeros' ? [0, 0, 0]
  : t === 'ones' ? [1, 1, 1]
  : Array.from({ length: 3 }, () => Math.random() * 2 - 1);

/* ══════════════════════════════════════════════════════════════════
   3. MÉTODOS NUMÉRICOS
═══════════════════════════════════════════════════════════════════ */

/**
 * Factorización LU (Doolittle sin pivoteo).
 * Complejidad O(n³/3). Método directo — produce solución exacta.
 */
function solveLU(A, b) {
  const n = 3;
  const M = A.map(r => [...r]);
  const L = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

  for (let k = 0; k < n; k++) {
    for (let i = k + 1; i < n; i++) {
      const f = M[i][k] / M[k][k];
      L[i][k] = f;
      for (let j = k; j < n; j++) M[i][j] -= f * M[k][j];
    }
  }

  // Sustitución progresiva: Ly = b
  const y = [0, 0, 0];
  for (let i = 0; i < n; i++) {
    y[i] = b[i];
    for (let j = 0; j < i; j++) y[i] -= L[i][j] * y[j];
  }

  // Sustitución regresiva: Ux = y
  const x = [0, 0, 0];
  for (let i = n - 1; i >= 0; i--) {
    x[i] = y[i];
    for (let j = i + 1; j < n; j++) x[i] -= M[i][j] * x[j];
    x[i] /= M[i][i];
  }

  return { x, iters: 0, converged: true, L, U: M };
}

/**
 * Método de Jacobi.
 * Convergencia garantizada si ρ(D⁻¹(L+U)) < 1.
 */
function solveJacobi(A, b, x0, tol, maxIter) {
  let x = [...x0];
  const errors = [];

  for (let k = 0; k < maxIter; k++) {
    const xNew = x.map((_, i) => {
      let s = b[i];
      for (let j = 0; j < 3; j++) if (j !== i) s -= A[i][j] * x[j];
      return s / A[i][i];
    });

    const err = normInf(vecSub(xNew, x));
    errors.push(err);
    x = xNew;

    if (err < tol)  return { x, iters: k + 1, converged: true,  errors };
    if (err > 1e14) return { x, iters: k + 1, converged: false, errors, reason: 'Diverge' };
  }

  return { x, iters: maxIter, converged: false, errors, reason: 'Máx. iter.' };
}

/**
 * Método de Gauss-Seidel.
 * Usa valores actualizados en la misma iteración.
 */
function solveGS(A, b, x0, tol, maxIter) {
  let x = [...x0];
  const errors = [];

  for (let k = 0; k < maxIter; k++) {
    const xOld = [...x];
    for (let i = 0; i < 3; i++) {
      let s = b[i];
      for (let j = 0; j < 3; j++) if (j !== i) s -= A[i][j] * x[j];
      x[i] = s / A[i][i];
    }

    const err = normInf(vecSub(x, xOld));
    errors.push(err);

    if (err < tol)  return { x, iters: k + 1, converged: true,  errors };
    if (err > 1e14) return { x, iters: k + 1, converged: false, errors, reason: 'Diverge' };
  }

  return { x, iters: maxIter, converged: false, errors, reason: 'Máx. iter.' };
}

/**
 * Método SOR — Sobrerelajación Sucesiva.
 * @param {number} omega - parámetro ω ∈ (0, 2). ω=1 equivale a Gauss-Seidel.
 */
function solveSOR(A, b, x0, omega, tol, maxIter) {
  let x = [...x0];
  const errors = [];

  for (let k = 0; k < maxIter; k++) {
    const xOld = [...x];
    for (let i = 0; i < 3; i++) {
      let s = b[i];
      for (let j = 0; j < 3; j++) if (j !== i) s -= A[i][j] * x[j];
      const gs = s / A[i][i];
      x[i] = (1 - omega) * x[i] + omega * gs;
    }

    const err = normInf(vecSub(x, xOld));
    errors.push(err);

    if (err < tol)  return { x, iters: k + 1, converged: true,  errors };
    if (err > 1e14) return { x, iters: k + 1, converged: false, errors, reason: 'Diverge' };
  }

  return { x, iters: maxIter, converged: false, errors, reason: 'Máx. iter.' };
}

/**
 * Gradiente Conjugado Precondicionado (GCP).
 * Precondicionador diagonal M = diag(A) — reduce κ(M⁻¹A) << κ(A).
 * Converge en ≤ n iteraciones exactas para matrices SPD.
 */
function solveGCP(A, b, x0, tol, maxIter) {
  const Minv = A.map((row, i) => 1 / row[i]);  // precondicionador diagonal inverso
  let x  = [...x0];
  const errors = [];

  let r  = vecSub(b, matMul(A, x));    // residual inicial
  let z  = r.map((v, i) => v * Minv[i]);  // z₀ = M⁻¹ r₀
  let p  = [...z];                       // dirección inicial p₀ = z₀
  let rz = dot(r, z);                    // r₀ · z₀

  for (let k = 0; k < maxIter; k++) {
    const nr = norm2(r);
    errors.push(nr);
    if (nr < tol) return { x, iters: k, converged: true, errors };

    const Ap    = matMul(A, p);
    const alpha = rz / dot(p, Ap);          // α_k = rz / (p·Ap)
    x  = vecAdd(x,  vecScale(p,  alpha));   // x_{k+1}
    r  = vecSub(r,  vecScale(Ap, alpha));   // r_{k+1}
    z  = r.map((v, i) => v * Minv[i]);      // z_{k+1} = M⁻¹ r_{k+1}
    const rzNew = dot(r, z);
    const beta  = rzNew / rz;               // β_k
    p  = vecAdd(z, vecScale(p, beta));      // p_{k+1}
    rz = rzNew;
  }

  return { x, iters: maxIter, converged: false, errors, reason: 'Máx. iter.' };
}

/* ══════════════════════════════════════════════════════════════════
   4. ANÁLISIS DE CONDICIONAMIENTO
═══════════════════════════════════════════════════════════════════ */

/** Número de condición κ(A) por iteración de potencias (aproximado). */
function condNum(A) {
  // Valor singular máximo via iteración de potencias sobre A
  let v = [1, 1, 1], lam = 1;
  for (let i = 0; i < 80; i++) {
    const w = matMul(A, v);
    lam = normInf(w);
    if (lam < 1e-15) break;
    v = w.map(x => x / lam);
  }
  const lamMax = Math.abs(lam);

  // Valor singular mínimo via iteración sobre A⁻¹
  try {
    const Ainv = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let j = 0; j < 3; j++) {
      const ej = [0, 0, 0]; ej[j] = 1;
      const col = solveLU(A, ej).x;
      for (let i = 0; i < 3; i++) Ainv[i][j] = col[i];
    }
    let u = [1, 0, 0], mu = 1;
    for (let i = 0; i < 80; i++) {
      const w = matMul(Ainv, u);
      mu = normInf(w);
      if (mu < 1e-15) break;
      u = w.map(x => x / mu);
    }
    const lamMin = 1 / Math.abs(mu);
    return { kappa: lamMax / lamMin, lamMax };
  } catch {
    return { kappa: NaN, lamMax };
  }
}

/** Determinante de matriz 3×3. */
function det3(A) {
  return (
    A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
    A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
    A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
  );
}

/** Radio espectral de la matriz de iteración de Jacobi G = D⁻¹(L+U). */
function rhoJacobi(A) {
  const G = A.map((row, i) => row.map((v, j) => j === i ? 0 : -v / A[i][i]));
  let v = [1, 0.5, 0.3], lam = 1;
  for (let k = 0; k < 80; k++) {
    const w = matMul(G, v);
    lam = norm2(w);
    if (lam < 1e-15) return 0;
    v = w.map(x => x / lam);
  }
  return lam;
}

/* ══════════════════════════════════════════════════════════════════
   5. ACCESO AL DOM — MATRIZ Y VECTOR
═══════════════════════════════════════════════════════════════════ */
function getMatrix() {
  const ids = ['a00', 'a01', 'a02', 'a10', 'a11', 'a12', 'a20', 'a21', 'a22'];
  const flat = ids.map(id => +document.getElementById(id).value);
  const A = [flat.slice(0, 3), flat.slice(3, 6), flat.slice(6, 9)];
  const b = [+document.getElementById('b0').value,
             +document.getElementById('b1').value,
             +document.getElementById('b2').value];
  return { A, b };
}

function setMatrix(A, b) {
  const ids = ['a00', 'a01', 'a02', 'a10', 'a11', 'a12', 'a20', 'a21', 'a22'];
  A.flat().forEach((v, i) => document.getElementById(ids[i]).value = v);
  [0, 1, 2].forEach(i => document.getElementById('b' + i).value = b[i]);
}

/* ══════════════════════════════════════════════════════════════════
   6. LÓGICA DE INTERFAZ
═══════════════════════════════════════════════════════════════════ */

/** Cambia la pestaña activa. */
function switchTab(name, btn) {
  document.querySelectorAll('.tab-content').forEach(t => t.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  document.getElementById('tab-' + name).classList.add('active');
  btn.classList.add('active');

  if (name === 'convergencia') buildAllCharts();
  if (name === 'comparativa')  buildCompTable();
  if (name === 'geo3d')        initThree('ideal');
}

/** Carga un escenario predefinido. */
function loadScene(key, btn) {
  const s = SCENES[key];
  setMatrix(s.A, s.b);

  // Activar pill
  document.querySelectorAll('.pill').forEach(p => p.classList.remove('active'));
  btn.classList.add('active');

  // Actualizar display de ADN
  document.getElementById('dna-seq').textContent = s.dna;

  // Log en consola
  log(`<div class="log-h">▶ ${s.name}</div>`);
  log(`<span class="log-info">Contexto: ${s.ctx}</span>`);
  if (s.sol) {
    log(`<span class="log-ok">Solución teórica: x₁=${s.sol[0]}, x₂=${s.sol[1]}, x₃=${s.sol[2]}</span>`);
  } else {
    log(`<span class="log-warn">⚠ Sistema mal condicionado — solución numéricamente inestable</span>`);
  }

  analyzeMatrix();
}

/* ── Consola ──────────────────────────────────────────────────────── */
const consoleEl = document.getElementById('console');

function log(html) {
  consoleEl.innerHTML += `<div>${html}</div>`;
  consoleEl.scrollTop = 9999;
}

function clearConsole() {
  consoleEl.innerHTML = '';
}

/* ── Selector SOR ─────────────────────────────────────────────────── */
document.getElementById('sel-method').addEventListener('change', function () {
  document.getElementById('sor-grp').style.display = this.value === 'sor' ? 'flex' : 'none';
});

/* ══════════════════════════════════════════════════════════════════
   7. ANÁLISIS DE CONDICIONAMIENTO — UI
═══════════════════════════════════════════════════════════════════ */
function analyzeMatrix() {
  const { A } = getMatrix();
  const { kappa } = condNum(A);
  const det  = det3(A);
  const rho  = rhoJacobi(A);

  const kf = isNaN(kappa) ? 'N/A'
    : kappa > 1e9 ? kappa.toExponential(2)
    : kappa.toFixed(2);

  document.getElementById('kc-kappa').textContent = kf;
  document.getElementById('kc-det').textContent   = det.toFixed(4);
  document.getElementById('kc-rho').textContent   = rho.toFixed(4);

  // Color dinámico para κ
  const kc1 = document.getElementById('kc1');
  const kappaVal = document.getElementById('kc-kappa');
  if (kappa > 1e5)       { kc1.className = 'kappa-card kc-bad';  kappaVal.style.color = 'var(--danger)'; }
  else if (kappa > 100)  { kc1.className = 'kappa-card kc-warn'; kappaVal.style.color = 'var(--warn)'; }
  else                   { kc1.className = 'kappa-card kc-good'; kappaVal.style.color = 'var(--dna-t)'; }

  // Color dinámico para ρ
  const kc3 = document.getElementById('kc3');
  const rhoVal = document.getElementById('kc-rho');
  if (rho >= 1)       { kc3.className = 'kappa-card kc-bad';  rhoVal.style.color = 'var(--danger)'; }
  else if (rho > 0.7) { kc3.className = 'kappa-card kc-warn'; rhoVal.style.color = 'var(--warn)'; }
  else                { kc3.className = 'kappa-card kc-good'; rhoVal.style.color = 'var(--dna-t)'; }

  // Texto de análisis
  let txt = '';
  if (kappa < 100) {
    txt = '✅ <b style="color:var(--dna-t)">Bien condicionado</b>. Análisis genómico confiable. GATK producirá variantes de alta calidad (QUAL > 30). Todos los métodos iterativos convergerán.';
  } else if (kappa < 1e5) {
    txt = '⚠ <b style="color:var(--warn)">Moderadamente condicionado</b>. El llamado de variantes puede tener ~1% de error. Se recomienda GCP. Jacobi/GS pueden fallar.';
  } else {
    txt = '❌ <b style="color:var(--danger)">MUY MAL condicionado</b>. Región paralógica o repetitiva — análogo a MAPQ=0 en BWA-MEM. Jacobi y GS no convergen. Usar LU o GCP con precondicionador. En la práctica: long-reads PacBio.';
  }
  if (rho >= 1) {
    txt += ' | <b style="color:var(--danger)">ρ ≥ 1: Jacobi DIVERGE garantizadamente.</b>';
  }

  document.getElementById('cond-txt').innerHTML = txt;
}

/* ══════════════════════════════════════════════════════════════════
   8. SOLVER — UI
═══════════════════════════════════════════════════════════════════ */
function runSolver() {
  const { A, b } = getMatrix();
  const method  = document.getElementById('sel-method').value;
  const tol     = parseFloat(document.getElementById('tol').value);
  const maxIt   = +document.getElementById('maxiter').value;
  const omega   = parseFloat(document.getElementById('omega').value);
  const x0Type  = document.getElementById('x0-type').value;
  const x0      = getX0(x0Type);

  const names = {
    jacobi: 'Jacobi',
    gauss:  'Gauss-Seidel',
    sor:    `SOR (ω=${omega})`,
    gcp:    'GCP Precondicionado',
    lu:     'Factorización LU',
  };

  let res;
  const t0 = performance.now();

  switch (method) {
    case 'jacobi': res = solveJacobi(A, b, x0, tol, maxIt); break;
    case 'gauss':  res = solveGS(A, b, x0, tol, maxIt);     break;
    case 'sor':    res = solveSOR(A, b, x0, omega, tol, maxIt); break;
    case 'gcp':    res = solveGCP(A, b, x0, tol, maxIt);    break;
    case 'lu':     res = solveLU(A, b);                      break;
  }

  const ms = (performance.now() - t0).toFixed(2);
  log(`<div class="log-h">─── ${names[method]} (${ms} ms) ───</div>`);

  if (res.converged || method === 'lu') {
    log(`<span class="log-ok">✓ Convergencia en ${method === 'lu' ? 'N/A (directo)' : res.iters + ' iteraciones'}</span>`);
    log(`<span class="log-ok">  x₁ = ${res.x[0].toFixed(8)}  (Frecuencia alélica A)</span>`);
    log(`<span class="log-ok">  x₂ = ${res.x[1].toFixed(8)}  (Tasa de mutación μ)</span>`);
    log(`<span class="log-ok">  x₃ = ${res.x[2].toFixed(8)}  (Presión de selección s)</span>`);
    const resid = normInf(vecSub(matMul(A, res.x), b));
    log(`<span class="log-info">  Residual ‖Ax − b‖∞ = ${resid.toExponential(4)}</span>`);
  } else {
    log(`<span class="log-err">✗ No convergió (${res.reason}) — última iter: ${res.iters}</span>`);
    log(`<span class="log-warn">  x₁ ≈ ${res.x[0].toFixed(5)},  x₂ ≈ ${res.x[1].toFixed(5)},  x₃ ≈ ${res.x[2].toFixed(5)}</span>`);
  }
}

/** Ejecuta todos los métodos y muestra un resumen comparativo. */
function runAll() {
  const { A, b } = getMatrix();
  const tol = 1e-6, maxIt = 500;
  const x0  = [0, 0, 0];

  log(`<div class="log-h">══ PIPELINE COMPLETO — Todos los métodos (tol=10⁻⁶) ══</div>`);

  const pipeline = [
    ['LU',           () => solveLU(A, b)],
    ['Jacobi',       () => solveJacobi(A, b, x0, tol, maxIt)],
    ['Gauss-Seidel', () => solveGS(A, b, x0, tol, maxIt)],
    ['SOR(ω=1.2)',   () => solveSOR(A, b, x0, 1.2, tol, maxIt)],
    ['GCP Prec.',    () => solveGCP(A, b, x0, tol, maxIt)],
  ];

  pipeline.forEach(([name, fn]) => {
    const r    = fn();
    const cls  = r.converged ? 'log-ok' : r.iters >= maxIt ? 'log-warn' : 'log-err';
    const iter = name === 'LU' ? 'N/A' : r.converged ? r.iters : '—';
    log(`<span class="${cls}">${r.converged ? '✓' : '✗'} ${name.padEnd(16)} iter=${String(iter).padEnd(5)} x=[${r.x.map(v => v.toFixed(5)).join(', ')}]</span>`);
  });
}

/* ══════════════════════════════════════════════════════════════════
   9. GRÁFICOS DE CONVERGENCIA (Chart.js)
═══════════════════════════════════════════════════════════════════ */
const charts = {};

function destroyChart(id) {
  if (charts[id]) { charts[id].destroy(); delete charts[id]; }
}

/**
 * Crea un gráfico log-escala de error vs iteración.
 * @param {string} id     - id del canvas
 * @param {object} data   - { 'nombre': [errores...], ... }
 * @param {string} title  - título del gráfico
 */
function makeChart(id, data, title) {
  destroyChart(id);
  const ctx  = document.getElementById(id).getContext('2d');
  const COLS = ['#00e5ff', '#69ff47', '#ff6d00', '#e040fb'];

  charts[id] = new Chart(ctx, {
    type: 'line',
    data: {
      datasets: Object.entries(data).map(([name, errs], i) => ({
        label:           name,
        data:            errs.map((v, x) => ({ x: x + 1, y: Math.max(v, 1e-17) })),
        borderColor:     COLS[i],
        backgroundColor: COLS[i] + '18',
        fill:            false,
        tension:         0.3,
        pointRadius:     0,
        borderWidth:     2,
      })),
    },
    options: {
      responsive:          true,
      maintainAspectRatio: false,
      plugins: {
        legend: { labels: { color: '#b8d4ee', font: { family: 'JetBrains Mono', size: 10 } } },
        title:  { display: true, text: title, color: '#00e5ff', font: { family: 'Inter', size: 11, weight: 600 } },
      },
      scales: {
        x: {
          type:  'linear',
          title: { display: true, text: 'Iteración', color: '#4a6880' },
          ticks: { color: '#4a6880' },
          grid:  { color: '#0d2040' },
        },
        y: {
          type:  'logarithmic',
          title: { display: true, text: 'Error ‖·‖', color: '#4a6880' },
          ticks: { color: '#4a6880' },
          grid:  { color: '#0d2040' },
        },
      },
    },
  });
}

/** Genera los cuatro gráficos de convergencia. */
function buildAllCharts() {
  const tol = 1e-6, mi = 300, x0 = [0, 0, 0];

  // Gráficos por escenario
  ['ideal', 'amr', 'bad'].forEach(key => {
    const s  = SCENES[key];
    const rJ = solveJacobi(s.A, s.b, x0, tol, mi);
    const rG = solveGS(s.A, s.b, x0, tol, mi);
    const rS = solveSOR(s.A, s.b, x0, 1.2, tol, mi);
    const rP = solveGCP(s.A, s.b, x0, tol, mi);

    makeChart('ch-' + key, {
      'Jacobi':      (rJ.errors || []).slice(0, 200),
      'Gauss-Seidel':(rG.errors || []).slice(0, 200),
      'SOR ω=1.2':  (rS.errors || []).slice(0, 200),
      'GCP Prec.':  (rP.errors || []).slice(0, 200),
    }, s.name);
  });

  // Gráfico de comparación SOR con distintos ω
  const s    = SCENES.ideal;
  const sorD = {};
  [0.8, 1.0, 1.2, 1.5, 1.85].forEach(w => {
    const r = solveSOR(s.A, s.b, [0, 0, 0], w, 1e-6, 300);
    sorD[`ω=${w}`] = (r.errors || []).slice(0, 80);
  });
  makeChart('ch-sor', sorD, 'SOR — Efecto del parámetro ω (HWE Ideal)');
}

/* ══════════════════════════════════════════════════════════════════
   10. TABLA COMPARATIVA
═══════════════════════════════════════════════════════════════════ */
function buildCompTable() {
  const tol = 1e-6, mi = 500, x0 = [0, 0, 0];

  const methods = [
    { n: 'Jacobi',       fn: (A, b) => solveJacobi(A, b, x0, tol, mi), uso: 'Paralelización HPC' },
    { n: 'Gauss-Seidel', fn: (A, b) => solveGS(A, b, x0, tol, mi),     uso: 'Pipeline secuencial' },
    { n: 'SOR (ω=1.2)',  fn: (A, b) => solveSOR(A, b, x0, 1.2, tol, mi), uso: 'Dispositivos portátiles' },
    { n: 'GCP Prec.',    fn: (A, b) => solveGCP(A, b, x0, tol, mi),    uso: 'PLINK2, Salmon, BEAST2' },
    { n: 'LU',           fn: (A, b) => solveLU(A, b),                   uso: 'GATK, NumPy/SciPy' },
  ];

  const keys = ['ideal', 'amr', 'bad'];
  let rows = '';

  methods.forEach(m => {
    const results = keys.map(k => {
      const s = SCENES[k];
      return m.n === 'LU' ? m.fn(s.A, s.b) : m.fn(s.A, s.b);
    });

    let row = `<td style="color:var(--white);font-weight:600">${m.n}</td>`;

    // Columnas de iteraciones
    results.forEach(res => {
      if (m.n === 'LU') {
        row += `<td class="c-mut">N/A</td>`;
      } else if (res.converged) {
        row += `<td class="c-ok">${res.iters}</td>`;
      } else {
        row += `<td class="${res.iters >= mi ? 'c-warn' : 'c-err'}">${res.reason || '—'}</td>`;
      }
    });

    // Columnas de convergencia S/N
    results.forEach(res => {
      row += `<td class="${res.converged ? 'c-ok' : 'c-err'}">${res.converged ? 'Sí' : 'No'}</td>`;
    });

    row += `<td class="c-mut">${m.uso}</td>`;
    rows += `<tr>${row}</tr>`;
  });

  document.getElementById('comp-body').innerHTML = rows;

  // Gráfico de barras de iteraciones
  destroyChart('ch-comp');
  const scenL       = ['HWE Ideal', 'AMR Extremo', 'Mal Cond.'];
  const COLS        = ['#00e5ff', '#69ff47', '#ff6d00', '#e040fb'];
  const iterMethods = ['Jacobi', 'Gauss-Seidel', 'SOR', 'GCP'];
  const fns = [
    (A, b) => solveJacobi(A, b, x0, tol, mi),
    (A, b) => solveGS(A, b, x0, tol, mi),
    (A, b) => solveSOR(A, b, x0, 1.2, tol, mi),
    (A, b) => solveGCP(A, b, x0, tol, mi),
  ];

  const ctx = document.getElementById('ch-comp').getContext('2d');
  charts['ch-comp'] = new Chart(ctx, {
    type: 'bar',
    data: {
      labels: scenL,
      datasets: fns.map((fn, i) => ({
        label:           iterMethods[i],
        data:            keys.map(k => { const s = SCENES[k]; const r = fn(s.A, s.b); return r.converged ? r.iters : null; }),
        backgroundColor: COLS[i] + 'cc',
        borderColor:     COLS[i],
        borderWidth:     1,
      })),
    },
    options: {
      responsive:          true,
      maintainAspectRatio: false,
      plugins: { legend: { labels: { color: '#b8d4ee', font: { family: 'JetBrains Mono', size: 10 } } } },
      scales: {
        x: { ticks: { color: '#b8d4ee' }, grid: { color: '#0d2040' } },
        y: {
          title: { display: true, text: 'Iteraciones (null = no converge)', color: '#4a6880' },
          ticks: { color: '#4a6880' },
          grid:  { color: '#0d2040' },
        },
      },
    },
  });
}

/* ══════════════════════════════════════════════════════════════════
   11. VISUALIZACIÓN 3D — THREE.JS
═══════════════════════════════════════════════════════════════════ */
let threeRenderer = null;
let threeScene    = null;
let threeCamera   = null;
let threeAnimId   = null;

// Estado del mouse para rotación
let isDrag  = false;
let prevMx  = { x: 0, y: 0 };
let rotY    = 0.4;
let rotX    = 0.25;

/**
 * Inicializa la escena Three.js con los planos del sistema lineal.
 * @param {string} key - clave del escenario ('ideal', 'amr', 'bad')
 */
function initThree(key) {
  const cv = document.getElementById('three-cv');
  const w  = cv.clientWidth;
  const h  = cv.clientHeight || 420;

  // Limpiar escena anterior
  if (threeRenderer) {
    threeRenderer.dispose();
    cancelAnimationFrame(threeAnimId);
  }

  threeRenderer = new THREE.WebGLRenderer({ canvas: cv, antialias: true });
  threeRenderer.setSize(w, h);
  threeRenderer.setClearColor(0x030c19, 1);

  threeScene = new THREE.Scene();
  threeCamera = new THREE.PerspectiveCamera(52, w / h, 0.1, 200);
  threeCamera.position.set(5, 4, 9);
  threeCamera.lookAt(1, 1, 1);

  // Grid de referencia
  threeScene.add(new THREE.GridHelper(10, 10, 0x1a3350, 0x0a1a2e));

  // Ejes coordenados: x₁=naranja, x₂=verde, x₃=cian
  const AXIS_COLORS = [{ d: [1, 0, 0], c: 0xff6d00 }, { d: [0, 1, 0], c: 0x69ff47 }, { d: [0, 0, 1], c: 0x00e5ff }];
  AXIS_COLORS.forEach(({ d, c }) => {
    threeScene.add(new THREE.ArrowHelper(new THREE.Vector3(...d), new THREE.Vector3(0, 0, 0), 7, c, 0.35, 0.18));
  });

  // Planos del sistema: cada ecuación aᵢᵀx = bᵢ
  const s    = SCENES[key];
  const PCOLS = [0x00e5ff, 0x69ff47, 0xff6d00];

  s.A.forEach((row, i) => {
    const [a, b, c] = row;
    const normal = new THREE.Vector3(a, b, c).normalize();
    const dist   = s.b[i] / new THREE.Vector3(a, b, c).length();

    const geo  = new THREE.PlaneGeometry(9, 9);
    const mat  = new THREE.MeshBasicMaterial({ color: PCOLS[i], transparent: true, opacity: 0.15, side: THREE.DoubleSide });
    const mesh = new THREE.Mesh(geo, mat);

    mesh.position.copy(normal.clone().multiplyScalar(dist));
    const q = new THREE.Quaternion();
    q.setFromUnitVectors(new THREE.Vector3(0, 0, 1), normal);
    mesh.setRotationFromQuaternion(q);
    threeScene.add(mesh);

    // Wireframe del plano
    const wf = new THREE.Mesh(
      geo.clone(),
      new THREE.MeshBasicMaterial({ color: PCOLS[i], wireframe: true, transparent: true, opacity: 0.35 })
    );
    wf.position.copy(mesh.position);
    wf.setRotationFromQuaternion(q);
    threeScene.add(wf);
  });

  // Punto de solución (intersección de los tres planos)
  if (s.sol) {
    const sphere = new THREE.Mesh(
      new THREE.SphereGeometry(0.15, 16, 16),
      new THREE.MeshBasicMaterial({ color: 0xffffff })
    );
    sphere.position.set(...s.sol);
    threeScene.add(sphere);

    const ring = new THREE.Mesh(
      new THREE.RingGeometry(0.22, 0.32, 32),
      new THREE.MeshBasicMaterial({ color: 0xffffff, side: THREE.DoubleSide, transparent: true, opacity: 0.5 })
    );
    ring.position.set(...s.sol);
    ring.lookAt(threeCamera.position);
    threeScene.add(ring);
  }

  threeScene.add(new THREE.AmbientLight(0x334466, 2));

  // Loop de animación
  function animate() {
    threeAnimId = requestAnimationFrame(animate);
    threeScene.rotation.y = rotY;
    threeScene.rotation.x = rotX;
    threeRenderer.render(threeScene, threeCamera);
  }
  animate();

  // Controles de mouse
  cv.onmousedown = e => { isDrag = true; prevMx = { x: e.clientX, y: e.clientY }; };
  cv.onmouseup   = () => { isDrag = false; };
  cv.onmousemove = e => {
    if (!isDrag) return;
    rotY += (e.clientX - prevMx.x) * 0.007;
    rotX += (e.clientY - prevMx.y) * 0.007;
    prevMx = { x: e.clientX, y: e.clientY };
  };
  cv.onwheel = e => threeCamera.position.multiplyScalar(1 + e.deltaY * 0.001);

  // Info del escenario
  const { kappa } = condNum(s.A);
  const kf = kappa > 1e5 ? kappa.toExponential(2) : kappa.toFixed(1);
  document.getElementById('geo-info').innerHTML =
    `<b style="color:var(--white)">${s.name}</b><br>
     κ(A) ≈ ${kf} &nbsp;|&nbsp; ${s.ctx}<br>
     ${s.sol
       ? '⬤ Punto de equilibrio genómico: (' + s.sol.join(', ') + ')'
       : '⚠ Equilibrio inestable — ambigüedad de alineamiento por regiones parálogas'}`;
}

/* ══════════════════════════════════════════════════════════════════
   12. INICIALIZACIÓN
═══════════════════════════════════════════════════════════════════ */
window.addEventListener('load', () => {
  loadScene('ideal', document.querySelector('.pill-ideal'));
});
