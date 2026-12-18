// Checks the numerical core embedded in index.html (<script id="core">) against closed forms, brute-force integration
// of the defining integrals and synthetic signals with known transforms.
//   node tests/validate.mjs        (about 9 s)
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const html = fs.readFileSync(path.join(root, "index.html"), "utf8");
const m = html.match(/<script id="core">([\s\S]*?)<\/script>/);
if (!m) throw new Error("index.html has no <script id=\"core\">");
const names = ["C_CM_FS", "RAD_PER_CM", "FWHM_PER_SIGMA", "DEFAULT_CAL", "CYCLOHEXANE", "combTeeth", "etalonNumbers", "pumpIntensity", "envelopeTerm",
  "envelopeTerms", "lineCoefficients", "scanMap", "traceOf", "modelTrace", "timeIntegral", "timeIntegralExact", "calShifts", "isMonotonic", "delayGrid",
  "pixelWidths", "nearestIndex", "splineResample", "fft", "timeToFrequency", "shearedMap", "peakAndWidth", "writeITX", "crc32", "zipStore"];
// new Function keeps the core in this realm (Node's vm sandbox makes typed arrays much slower)
const core = new Function(m[1] + `\nreturn {${names.join(",")}};`)();
const { C_CM_FS: c, RAD_PER_CM: W } = core;

let fails = 0;
const check = (name, ok, info) => { console.log(`${ok ? "PASS" : "FAIL"}  ${name}${info ? "  " + info : ""}`); if (!ok) fails++; };
const e = (v, d = 1) => Number(v).toExponential(d);
const f = (v, d = 3) => Number(v).toFixed(d);
const bandsOf = list => list.map(([pos, gain, fwhm]) => ({ pos, gain, fwhm }));
const pump = (n, o = {}) => Object.assign({ tauP: 1000, fsr: 50, teeth: core.combTeeth(n, 0.5), probe: 100, bands: bandsOf(core.CYCLOHEXANE) }, o);
const linspace = (a, b, n) => Float64Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
const argmaxNear = (x, y, x0, w) => { let b = -1; for (let i = 0; i < x.length; i++) if (Math.abs(x[i] - x0) <= w && (b < 0 || y[i] > y[b])) b = i; return b; };

// erfc for the closed form: series below 3, continued fraction above
function erfc(x) {
  if (x < 0) return 2 - erfc(-x);
  if (x < 3) { let s = 0, t = x, n = 0; while (Math.abs(t) > 1e-17 * Math.abs(s) || n < 5) { s += t / (2 * n + 1); n++; t *= -x * x / n; } return 1 - 2 / Math.sqrt(Math.PI) * s; }
  let k = 0; for (let n = 80; n >= 1; n--) k = (n / 2) / (x + k);
  return Math.exp(-x * x) / Math.sqrt(Math.PI) / (x + k);
}

// 1. comb teeth and the etalon behind them
{
  const t = core.combTeeth(3, 0.5), t5 = core.combTeeth(5, 0.5), E = core.etalonNumbers(1000, 50, 800);
  const ampOk = Math.abs(t[0].a - Math.SQRT1_2) < 1e-15 && t[1].a === 1 && Math.abs(t5[0].a - 0.25) < 1e-15;
  // Airy tooth FWHM (exact, from the transmission 1/(1 + F sin²(δ/2))) against FSR/finesse and the Lorentzian 1/(2πcτp)
  const Fc = 4 * E.R / (1 - E.R) ** 2, airy = 50 * 2 * 2 * Math.asin(1 / Math.sqrt(Fc)) / (2 * Math.PI);
  check("1 comb amplitudes; etalon for 50 cm⁻¹, 1 ps", ampOk && Math.abs(E.trt - 667.128) < 1e-3 && Math.abs(airy - E.toothFwhm) / airy < 0.01 && Math.abs(E.toothFwhmLor - 5.3088) < 1e-3,
    `round trip ${f(E.trt)} fs, R ${f(E.R, 4)}, finesse ${f(E.finesse, 2)}, tooth FWHM: Airy ${f(airy)}, FSR/finesse ${f(E.toothFwhm)}, 1/(2πcτp) ${f(E.toothFwhmLor)} cm⁻¹, thickness ${f(E.thicknessUm, 1)} µm`);
}

// 2. pump intensity: peak (Σa)² at t = 0 and the pulse train repeats every round trip, decaying by e^(−t_rt/τp)
{
  const P = pump(3), trt = 1 / (c * 50), I0 = core.pumpIntensity(0, P), want = (1 + 2 * Math.SQRT1_2) ** 2;
  let worst = 0; for (let t = 0; t < 3000; t += 37) worst = Math.max(worst, Math.abs(core.pumpIntensity(t + trt, P) - core.pumpIntensity(t, P) * Math.exp(-trt / 1000)));
  check("2 pump |E|²: peak (Σa)², period 1/(cΔν̃)", Math.abs(I0 - want) < 1e-12 && worst < 1e-12 && core.pumpIntensity(-1, P) === 0, `peak ${f(I0, 6)} (want ${f(want, 6)}), periodicity error ${e(worst)}`);
}

// 3. delay term d = 0 against the closed form ½ exp(σ²/2τp² − τ/τp) erfc((σ²/τp − τ)/(√2σ))
{
  const tau = linspace(-250, 4000, 500), tp = 1000, fw = 100, s = fw / core.FWHM_PER_SIGMA, r = core.envelopeTerm(tau, tp, 0, fw);
  let worst = 0, wi = 0;
  for (let i = 0; i < tau.length; i++) { const want = 0.5 * Math.exp(s * s / (2 * tp * tp) - tau[i] / tp) * erfc((s * s / tp - tau[i]) / (Math.SQRT2 * s)); worst = Math.max(worst, Math.abs(r.re[i] - want)); wi = Math.max(wi, Math.abs(r.im[i])); }
  check("3 f₀(τ) = closed form (Gaussian ⊗ one-sided exponential)", worst < 1e-7 && wi === 0, `max |diff| ${e(worst)} over −0.25 … 4 ps (Simpson, step σ/16)`);
}

// 4. delay terms d ≠ 0: after the rise f_d = exp(z²σ²/2 − zτ); without a probe f_d = θ(τ)e^(−zτ)
{
  const tau = linspace(600, 4000, 200), tp = 1000, fw = 100, s = fw / core.FWHM_PER_SIGMA;
  let worst = 0, worst0 = 0, damp = [];
  for (const d of [1, 2, 4]) {
    const w = d * W * 50, r = core.envelopeTerm(tau, tp, w, fw), r0 = core.envelopeTerm(tau, tp, w, 0);
    for (let i = 0; i < tau.length; i++) {
      const zr = 1 / tp, zi = w, z2r = zr * zr - zi * zi, z2i = 2 * zr * zi, er = z2r * s * s / 2 - zr * tau[i], ei = z2i * s * s / 2 - zi * tau[i];
      const amp = Math.exp(er), wr = amp * Math.cos(ei), wim = amp * Math.sin(ei);
      worst = Math.max(worst, Math.hypot(r.re[i] - wr, r.im[i] - wim) / Math.exp(-tau[i] / tp));
      worst0 = Math.max(worst0, Math.hypot(r0.re[i] - Math.exp(-zr * tau[i]) * Math.cos(zi * tau[i]), r0.im[i] + Math.exp(-zr * tau[i]) * Math.sin(zi * tau[i])));
    }
    damp.push(f(Math.exp(-((w * s) ** 2) / 2), 3));
  }
  check("4 f_d(τ) after the rise = exp(z²σ²/2 − zτ); no probe = θ e^(−zτ)", worst < 1e-9 && worst0 < 1e-14, `max relative diff ${e(worst)}, ${e(worst0)}; beat damping for 50, 100, 200 cm⁻¹: ${damp.join(", ")}`);
}

// 5. the whole map against brute-force integration of the definition:
//    G = Σ_k A_k γ_k Re ∫ g(τ′) ∫₀^∞ E(τ−τ′+s) E*(τ−τ′) e^((ix−γ)s) ds dτ′   (Simpson in τ′ from the pump onset, rectangle-free)
{
  const Ep = (t, P) => { if (t < 0) return [0, 0]; const dw = W * P.fsr; let re = 0, im = 0; for (const q of P.teeth) { re += q.a * Math.cos(q.j * dw * t); im -= q.a * Math.sin(q.j * dw * t); } const a = Math.exp(-t / (2 * P.tauP)); return [a * re, a * im]; };
  function brute(P, y, tau) {
    const s = P.probe / core.FWHM_PER_SIGMA, b = P.bands[0], gam = Math.PI * c * b.fwhm, x = W * (b.pos - y), ds = 0.5;
    const inner = t => { // ∫₀^∞ E(t+s)E*(t) e^((ix−γ)s) ds, trapezoid to 25 ps
      const e0 = Ep(t, P); let ir = 0;
      for (let sv = 0; sv < 25000; sv += ds) {
        const e1 = Ep(t + sv, P), pr = e1[0] * e0[0] + e1[1] * e0[1], pi = e1[1] * e0[0] - e1[0] * e0[1], dd = Math.exp(-gam * sv);
        ir += (sv === 0 ? 0.5 : 1) * (pr * dd * Math.cos(x * sv) - pi * dd * Math.sin(x * sv));
      }
      return b.gain * gam * ir * ds;
    };
    const lo = -7 * s, hi = Math.min(7 * s, tau); if (hi <= lo) return 0;   // τ − τ′ ≥ 0
    const n = 200, h = (hi - lo) / n; let acc = 0;
    for (let k = 0; k <= n; k++) { const tp = lo + k * h, g = Math.exp(-tp * tp / (2 * s * s)) / (s * Math.sqrt(2 * Math.PI)); acc += (k === 0 || k === n ? 1 : k % 2 ? 4 : 2) * g * inner(tau - tp); }
    return acc * h / 3;
  }
  let worst = 0; const rows = [];
  for (const n of [1, 3]) {
    const P = pump(n, { bands: bandsOf([[801, 4, 6.5]]) });
    for (const [y, tau] of [[801, 300], [751, 40], [851, 700], [790, -60], [805, 1500]]) {
      const got = core.scanMap(P, Float64Array.of(y), Float64Array.of(tau)).G[0], want = brute(P, y, tau);
      worst = Math.max(worst, Math.abs(got - want)); rows.push(`${n}t ${y}/${tau}: ${f(got, 5)}`);
    }
  }
  check("5 2D map = brute-force double integral (1 and 3 teeth, 5 points each)", worst < 2e-5, `max |diff| ${e(worst)} mOD (peaks ≈ 2–4 mOD); ${rows.slice(0, 4).join("; ")} …`);
}

// 6. continuous pump, one tooth: Lorentzian of height A and FWHM Γ at Ω
{
  const P = pump(1, { tauP: 1e12, bands: bandsOf([[1000, 3, 8]]) }), y = linspace(950, 1050, 2001);
  const G = core.scanMap(P, y, Float64Array.of(5000)).G, pw = core.peakAndWidth(y, G, 1000, 5);
  check("6 continuous pump: height A, FWHM Γ at Ω", Math.abs(pw.height - 3) < 1e-6 && Math.abs(pw.fwhm - 8) < 0.01 && Math.abs(pw.pos - 1000) < 1e-3, `height ${f(pw.height, 6)}, FWHM ${f(pw.fwhm, 4)}, at ${f(pw.pos, 4)}`);
}

// 7. time integral: trapezoid sums at 6, 10, 15 fs = closed form Re Σ C_d/z_d; one tooth: FWHM Γ + 1/(2πcτp)
{
  const y = core.calShifts(core.DEFAULT_CAL, 1340), out = [];
  let worst = 0;
  for (const n of [1, 3]) {
    const P = pump(n), X = core.timeIntegralExact(y, P); let pk = 0; for (const v of X) pk = Math.max(pk, Math.abs(v));
    for (const st of [6, 10, 15]) { const I = core.timeIntegral(core.scanMap(P, y, core.delayGrid(-600, 25000, st))); let d = 0; for (let p = 0; p < y.length; p++) d = Math.max(d, Math.abs(I[p] - X[p])); worst = Math.max(worst, d / pk); out.push(e(d / pk)); }
  }
  const yf = linspace(780, 820, 4001), X1 = core.timeIntegralExact(yf, pump(1, { bands: bandsOf([[801, 4, 6.5]]) })), pw = core.peakAndWidth(yf, X1, 801, 3);
  const wantW = 6.5 + 1 / (2 * Math.PI * c * 1000);
  check("7 time integral: sums = closed form; 1 tooth FWHM = Γ + 1/(2πcτp)", worst < 1e-4 && Math.abs(pw.fwhm - wantW) < 0.005,
    `max diff / peak (1 tooth 6/10/15 fs, 3 teeth 6/10/15 fs): ${out.join(", ")}; FWHM ${f(pw.fwhm, 4)} (want ${f(wantW, 4)}), area ${f(pw.height, 4)} mOD·ps (τp·A·γ/(γ+1/2τp) = ${f(4 * 1000 / 1000 * (Math.PI * c * 6.5) / (Math.PI * c * 6.5 + 1 / 2000), 4)})`);
}

// 8. three teeth: copies at Ω − jΔν̃, heights ≈ tooth intensities; the beat terms (cut by 1/|1 + idΔωτp|) shift the side copies a little,
//    less for a longer pump
{
  const y = linspace(650, 950, 6001), pos = tp => { const X = core.timeIntegralExact(y, pump(3, { tauP: tp, bands: bandsOf([[801, 4, 6.5]]) })); return [751, 801, 851].map(v => core.peakAndWidth(y, X, v, 10)); };
  const pk = pos(1000), pk3 = pos(3000), ratio = [pk[0].height / pk[1].height, pk[2].height / pk[1].height];
  const sh1 = pk[2].pos - 851, sh3 = pk3[2].pos - 851;
  check("8 3 teeth: copies at 751, 801, 851 cm⁻¹, side/centre ≈ 0.5", pk.every((q, i) => Math.abs(q.pos - (751 + 50 * i)) < 1) && Math.abs(pk[1].pos - 801) < 1e-3 && ratio.every(r => Math.abs(r - 0.5) < 0.05) && sh3 < sh1 / 2,
    `peaks ${pk.map(q => f(q.pos, 2)).join(", ")}; side/centre ${ratio.map(r => f(r, 3)).join(", ")}; outward shift of the side copies ${f(sh1, 2)} cm⁻¹ at τp = 1 ps, ${f(sh3, 2)} at 3 ps`);
}

// 9. delay traces: one tooth decays as e^(−τ/τp); three teeth repeat every round trip after the rise
{
  const P1 = pump(1), P3 = pump(3), sh = Float64Array.of(801), tau = linspace(1000, 4000, 301);
  const g1 = core.traceOf(core.scanMap(P1, sh, tau), 0), slope = (Math.log(g1[300]) - Math.log(g1[0])) / 3000;
  const trt = 1 / (c * 50), t2 = tau.map(v => v + trt), a = core.traceOf(core.scanMap(P3, sh, tau), 0), b = core.traceOf(core.scanMap(P3, sh, t2), 0);
  let worst = 0, amp = 0; for (let i = 0; i < tau.length; i++) { worst = Math.max(worst, Math.abs(b[i] * Math.exp(trt / 1000) - a[i])); amp = Math.max(amp, Math.abs(a[i])); }
  check("9 trace: 1 tooth slope −1/τp; 3 teeth periodic in 1/(cΔν̃)", Math.abs(slope + 1e-3) < 1e-9 && worst < 1e-9 * Math.max(1, amp), `slope ${e(slope, 6)} fs⁻¹, periodicity error ${e(worst)} mOD`);
}

// 10. modelTrace (the slice plot's 1 fs curve) = scanMap on the same grid
{
  const P = pump(3), y = core.calShifts(core.DEFAULT_CAL, 1340), tau = core.delayGrid(-500, 5000, 6), M = core.scanMap(P, y, tau);
  const tr = core.modelTrace(core.envelopeTerms(tau, P), core.lineCoefficients(y, P), 400); let d = 0; const g = core.traceOf(M, 400);
  for (let i = 0; i < tau.length; i++) d = Math.max(d, Math.abs(tr[i] - g[i]));
  check("10 modelTrace = scanMap row", d < 1e-12, `max |diff| ${e(d)}`);
}

// 11. delay → frequency: a gain that does not change with delay comes back unchanged
{
  const y = core.calShifts(core.DEFAULT_CAL, 1340), tau = core.delayGrid(-4000, 4000, 6), nt = tau.length, G = new Float64Array(y.length * nt);
  const band = v => 2 * Math.exp(-4 * Math.LN2 * ((v - 1000) / 60) ** 2) + 0.7 * Math.exp(-4 * Math.LN2 * ((v - 600) / 40) ** 2), S = p => band(y[p]);
  for (let p = 0; p < y.length; p++) G.fill(S(p), p * nt, (p + 1) * nt);
  const T = core.timeToFrequency({ G, np: y.length, nt, tau, shifts: y }, { dt: 2, nuLo: 400, nuHi: 1200, bin: 0.25 });
  let worst = 0, im = 0;
  for (let i = 0; i < T.nu.length; i++) { worst = Math.max(worst, Math.abs(T.re[i] - band(T.nu[i]))); im = Math.max(im, Math.abs(T.im[i])); }
  check("11 transform of a delay-independent gain = the gain", worst < 0.03 && im < 0.01, `max |Re T − S| ${e(worst)} mOD, max |Im T| ${e(im)} (peak 2 mOD; ±4 ps window)`);
}

// 12. one tooth: transform = Σ_p Δν̃_p c Re C₀(p) F₀(ν − ν̃_p), F₀(f) = e^(−(2πcfσ)²/2) / (1/τp + i2πcf)
{
  const y = core.calShifts(core.DEFAULT_CAL, 1340), P = pump(1, { bands: bandsOf([[801, 4, 6.5], [1444, 2.2, 9]]) }), s = 100 / core.FWHM_PER_SIGMA;
  const C = core.lineCoefficients(y, P), wpx = core.pixelWidths(y), out = [];
  let worst = 0, peak = 0;
  for (const st of [6, 15]) {
    const T = core.timeToFrequency(core.scanMap(P, y, core.delayGrid(-600, 25000, st)), { dt: 1, nuLo: 700, nuHi: 1550, bin: 1 });
    for (let i = 0; i < T.nu.length; i += 7) {
      let wr = 0, wi = 0;
      for (let p = 0; p < y.length; p++) {
        const fr = T.nu[i] - y[p], om = W * fr, g = Math.exp(-((om * s) ** 2) / 2), den = 1e-6 + om * om, Fr = g * 1e-3 / den, Fi = -g * om / den;
        wr += wpx[p] * c * C.re[0][p] * Fr; wi += wpx[p] * c * C.re[0][p] * Fi;   // the trace is Re[C₀ f₀], and F₀(−f)* = F₀(f)
      }
      worst = Math.max(worst, Math.hypot(T.re[i] - wr, T.im[i] - wi)); peak = Math.max(peak, Math.abs(wr));
    }
    const pw = core.peakAndWidth(T.nu, T.re, 801, 10); out.push(`${st} fs: 801 band at ${f(pw.pos, 2)}, FWHM ${f(pw.fwhm, 2)}`);
  }
  check("12 1 tooth: transform = Lorentzian-broadened sum (semi-analytic)", worst / peak < 2e-3, `max |diff| / peak ${e(worst / peak)}; ${out.join("; ")} cm⁻¹ (time integral FWHM 11.81)`);
}

// 13. three teeth: copy j (pixel Ω − jΔν̃) beats at ±(j − l)Δν̃ (coherence started by tooth l); placed at the pixel's shift that gives
//     Ω − lΔν̃ and the mirror Ω − (2j − l)Δν̃, so the sum has 3N − 2 = 7 peaks, Ω + kΔν̃ for k = −3 … 3.
//     The per-pixel transform |F_p(f)| (sheared map) against its closed form ½ Σ_d [C_d F_d(f) + C_d* F_(−d)(f)], F_d(f) = e^(−(2πcfσ)²/2) / (1/τp + i(dΔω + 2πcf))
{
  const y = core.calShifts(core.DEFAULT_CAL, 1340), P = pump(3, { bands: bandsOf([[801, 4, 6.5]]) }), M = core.scanMap(P, y, core.delayGrid(-500, 5000, 10));
  const T = core.timeToFrequency(M, { dt: 1, nuLo: 550, nuHi: 1050, bin: 0.5 }), pos = [-3, -2, -1, 0, 1, 2, 3].map(k => core.peakAndWidth(T.nu, T.re, 801 + 50 * k, 12).pos);
  const ML = core.scanMap(P, y, core.delayGrid(-500, 25000, 10)), sh = core.shearedMap(ML, { rows: 1340, nuLo: 550, nuHi: 1050, fMax: 250, nNu: 2001, bin: 0.25 });
  const s = 100 / core.FWHM_PER_SIGMA, dw = W * 50, info = [];
  let worst = 0;
  for (const y0 of [751, 801, 851]) {
    const r = core.nearestIndex(sh.rowShift, y0), C = core.lineCoefficients(Float64Array.of(sh.rowShift[r]), P), row = sh.Z.subarray(r * sh.nNu, (r + 1) * sh.nNu);
    let mx = 0, d = 0;
    for (let j = 0; j < sh.nNu; j++) {
      const fr = sh.nu[j] - sh.rowShift[r]; if (Math.abs(fr) > 250) continue;
      const g = Math.exp(-((W * fr * s) ** 2) / 2); let re = 0, im = 0;
      C.ds.forEach((dd, k) => {
        const Fd = [1e-3, dd * dw + W * fr], Fm = [1e-3, -dd * dw + W * fr], n1 = Fd[0] ** 2 + Fd[1] ** 2, n2 = Fm[0] ** 2 + Fm[1] ** 2;
        const a1r = g * Fd[0] / n1, a1i = -g * Fd[1] / n1, a2r = g * Fm[0] / n2, a2i = -g * Fm[1] / n2;   // F_d, F_(−d)
        re += 0.5 * (C.re[k][0] * a1r - C.im[k][0] * a1i + C.re[k][0] * a2r + C.im[k][0] * a2i); im += 0.5 * (C.re[k][0] * a1i + C.im[k][0] * a1r + C.re[k][0] * a2i - C.im[k][0] * a2r);
      });
      const want = c * Math.hypot(re, im); mx = Math.max(mx, want); d = Math.max(d, Math.abs(row[j] - want));
    }
    worst = Math.max(worst, d / mx);
    const bt = (y0 === 801 ? [-50, 0, 50] : [-100, -50, 0, 50, 100]).map(b => f(sh.nu[argmaxNear(sh.nu, row, sh.rowShift[r] + b, 12)] - sh.rowShift[r], 1));
    info.push(`${y0}: ${bt.join(", ")}`);
  }
  check("13 3 teeth: 7 transform peaks 801 + 50k (k = −3 … 3); per-pixel |F| = closed form", pos.every((p, i) => Math.abs(p - (651 + 50 * i)) < 1.5) && worst < 1e-3,
    `peaks ${pos.map(p => f(p, 1)).join(", ")}; |F| rows at 751, 801, 851: max diff / max ${e(worst)}; beat peaks (cm⁻¹) ${info.join("; ")}`);
}

// 14. step size: with interpolation 6, 10 and 15 fs give the same spectrum; adding the pixel frequency on the measured grid folds
{
  const y = core.calShifts(core.DEFAULT_CAL, 1340), res = [];
  for (const n of [1, 3]) {
    const P = pump(n), Ts = [6, 10, 15].map(st => core.timeToFrequency(core.scanMap(P, y, core.delayGrid(-500, 5000, st)), { dt: 1, nuLo: 0, nuHi: 2300, bin: 1 }));
    let pk = 0; for (const v of Ts[0].re) pk = Math.max(pk, Math.abs(v));
    let d = 0; for (let k = 1; k < 3; k++) for (let i = 0; i < Ts[0].re.length; i++) d = Math.max(d, Math.hypot(Ts[k].re[i] - Ts[0].re[i], Ts[k].im[i] - Ts[0].im[i]));
    res.push(d / pk);
  }
  // one band at 1444 cm⁻¹, real carrier: on the 15 fs grid it folds to 1/(cΔτ) − 1444 = 780 cm⁻¹; interpolated, or at 6 fs, it does not
  const P = pump(1, { bands: bandsOf([[1444, 2.2, 9]]) }), at = (T, v) => { const i = core.nearestIndex(T.nu, v); return Math.hypot(T.re[i], T.im[i]); };   // magnitudes: the folded part gets the wrong origin phase
  const M15 = core.scanMap(P, y, core.delayGrid(-500, 5000, 15)), M6 = core.scanMap(P, y, core.delayGrid(-500, 5000, 6)), o = { nuLo: 300, nuHi: 2000, bin: 0.5, carrier: "cos" };
  const raw15 = core.timeToFrequency(M15, Object.assign({}, o, { dt: 0 })), int15 = core.timeToFrequency(M15, Object.assign({}, o, { dt: 1 })), raw6 = core.timeToFrequency(M6, Object.assign({}, o, { dt: 0 }));
  const fold = 1 / (c * 15) - 1444, pk = at(int15, 1444);
  const ok = res.every(r => r < 5e-3) && at(raw15, fold) > 0.5 * pk && at(int15, fold) < 0.01 * pk && at(raw6, fold) < 0.01 * pk;
  check("14 6/10/15 fs agree after interpolation; cos carrier on the 15 fs grid folds 1444 → 780", ok,
    `max diff / peak 1 tooth ${e(res[0])}, 3 teeth ${e(res[1])}; at ${f(fold, 1)} cm⁻¹: 15 fs raw ${f(at(raw15, fold) / pk, 3)}, 15 fs interpolated ${e(at(int15, fold) / pk)}, 6 fs raw ${e(at(raw6, fold) / pk)} × the 1444 peak`);
}

// 15. complex carrier on the measured grid repeats every 1/(cΔτ): a band at 2300 cm⁻¹ shows up at 2300 − 2223.9 = 76 cm⁻¹ at 15 fs
{
  const y = linspace(100, 2400, 1600), P = pump(1, { bands: bandsOf([[2300, 2, 8]]) }), M = core.scanMap(P, y, core.delayGrid(-500, 5000, 15));
  const raw = core.timeToFrequency(M, { dt: 0, nuLo: 0, nuHi: 2400, bin: 0.5 }), fine = core.timeToFrequency(M, { dt: 1, nuLo: 0, nuHi: 2400, bin: 0.5 });
  const mag = T => T.re.map((v, i) => Math.hypot(v, T.im[i])), wrap = 2300 - 1 / (c * 15);   // magnitudes: the wrapped part gets the wrong origin phase
  const pr = core.peakAndWidth(raw.nu, mag(raw), wrap, 15), pf = core.peakAndWidth(fine.nu, mag(fine), 2300, 15), leak = mag(fine)[core.nearestIndex(fine.nu, wrap)];
  check("15 complex carrier, 15 fs measured grid: 2300 cm⁻¹ wraps to 76; interpolated: stays", Math.abs(pr.pos - wrap) < 1 && pr.height > 0.9 * pf.height && leak < 0.01 * pf.height,
    `wrapped peak at ${f(pr.pos, 2)} (want ${f(wrap, 2)}), height ${f(pr.height / pf.height, 3)} × the true one; interpolated: peak at ${f(pf.pos, 2)}, ${e(leak / pf.height)} at ${f(wrap, 0)}`);
}

// 16. the spline goes through the measured points and follows a smooth trace between them
{
  const h = 15, n = 300, yv = Float64Array.from({ length: n }, (_, i) => Math.exp(-i * h / 1500) * Math.cos(2 * Math.PI * i * h / 333)), out = core.splineResample(yv, h, 1, (n - 1) * h + 1);
  let nodes = 0, mid = 0;
  for (let i = 0; i < n; i++) nodes = Math.max(nodes, Math.abs(out[i * h] - yv[i]));
  for (let k = 3 * h; k < (n - 3) * h; k++) mid = Math.max(mid, Math.abs(out[k] - Math.exp(-k / 1500) * Math.cos(2 * Math.PI * k / 333)));
  check("16 spline: exact at the points, 15 fs → 1 fs on a 333 fs beat", nodes < 1e-14 && mid < 2e-4, `at the points ${e(nodes)}, between ${e(mid)}`);
}

// 17. FFT against a direct DFT
{
  const N = 64, re = Float64Array.from({ length: N }, (_, i) => Math.sin(0.3 * i) + 0.1 * i), im = Float64Array.from({ length: N }, (_, i) => Math.cos(0.7 * i * i)), r2 = re.slice(), i2 = im.slice();
  core.fft(r2, i2, false);
  let d = 0; for (let k = 0; k < N; k++) { let sr = 0, si = 0; for (let j = 0; j < N; j++) { const a = -2 * Math.PI * j * k / N; sr += re[j] * Math.cos(a) - im[j] * Math.sin(a); si += re[j] * Math.sin(a) + im[j] * Math.cos(a); } d = Math.max(d, Math.hypot(sr - r2[k], si - i2[k])); }
  check("17 FFT = direct DFT", d < 1e-11, `max |diff| ${e(d)}`);
}

// 18. calibration: the default cubic follows the grating it was fitted to; monotonic check
{
  const y = core.calShifts(core.DEFAULT_CAL, 1340); let d = 0;
  for (let p = 0; p < 1340; p++) d = Math.max(d, Math.abs(y[p] - (1e7 / 800 - 1e7 / (810 + 0.11 * p))));
  check("18 default calibration within 0.14 cm⁻¹ of the grating; monotonic", d < 0.14 && core.isMonotonic(y) && !core.isMonotonic(Float64Array.of(1, 3, 2)) && y[0] === core.DEFAULT_CAL[0],
    `max |diff| ${f(d, 3)} cm⁻¹, ${f(y[0], 2)} … ${f(y[1339], 2)} cm⁻¹`);
}

// 19. noise is seeded and has the rms asked for
{
  const y = linspace(300, 400, 200), tau = core.delayGrid(-500, 3000, 10), P = pump(1, { bands: bandsOf([[2000, 1, 8]]) });
  const a = core.scanMap(P, y, tau, { noise: 0.05, seed: 7 }), b = core.scanMap(P, y, tau, { noise: 0.05, seed: 7 }), z = core.scanMap(P, y, tau);
  let ss = 0; for (let i = 0; i < a.G.length; i++) ss += (a.G[i] - z.G[i]) ** 2;
  const rms = Math.sqrt(ss / a.G.length);
  check("19 noise: seeded, rms as set", a.G.every((v, i) => v === b.G[i]) && Math.abs(rms - 0.05) < 0.002, `rms ${f(rms, 4)} mOD over ${a.G.length} points`);
}

// 20. Igor text: the 2D block reads back (rows = delay, columns = pixel) with its scaling; the zip is a valid stored archive
{
  const G = Float64Array.from({ length: 3 * 4 }, (_, i) => i * 0.5 - 1.25), txt = core.writeITX([{ matrix: { name: "map 1", data: G, np: 3, nt: 4, x0: -500, dx: 6, xUnits: "fs", dataUnits: "mOD", note: "a\nb" } },
    { waves: [{ name: "ramanShift", data: [1, 2, 3], dataUnits: "cm-1" }, { name: "int", data: [NaN, Infinity, 1e-300] }] }]);
  const lines = txt.split("\n"), i0 = lines.indexOf("BEGIN"), rows = lines.slice(i0 + 1, i0 + 5).map(l => l.trim().split("\t").map(Number));
  const okMap = lines[1] === "WAVES/D/N=(4,3)\tmap_1" && rows.every((r, n) => r.length === 3 && r.every((v, p) => v === G[p * 4 + n])) && txt.includes('SetScale/P x -500,6,"fs", map_1') && txt.includes('Note/K map_1, "a\\rb"') && txt.includes("\t1\tNaN\n\t2\tINF\n\t3\t1e-300\n");
  const enc = new TextEncoder(), crc = core.crc32(enc.encode("123456789")), z = core.zipStore([{ name: "a.itx", data: enc.encode(txt) }]), dv = new DataView(z.buffer);
  const okZip = crc === 0xcbf43926 && dv.getUint32(0, true) === 0x04034b50 && dv.getUint32(z.length - 22, true) === 0x06054b50 && new TextDecoder().decode(z.subarray(35, 35 + txt.length)) === txt;
  check("20 .itx 2D wave reads back; zip stored, CRC-32 of “123456789” = cbf43926", okMap && okZip, `crc ${crc.toString(16)}, zip ${z.length} bytes`);
}

console.log(fails ? `${fails} FAILED` : "all passed");
process.exit(fails ? 1 : 0);
