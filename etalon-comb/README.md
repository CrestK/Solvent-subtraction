# Etalon-comb FSRS delay scan

`index.html` is a single-page web app that simulates a femtosecond stimulated Raman (FSRS) scan in which a broadband probe
is stepped in few-femtosecond steps across a picosecond Raman pump made by an etalon, with three comb teeth passed and with
one. It draws the 2D map (Raman shift from a pixel calibration against delay), the time-integrated spectrum (mOD·ps), the
delay trace of a band, and a delay-to-frequency transform at 6, 10 and 15 fs steps. The model is the third-order FSRS
response for a probe arriving at τ, in closed form for an etalon comb, averaged over the probe's length.

**Inputs:** pump intensity decay τ<sub>p</sub> (default 1 ps), tooth spacing Δν̃ (the etalon's free spectral range, default
50 cm⁻¹), side-tooth intensity (0.5 of the centre tooth), the number of teeth in the comb run (3, 5 or 7; the other run
always has 1 tooth), probe length (FWHM, default 100 fs), centre-tooth wavelength (800 nm, for the table only); delay range
(−0.5 to 5 ps), three step sizes (6, 10, 15 fs), noise (mOD rms per pixel and delay, seeded, default 0); the Raman bands
(position, peak gain, FWHM; cyclohexane band positions by default); the number of pixels (1340) and the calibration
ν̃(p) = c₀ + c₁p + c₂p² + c₃p³ (default: a cubic fit of a grating linear in wavelength, 154–2054 cm⁻¹). Everything
recalculates as you type; inputs are checked in place.

**Output:**

- 2D maps, comb and 1 tooth side by side, at the chosen step: Raman gain (mOD, red gain, blue loss) against delay and Raman
  shift (or pixel), with the pump intensity |E<sub>p</sub>(t)|² and the probe at the picked delay in a strip above. Click to pick a
  band and a delay, drag a rectangle to zoom.
- Spectra: the time integral over the scan (mOD·ps, trapezoid rule) or the spectrum at the picked delay (mOD), both pumps.
  A table gives the time integral at the picked band for each step and the closed form over all delays.
- Delay trace of a band: the 1 fs model and the measured points at the chosen step, both pumps.
- Delay → frequency: each pixel's trace is interpolated (natural cubic spline, default to 1 fs), multiplied by
  e<sup>i2πcν̃<sub>p</sub>t</sup> with ν̃<sub>p</sub> the pixel's Raman shift from the calibration, summed over pixels and Fourier
  transformed, for every step size. Plots: each pixel's transform placed at its own Raman shift (2D), and the sum (real part
  or magnitude) for the three steps with the time integral for comparison, optionally also without interpolation. A table
  gives the sampling limits, the peak, height and FWHM near the picked band, and the differences between steps and to
  the uninterpolated sum.
- Downloads (Igor text, .itx): the two maps as 2D waves (rows = delay scaled in fs, columns = pixel), the calibration wave
  `ramanShift`, the time integrals and the picked band's traces; and the delay → frequency spectra (real and imaginary
  parts, x scaled in cm⁻¹). Parameters are in each wave's note.
- The model and equations at the bottom of the page.

## Model

Pump: E<sub>p</sub>(t) = θ(t) e<sup>−t/2τ<sub>p</sub></sup> Σ<sub>j</sub> a<sub>j</sub> e<sup>−i(ω<sub>0</sub> + jΔω)t</sup>, the exact field of an etalon
behind a filter that passes teeth j (its transmission is a sum of Lorentzian teeth), a<sub>j</sub> = r<sup>j²/2</sup>. Gain for a
broadband probe arriving at τ: G = Σ<sub>k</sub> A<sub>k</sub>γ<sub>k</sub> Re ∫<sub>0</sub><sup>∞</sup> E<sub>p</sub>(τ + s)E<sub>p</sub>*(τ) e<sup>(ix<sub>k</sub> − γ<sub>k</sub>)s</sup> ds,
which is Re Σ<sub>d</sub> C<sub>d</sub>(ν̃) θ(τ) e<sup>−τ/τ<sub>p</sub></sup> e<sup>−idΔωτ</sup>, one term per tooth difference d; the probe's length
enters as a Gaussian spread of its arrival. What this gives:

- One tooth: each band once, FWHM Γ + 1/(2πcτ<sub>p</sub>) (5.3 cm⁻¹ added at 1 ps), rising with the probe and decaying with τ<sub>p</sub>.
- N teeth: N copies of each band, Δν̃ apart (tooth j at Ω − jΔν̃), in the ratio of the tooth intensities. Along the delay
  every copy beats at multiples of Δν̃ (the etalon's pulse train, round trip 1/(cΔν̃) = 667 fs at 50 cm⁻¹), damped by the
  probe as e<sup>−(dΔωσ)²/2</sup>. In the time integral the beats are cut by 1/|1 + idΔωτ<sub>p</sub>| but still move the side
  copies 0.56 cm⁻¹ outward and raise them by 4 % (at 1 ps, 50 cm⁻¹).
- The delay → frequency transform returns a delay-independent gain unchanged; a band that decays with τ<sub>p</sub> comes back
  as a Lorentzian of FWHM 1/(πcτ<sub>p</sub>) convolved with the band (22.4 cm⁻¹ for the 801 band, against 11.8 cm⁻¹ in the time
  integral). With N teeth each band comes back 3N − 2 times (7 for three teeth): a beat lands on the copy of the tooth that
  started the coherence and, the traces being real, on the mirror side too.
- Step size: the traces only hold the slow part (beats, the rise), so 6, 10 and 15 fs give the same transform once each trace
  is interpolated and the pixel frequency is added on the fine grid (differences ≤ 1e-5 of the peak). Added on the measured
  grid instead, a complex sum repeats every 1/(cΔτ) (5559, 3336, 2224 cm⁻¹) and a real (cosine) carrier folds at
  1/(2cΔτ) (2780, 1668, 1112 cm⁻¹).

Not in the model: probe chirp (a chirped white light would also tilt the map), the rise time of the etalon output, pump
depletion and other artefacts near time zero, electronic resonance, the spectrometer's slit function, spectral phase between
the teeth.

## Use

Open `index.html` in a browser. It needs no server, no build step and no network. To publish it, serve the repository
root from any static host, for example GitHub Pages with "Deploy from a branch" set to the repository root; the page is then
at `/etalon-comb/`.

## Files

| path | what |
|---|---|
| `index.html` | the app: markup, the core (`<script id="core">`: pump comb, closed-form FSRS response, probe averaging, time integral, spline, FFT, delay → frequency transform, Igor text and zip writers), the UI and the equations |
| `tests/validate.mjs` | checks the core inside `index.html` |

## Tests

```
node tests/validate.mjs     # about 9 s
```

- Pump and etalon: amplitudes r<sup>j²/2</sup>; for 50 cm⁻¹ and 1 ps the round trip is 667.13 fs, R = 0.7164, finesse 9.37, tooth
  FWHM 5.36 (exact Airy), 5.33 (FSR/finesse) and 5.31 cm⁻¹ (Lorentzian); the pulse train peaks at (Σa)² and repeats every round
  trip to 2e-15.
- Delay terms: f<sub>0</sub> against the closed form ½ e<sup>σ²/2τ<sub>p</sub>² − τ/τ<sub>p</sub></sup> erfc(…) to 5e-8; f<sub>d</sub> after the rise
  against e<sup>z²σ²/2 − zτ</sup> to 1e-14 (beat damping 0.92, 0.73, 0.28 for 50, 100, 200 cm⁻¹ with a 100 fs probe).
- The whole map against brute-force integration of the defining double integral, 1 and 3 teeth, 10 points from −60 fs to
  1.5 ps: 5e-7 mOD (peaks 2–4 mOD). Continuous pump: height A and FWHM Γ exact.
- Time integral: trapezoid sums at 6, 10 and 15 fs against the closed form to 7e-10; one-tooth FWHM 11.8088 cm⁻¹ = Γ +
  1/(2πcτ<sub>p</sub>); three teeth: copies at 750.44, 801.00, 851.56 cm⁻¹, side/centre 0.520 (shift 0.13 cm⁻¹ at τ<sub>p</sub> = 3 ps).
- Traces: one tooth decays at −1/τ<sub>p</sub> to 1e-9; three teeth repeat every round trip to 4e-15.
- Delay → frequency: a delay-independent gain comes back to 3e-8 mOD; one tooth matches the semi-analytic Lorentzian sum to
  2e-6 of the peak at 6 and 15 fs; three teeth give peaks at 651.5 … 950.5 cm⁻¹ (801 + 50k) and each pixel's |F| matches its
  closed form to 2e-4; 6, 10 and 15 fs agree to 1e-5 after interpolation; a cosine carrier on the 15 fs grid folds 1444 →
  780 cm⁻¹ at full height (2e-4 when interpolated or at 6 fs); a complex carrier on the 15 fs grid wraps 2300 → 76.25 cm⁻¹.
- Spline exact at the points and to 7e-5 between them (15 fs → 1 fs on a 333 fs beat); FFT against a direct DFT to 1e-12; the
  default calibration within 0.13 cm⁻¹ of its grating; seeded noise with the rms asked for; the 2D Igor text block reads back
  value for value; the zip's CRC-32 of "123456789" is cbf43926.
