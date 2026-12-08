// Summary deck: joint Love-Rayleigh multimode array waveform inversion (method + results so far)
const pptxgen = require("pptxgenjs");
const path = require("path");
const { applyTheme } = require("/root/.claude/skills/synced/c9fca123-7e77-4a64-aae1-de7a43b68036_9ded2e70-0388-44a7-89f9-7e917ab723a0/pptx/scripts/apply_theme.js");

const R = "/home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/results";
const OUT = "/home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/docs/RL_waveform_inversion_summary.pptx";

const THEME = {
  name: "Abyssal",
  headFontFace: "Cambria",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "1B2430", lt1: "FFFFFF", dk2: "0B2545", lt2: "EEF3F7",
    accent1: "D9603B",   // anisotropy / xi (warm)
    accent2: "2F7FB5",   // velocity / Vsv (cool)
    accent3: "5E9E7E",   // success / green
    accent4: "E8B04A",   // highlight
    accent5: "7A8796",   // neutral grey
    accent6: "8E4A9A",
    hlink: "2F7FB5", folHlink: "8E4A9A",
  },
};
const HEX = THEME.colors;

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";          // 13.33 x 7.5 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "Joint Love-Rayleigh multimode waveform inversion: method and results";
pres.author = "RL_array_multimode_waveform_inv";
const C = pres.SchemeColor;

// ---------- layouts ----------
pres.defineSlideMaster({
  title: "TITLE_DARK",
  background: { color: C.text2 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 2.2, w: 11.7, h: 1.6, fontSize: 40, bold: true, color: C.background1, valign: "bottom", align: "left", margin: 0 }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.8, y: 4.0, w: 11.7, h: 1.4, fontSize: 18, color: C.background2, valign: "top", align: "left", margin: 0 }, text: "" } },
  ],
});
pres.defineSlideMaster({
  title: "CONTENT",
  background: { color: C.background1 },
  margin: [0.5, 0.6, 0.6, 0.6],
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.6, y: 0.35, w: 12.1, h: 0.9, fontSize: 32, bold: true, color: C.text2, valign: "middle", align: "left", margin: 0 }, text: "" } },
  ],
  slideNumber: { x: 12.3, y: 7.0, w: 0.6, h: 0.3, fontSize: 10, color: "7A8796", align: "right" },
});
pres.defineSlideMaster({
  title: "SECTION_DARK",
  background: { color: C.text2 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 0.5, w: 11.7, h: 0.9, fontSize: 32, bold: true, color: C.background1, valign: "middle", align: "left", margin: 0 }, text: "" } },
  ],
  slideNumber: { x: 12.3, y: 7.0, w: 0.6, h: 0.3, fontSize: 10, color: "CADCFC", align: "right" },
});

// ---------- helpers ----------
let nObj = 0;
const id = (s) => `${s}_${++nObj}`;
function text(slide, t, o) { slide.addText(t, Object.assign({ isTextBox: true, objectName: id("text"), color: C.text1, fontSize: 15, valign: "top", margin: 0 }, o)); }
function card(slide, x, y, w, h, fill) {
  slide.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, rectRadius: 0.08, fill: { color: fill || C.background2 }, line: { color: fill || C.background2 }, objectName: id("card") });
}
function dot(slide, x, y, d, fill, label) {   // the deck's motif: numbered/labelled disc
  slide.addShape(pres.shapes.OVAL, { x, y, w: d, h: d, fill: { color: fill }, line: { color: fill }, objectName: id("disc") });
  slide.addText(label, { isTextBox: true, x, y, w: d, h: d, align: "center", valign: "middle", fontSize: 16, bold: true, color: C.background1, margin: 0, objectName: id("disclabel") });
}
function img(slide, file, x, y, w, pxw, pxh, alt) {
  slide.addImage({ path: path.join(R, file), x, y, w, h: w * pxh / pxw, altText: alt, objectName: id("figure") });
}
function bullets(slide, items, o) {
  slide.addText(items.map((t, i) => ({ text: t, options: { bullet: true, breakLine: i < items.length - 1 } })),
    Object.assign({ isTextBox: true, objectName: id("bullets"), fontSize: 15, color: C.text1, paraSpaceAfter: 8, valign: "top", margin: 0 }, o));
}

// ======================================================================
pres.addSection({ title: "Overview" });
let s = pres.addSlide({ masterName: "TITLE_DARK", sectionTitle: "Overview" });
s.addText("Joint Love–Rayleigh multimode array waveform inversion", { placeholder: "title" });
s.addText("Method and synthetic-test results so far: the ξ trade-off ridge, a learned joint V_SV–ξ move, staged reference updates and the overtone-bias test\nDecember 2026", { placeholder: "body" });
s.addNotes("Summary of the RL_array_multimode_waveform_inv work: what the inversion does, what limited it, what was changed, and what the synthetic tests show.");

// ---- key messages
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Overview" });
s.addText("Where the inversion stands", { placeholder: "title" });
const stats = [
  ["0.009", "mean |ξ error| in the best line test (from 0.020 without the joint move)", C.accent3],
  ["1.36", "median R-hat of ξ with restart + lin_burnin (from 2.30)", C.accent2],
  ["+0.057", "deep (250–350 km) ξ bias with 16-branch data and 4 modeled; +0.004 with 8 modeled", C.accent1],
];
stats.forEach(([v, l, col], i) => {
  const x = 0.6 + i * 4.1;
  card(s, x, 1.6, 3.8, 2.6);
  text(s, v, { x: x + 0.3, y: 1.85, w: 3.2, h: 1.1, fontSize: 54, bold: true, color: col, fontFace: THEME.headFontFace });
  text(s, l, { x: x + 0.3, y: 3.05, w: 3.2, h: 1.0, fontSize: 15 });
});
bullets(s, [
  "Without help, ensembles stall along one ridge: shallow ξ too low, deep ξ too high (r ≈ −0.8 over 80 ensembles)",
  "A joint V_SV–ξ move learned during burn-in walks the ensembles along it to the truth end",
  "Restarting around the updated reference, after staged linearization updates (lin_burnin), makes the ensembles agree; now the defaults",
  "Open problem: overtones present in the data but not modeled bias the deep structure strongly",
], { x: 0.6, y: 4.55, w: 12.1, h: 2.3 });
s.addNotes("Three headline numbers. Line test = one event, 41 stations at ~5000 km, synthetic PA5 data with 4 branches.");

// ======================================================================
pres.addSection({ title: "Method" });
s = pres.addSlide({ masterName: "SECTION_DARK", sectionTitle: "Method" });
s.addText("A two-step Bayesian inversion", { placeholder: "title" });
const steps = [
  ["1", "Step 1: reference model", "Fundamental-mode Rayleigh (± Love, ambient-noise) dispersion → isotropic or anisotropic V_SV(z), with uncertainties"],
  ["2", "Step 2: waveforms", "Multimode Love + Rayleigh waveforms across an ocean-bottom array → V_SV(z), ξ(z) by transdimensional parallel tempering"],
  ["3", "Nuisance integrated out", "Per record and branch: amplitude B(ω), time shift τ(ω), arrival angle δθ(ω), marginalized analytically"],
  ["4", "Reference update", "Linearization updates during burn-in, then a full MINEOS + idagrn6 reference from the burn-in mean, and a restart"],
];
steps.forEach(([n, h, b], i) => {
  const y = 1.75 + i * 1.3;
  dot(s, 0.8, y, 0.7, [C.accent2, C.accent1, C.accent4, C.accent3][i], n);
  text(s, h, { x: 1.8, y: y - 0.02, w: 10.6, h: 0.45, fontSize: 20, bold: true, color: C.background1 });
  text(s, b, { x: 1.8, y: y + 0.45, w: 10.6, h: 0.6, fontSize: 15, color: C.background2 });
});
s.addNotes("Data are processed with ASWMS-Q so real and synthetic data go through the same scripts.");

// ---- forward model
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Method" });
s.addText("Forward model: the structure acts only across the array", { placeholder: "title" });
card(s, 0.6, 1.5, 12.1, 1.25, C.background2);
text(s, "U_rjn(ω) = B_rn(ω) · U^ref_rjn(ω) · e^(−iωτ_rn(ω)) · exp{ −iω [ ΔD_j(φ_e + δθ_rn) / c_n(ω; m) − ΔD_j(φ_e) / c_n^ref(ω) ] } · χ_n(ω)",
  { x: 0.85, y: 1.72, w: 11.6, h: 0.8, fontSize: 18, fontFace: "Cambria", italic: true, color: C.text2, valign: "middle" });
const terms = [
  ["U^ref", "Reference-model synthetic of branch n at station j: source, full path, processing", C.accent5],
  ["c_n(ω; m)", "Trial phase velocity, MINEOS kernels at 10 nodes (16–114 s); the only model-dependent term", C.accent1],
  ["τ_rn(ω)", "Time shift common to all stations: source-to-array path (≈ −20 s for Love on the line)", C.accent2],
  ["δθ_rn(ω)", "Arrival-angle anomaly common to all stations: off-great-circle propagation", C.accent4],
  ["B_rn(ω)", "Smooth complex amplitude/phase correction: excitation, focusing, attenuation", C.accent3],
];
terms.forEach(([k, d, col], i) => {
  const y = 3.05 + i * 0.75;
  dot(s, 0.6, y, 0.5, col, "");
  text(s, k, { x: 1.3, y: y + 0.05, w: 2.0, h: 0.45, fontSize: 17, bold: true, color: C.text2, fontFace: "Cambria", italic: true });
  text(s, d, { x: 3.3, y: y + 0.07, w: 9.4, h: 0.45, fontSize: 15 });
});
s.addNotes("Sum over modeled branches (4 by default), inverse FFT, sample in the automatic windows. tau, dth, B are linear or linearized and integrated out with Gaussian priors; the linearization point follows each chain every iteration (one damped Gauss-Newton step).");

// ---- sampling
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Method" });
s.addText("Sampling one iteration of one chain", { placeholder: "title" });
const flow = [
  ["Relinearize", "Move τ, δθ, B points to the conditional mean (≤ 2 s, 3° per step)"],
  ["Structural move", "Birth, death, depth or value move of V_SV / ξ control points, or a learned joint move (40%)"],
  ["Prior strengths", "Five Metropolis steps of the sampled ξ-prior strength; prior only"],
  ["Noise move", "Level σ or AR(1) correlation of one window type"],
  ["Swap", "Exchange states between neighbouring temperatures (6, T ≤ 20)"],
];
flow.forEach(([h, b], i) => {
  const x = 0.6 + i * 2.48;
  card(s, x, 1.7, 2.25, 3.0);
  dot(s, x + 0.78, 1.95, 0.7, [C.accent2, C.accent1, C.accent5, C.accent3, C.accent4][i], String(i + 1));
  text(s, h, { x: x + 0.15, y: 2.85, w: 1.95, h: 0.45, fontSize: 17, bold: true, color: C.text2, align: "center" });
  text(s, b, { x: x + 0.15, y: 3.35, w: 1.95, h: 1.3, fontSize: 14 });
});
bullets(s, [
  "Likelihood: nuisance coefficients integrated out with the Woodbury identity, a 52 × 52 solve per record",
  "4 independent ensembles give a between-ensemble R-hat; 750 burn-in + 750 sampling iterations, plus a 375-iteration second burn-in after a restart",
  "Profiles: transdimensional clamped B-splines for V_SV and ξ between the Moho (7 km) and 350 km; V_SH = V_SV √ξ",
], { x: 0.6, y: 5.0, w: 12.1, h: 1.8 });
s.addNotes("Each temperature carries its own linearization points; swaps move whole states.");

// ======================================================================
pres.addSection({ title: "The trade-off ridge" });
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "The trade-off ridge" });
s.addText("Ensembles stall along a shallow–deep ξ ridge", { placeholder: "title" });
img(s, "ridge_check_line2g_x03/ridge_check3_xi.png", 0.6, 1.45, 8.6, 2139, 856, "Per-ensemble shallow vs deep xi error and misfit gap vs xi error for all line runs");
bullets(s, [
  "Each point is one ensemble; truth is the origin",
  "Shallow and deep errors correlate at r ≈ −0.8: one ridge, different stopping points",
  "Prior strength, block moves and start choices barely moved ensembles along it",
  "Joint-move runs (black, orange, brown) cluster at the truth end",
], { x: 9.45, y: 1.6, w: 3.3, h: 4.6, fontSize: 14 });
text(s, "Line test, 41 stations at 4961 km; synthetic PA5, 4 branches", { x: 0.6, y: 5.0, w: 8.6, h: 0.4, fontSize: 11, color: "7A8796", italic: true });
s.addNotes("The ridge is flat only when V_SV changes with xi: shallow xi down + deep xi up costs little in fit if V_SV follows. One-point moves change only one profile, so they cannot travel along it.");

// ---- joint move
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "The trade-off ridge" });
s.addText("A joint V_SV–ξ move learned within the run", { placeholder: "title" });
img(s, "joint_move_learning/joint_hsnap_line2g_x03_taudj_sx_jb2_rs_wc_01.png", 6.9, 1.35, 5.8, 2292, 1833, "Hessians of the log-posterior at four burn-in iterations, eigenvalues and the widest directions");
const jm = [
  ["Covariance", "Leading eigenvectors of the recent states of the 3 coolest temperatures, every 50 iterations", C.accent2],
  ["Hessian", "Finite-difference log-posterior curvature in 5 + 5 hat functions; eigenvectors with Laplace widths", C.accent1],
  ["Adaptation", "Separate step multipliers toward 30% acceptance; widths capped at 10% of the prior range", C.accent4],
  ["Frozen", "Learned in burn-in only, then fixed: a symmetric proposal, valid MCMC", C.accent3],
];
jm.forEach(([h, b, col], i) => {
  const y = 1.5 + i * 1.3;
  dot(s, 0.6, y, 0.55, col, String(i + 1));
  text(s, h, { x: 1.35, y: y - 0.02, w: 5.3, h: 0.4, fontSize: 18, bold: true, color: C.text2 });
  text(s, b, { x: 1.35, y: y + 0.4, w: 5.3, h: 0.8, fontSize: 14 });
});
text(s, "Right: Hessians at four burn-in iterations (curvature matrix, eigenvalues, widest directions)", { x: 6.9, y: 6.1, w: 5.8, h: 0.5, fontSize: 11, color: "7A8796", italic: true });
s.addNotes("Two bugs were found on the way: the Hessian widths were 1/(mu gn^2) instead of gn^2/mu, and a Hessian taken far from the maximum produced near-null directions with widths of hundreds of scaled units; the width cap fixed the latter.");

// ---- staged reference update
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "The trade-off ridge" });
s.addText("Staged updates, then a restart, make ensembles agree", { placeholder: "title" });
const tl = [
  ["Stage 1", "250 it\nlinearization update"],
  ["Stage 2", "250 it\nlinearization update"],
  ["Stage 3", "250 it\nfull reference update"],
  ["Restart", "375 it second burn-in\njoint move keeps learning"],
  ["Sample", "750 it\nmove frozen"],
];
tl.forEach(([h, b], i) => {
  const x = 0.6 + i * 2.48;
  card(s, x, 1.6, 2.25, 1.7, i === 3 ? "FBE6DE" : C.background2);
  text(s, h, { x: x + 0.15, y: 1.75, w: 1.95, h: 0.45, fontSize: 18, bold: true, color: C.text2, align: "center" });
  text(s, b, { x: x + 0.15, y: 2.25, w: 1.95, h: 0.9, fontSize: 14, align: "center" });
  if (i < 4) s.addShape(pres.shapes.RIGHT_ARROW, { x: x + 2.27, y: 2.33, w: 0.2, h: 0.24, fill: { color: "7A8796" }, line: { color: "7A8796" }, objectName: id("arrow") });
});
s.addChart(pres.charts.BAR, [{ name: "median R-hat of ξ", labels: ["joint move (10 ens.)", "+ restart + cap", "+ lin_burnin", "+ fcont_burn"], values: [2.30, 1.70, 1.36, 1.30] }], {
  x: 0.6, y: 3.6, w: 6.4, h: 3.3, barDir: "bar", chartColors: [HEX.accent2],
  showTitle: true, title: "Median R-hat of ξ (lower is better)", titleFontSize: 14, titleColor: HEX.dk2, titleFontFace: "+mn-lt",
  showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.00", dataLabelFontSize: 12, dataLabelColor: HEX.dk1, dataLabelFontFace: "+mn-lt",
  catAxisLabelColor: HEX.dk1, catAxisLabelFontSize: 12, catAxisLabelFontFace: "+mn-lt", catAxisOrientation: "maxMin",
  valAxisHidden: true, valAxisMinVal: 0, valAxisMaxVal: 2.6, valGridLine: { style: "none" }, catGridLine: { style: "none" }, showLegend: false,
});
bullets(s, [
  "Update kept only if the end-of-burn-in states fit at least as well",
  "lin_burnin: best agreement and fits (gap to true log L 829–1265 vs 1021–1442)",
  "Frequency continuation [50 25 0] s: no gain, worse ξ below 250 km",
  "Defaults now: update_ref 'lin_burnin', pt_restart 'refT1_TNjitter'",
], { x: 7.4, y: 3.8, w: 5.3, h: 3.0, fontSize: 15 });
s.addNotes("Without the restart the ensembles keep the places they reached in the old reference's frame. The restart starts all temperatures around the shared updated reference.");

// ======================================================================
pres.addSection({ title: "Results" });
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Results" });
s.addText("Line test: band errors fall with each change", { placeholder: "title" });
const runs = ["no joint move", "joint move", "+ restart + cap", "+ lin_burnin"];
s.addChart(pres.charts.BAR, [
  { name: "ξ 7–60 km", labels: runs, values: [-0.026, -0.009, -0.007, -0.007] },
  { name: "ξ 160–250 km", labels: runs, values: [0.036, 0.025, 0.016, 0.017] },
], {
  x: 0.6, y: 1.45, w: 7.4, h: 5.4, barDir: "col", barGrouping: "clustered", chartColors: [HEX.accent2, HEX.accent1],
  showTitle: true, title: "Mean per-ensemble ξ error (ensemble mean − truth)", titleFontSize: 14, titleColor: HEX.dk2, titleFontFace: "+mn-lt",
  showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "+0.000;-0.000", dataLabelFontSize: 11, dataLabelColor: HEX.dk1, dataLabelFontFace: "+mn-lt",
  catAxisLabelColor: HEX.dk1, catAxisLabelFontSize: 12, catAxisLabelFontFace: "+mn-lt",
  valAxisLabelColor: "7A8796", valAxisLabelFontSize: 11, valAxisLabelFontFace: "+mn-lt", valAxisLabelFormatCode: "0.00",
  valGridLine: { color: "E3E8EE", size: 0.75 }, catGridLine: { style: "none" },
  showLegend: true, legendPos: "b", legendFontSize: 12, legendFontFace: "+mn-lt", legendColor: HEX.dk1,
});
const tb = [
  [{ text: "", options: { bold: true } }, { text: "ξ cover", options: { bold: true } }, { text: "R-hat ξ", options: { bold: true } }],
  ["no joint move", "59%", "1.96"],
  ["joint move", "64%", "2.30"],
  ["+ restart + cap", "79%", "1.70"],
  ["+ lin_burnin", "73%", "1.36"],
];
s.addTable(tb, { x: 8.4, y: 1.6, w: 4.3, colW: [2.1, 1.1, 1.1], fontSize: 14, color: HEX.dk1, border: { type: "solid", pt: 0.75, color: "D5DDE5" }, fill: { color: HEX.lt1 }, rowH: 0.42, objectName: id("table") });
bullets(s, [
  "Truth: ξ 1.077 (7–60 km), 1.001 (160–250 km)",
  "\"ξ cover\" = share of the profile with the truth inside the 5–95% range",
  "First two rows: 10 ensembles; the rest: 4",
], { x: 8.4, y: 4.15, w: 4.3, h: 2.6, fontSize: 14 });
s.addNotes("Per-ensemble band means of the ensemble-mean xi profile minus the truth, averaged over ensembles. The joint-move row is the fixed-Hessian run (jb2).");

// ---- best posterior
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Results" });
s.addText("Best line posterior recovers the anisotropic lid", { placeholder: "title" });
img(s, "line2g_x03_taudj_sx_jb2_rs_wc_lb/figures/D4_fig10_posterior_pdf.png", 1.47, 1.35, 10.4, 3125, 1458, "Posterior PDFs of Vsv, Vsh and xi for the best line run");
text(s, "Run line2g_x03_taudj_sx_jb2_rs_wc_lb: joint move + restart + width cap + lin_burnin, 4 ensembles. Green: true model; heat map: posterior normalized at each depth. ξ band means 1.069 / 1.056 / 1.018 (true 1.077 / 1.064 / 1.001).",
  { x: 0.6, y: 6.32, w: 11.4, h: 0.55, fontSize: 12, color: "4A5563" });
s.addNotes("Residual errors: Vsv about 0.02 km/s too slow at 7-60 km, where the posterior smooths over the true step at ~60 km.");

// ---- nomelt
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Results" });
s.addText("NoMelt geometry: ξ recovered, posteriors too narrow", { placeholder: "title" });
img(s, "nomelt2g_x03_def/figures/D4_fig10_posterior_pdf.png", 0.6, 1.5, 8.2, 3125, 1458, "Posterior PDFs for the NoMelt geometry with the new defaults");
const nm = [
  ["+0.003", "shallow ξ error (earlier NoMelt runs −0.03 to −0.05)", C.accent3],
  ["+0.024", "deep ξ error, half the earlier +0.050", C.accent2],
  ["33–40%", "of the profile has the truth inside 5–95%", C.accent1],
];
nm.forEach(([v, l, col], i) => {
  const y = 1.5 + i * 1.75;
  card(s, 9.1, y, 3.6, 1.55);
  text(s, v, { x: 9.35, y: y + 0.12, w: 3.1, h: 0.75, fontSize: 36, bold: true, color: col, fontFace: THEME.headFontFace });
  text(s, l, { x: 9.35, y: y + 0.88, w: 3.1, h: 0.6, fontSize: 13 });
});
text(s, "11 events, 4 ensembles, new defaults. The full reference update was rejected (states fit worse), so there was no restart; ensembles disagree (R-hat V_SV 2.8).",
  { x: 0.6, y: 5.55, w: 8.2, h: 0.8, fontSize: 13, color: "4A5563" });
s.addNotes("nomelt2g_x03_def. Gap to the true log L 3,934-5,965 (earlier 4,598-6,711). Archived with waveforms for a local rerun.");

// ---- overtone bias
s = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Results" });
s.addText("Unmodeled overtones bias the deep structure", { placeholder: "title" });
const bands = ["7–60 km", "60–160 km", "160–250 km", "250–350 km"];
s.addChart(pres.charts.BAR, [
  { name: "4-branch data, 4 modeled", labels: bands, values: [-0.007, -0.009, 0.016, 0.001] },
  { name: "16-branch data, 4 modeled", labels: bands, values: [-0.029, -0.005, 0.039, 0.057] },
  { name: "16-branch data, 8 modeled", labels: bands, values: [-0.014, -0.017, 0.025, 0.004] },
], {
  x: 0.6, y: 1.45, w: 7.4, h: 5.4, barDir: "col", barGrouping: "clustered", chartColors: [HEX.accent5, HEX.accent1, HEX.accent3],
  showTitle: true, title: "ξ error by depth band (ensemble mean − truth)", titleFontSize: 14, titleColor: HEX.dk2, titleFontFace: "+mn-lt",
  showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "+0.000;-0.000", dataLabelFontSize: 11, dataLabelColor: HEX.dk1, dataLabelFontFace: "+mn-lt",
  catAxisLabelColor: HEX.dk1, catAxisLabelFontSize: 12, catAxisLabelFontFace: "+mn-lt",
  valAxisLabelColor: "7A8796", valAxisLabelFontSize: 11, valAxisLabelFontFace: "+mn-lt", valAxisLabelFormatCode: "0.00",
  valGridLine: { color: "E3E8EE", size: 0.75 }, catGridLine: { style: "none" },
  showLegend: true, legendPos: "b", legendFontSize: 12, legendFontFace: "+mn-lt", legendColor: HEX.dk1,
});
bullets(s, [
  "Same line test; the \"true\" waveforms contain branches 0–15, the inversion models 0–3",
  "With 4 modeled: deep V_SH +0.21 km/s, V_SV +0.077 km/s too fast at 250–350 km; reference update rejected",
  "With 8 modeled: deep bias mostly gone (ξ +0.004, V_SH +0.03 km/s); update accepted",
  "A residual bias remains at 60–250 km; ξ coverage only 43%",
  "Leftover branches 8–15 go mostly into the Rayleigh noise (σ 4.6× the true level)",
], { x: 8.4, y: 1.6, w: 4.3, h: 5.2, fontSize: 14 });
s.addNotes("line16g_x03_taudj_sx_jb2_rs_wc vs line2g_x03_taudj_sx_jb2_rs_wc. 8-branch run: line16g_x03_taudj_sx_jb2_rs_wc_m8 (nm 8, same data and settings).");

// ======================================================================
pres.addSection({ title: "Next steps" });
s = pres.addSlide({ masterName: "SECTION_DARK", sectionTitle: "Next steps" });
s.addText("Next steps", { placeholder: "title" });
const nx = [
  ["Overtones", "8 modeled branches remove most of the deep bias; test 12–16, or shape windows to limit the rest", C.accent1],
  ["Time-shift prior", "True Love delays (−20 to −37 s) exceed the τ prior std of 15 s: test a wider prior", C.accent4],
  ["NoMelt", "Understand the rejected reference update and the narrow, disagreeing posteriors", C.accent2],
  ["Real data", "Run the defaults on NoMelt data with the archived setup as a template", C.accent3],
];
nx.forEach(([h, b, col], i) => {
  const y = 1.75 + i * 1.3;
  dot(s, 0.8, y, 0.7, col, String(i + 1));
  text(s, h, { x: 1.8, y: y - 0.02, w: 10.6, h: 0.45, fontSize: 20, bold: true, color: C.background1 });
  text(s, b, { x: 1.8, y: y + 0.45, w: 10.6, h: 0.6, fontSize: 15, color: C.background2 });
});
s.addNotes("All runs, figures, scripts and READMEs are archived under RL_array_multimode_waveform_inv/results/; the method is written up in docs/step2_waveform_inversion.pdf.");

(async () => {
  await pres.writeFile({ fileName: OUT });
  await applyTheme(OUT, THEME);
  console.log("wrote " + OUT);
})();
