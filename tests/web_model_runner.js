// Runs the model of the web app (docs/app/STYS.html) under Node.js for
// tests/test_web_app.py.  Usage: node web_model_runner.js <app.html> <cases.json> <out.json>
// Each case injects orientations and UFG labels exported from STYS.py,
// runs uniaxial tension (mixed control, as the app's "Hardening curve" tab)
// and radial loading along sigma_xx, and writes the results.
const fs = require('fs'), vm = require('vm');
const [app, inp, outp] = process.argv.slice(2);
const html = fs.readFileSync(app, 'utf8');
const js = html.split('<script>')[1].split('/* ============================ UI state')[0];
const ctx = { Math, Float64Array, Uint8Array, Array, Object, isFinite, console };
vm.createContext(ctx);
vm.runInContext(js + ';this.Model=Model;', ctx);
const cases = JSON.parse(fs.readFileSync(inp, 'utf8')), out = {};
for (const [name, c] of Object.entries(cases)) {
  const o = Object.assign({ seed: 1, accom: 1, mu: 80, c1: 1.0, c2: 1.4, rot: true, fractal: false,
    texture: 'random', texspread: 0 }, c.opts, { R: c.R, isU: c.isU });
  let m = new ctx.Model(o);
  const deps = c.deps, dt = deps / m.gd0, lam = 2 * m.mu * m.nu / (1 - 2 * m.nu);
  let dEp = new Float64Array(9); const T = [];
  for (let i = 0; i < c.nsteps; i++) {
    const sxx = .5 * (m.sig[0][0] + m.sig[0][4]);
    const dl = (-sxx + 2 * m.mu * .5 * (dEp[0] + dEp[4]) + lam * (dEp[0] + dEp[4] + dEp[8]) - lam * deps) / (2 * m.mu + 2 * lam);
    const de = new Float64Array(9); de[0] = dl; de[4] = dl; de[8] = deps; m.stepHard(de, dt);
    dEp = Float64Array.from(m.D[0], (v, a) => .5 * (v + m.D[0][3 * (a % 3) + ((a / 3) | 0)]) * dt);
    T.push(m.sig[0][8]);
  }
  m = new ctx.Model(o); let s = 0; const d = new Float64Array(9); d[0] = 2;
  while (s < c.target - 1e-9) { m.step(d, 2e-4); s += 2; }
  const e = m.tysEnvelopes(c.cls, 360);
  out[name] = { tension: T, isc: m.iscPoints().map(q => [q[0], q[1]]), ri: e.ri, ro: e.ro, epq: m.epq };
}
fs.writeFileSync(outp, JSON.stringify(out));
