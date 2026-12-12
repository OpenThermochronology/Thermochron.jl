// The page of the inversion (constkinetics.html and varkinetics.html): reading the data, running the inversion in a worker (`build/*.worker.mjs`, which `compile_shlib` generates), and drawing what it sends. The page says which library it
// has (`data-library` of the body, and the function of it to call in `data-call`), and has the kinetics too if it is the one that inverts for them (a `div` with the id `kinetics`).
const $ = (id) => document.getElementById(id);
let julia, measurements;
let started;           // when the inversion started
let results;           // the rows of the table of results
let boxes = [];        // each [youngest age, oldest age, lowest temperature, highest temperature]
let current;            // what is shown of the paths: { image, tmax, Tmin, Tmax }
let shown;             // the ranges of the plot of the paths: { tmax, Tmin, Tmax }
let hires;             // the figure of a finished inversion: { image, nT, nt, tmax, Tmin, Tmax, boxes }
let busy = false;      // whether the boxes are locked: from when a run begins until `reset`, since the results are for the boxes that it was given
let drag;              // the box being drawn: its two corners, [age, temperature]

// the fields of one line of a CSV file, in which a field in quotes can hold commas
function fields(line) {
  const out = [''];
  let quoted = false;
  for (const c of line) {
    if (c === '"') quoted = !quoted;
    else if (c === ',' && !quoted) out.push('');
    else out[out.length - 1] += c;
  }
  return out.map((s) => s.trim());
}

// the kinds of data of `build.jl`
const ZIRCON_HE = 0, APATITE_HE = 1, APATITE_FT = 2, TRACK_LENGTH = 3, ORIENTED_TRACK_LENGTH = 4;
const ZIRCON_FT = 5, ZIRCON_TRACK_LENGTH = 6, MONAZITE_FT = 7, MONAZITE_TRACK_LENGTH = 8;
const SPHERICAL_HE = 9, PLANAR_HE = 10, SPHERICAL_AR = 11, PLANAR_AR = 12;
// the stopping power of a mineral for alpha particles, as `alphastoppingpower` of Thermochron has it (`NaN`, for a mineral that is not here: its average, which Thermochron uses and warns of)
const STOPPING_POWER = {
  apatite: 1.0, zircon: 1.2082235609872582, titanite: 1.076593548244311, sphene: 1.076593548244311, monazite: 1.1633813225022829, xenotime: 1.2369421530297124,
  rutile: 1.227818975881152, magnetite: 1.3482551879811657, hematite: 1.3860091775480607, goethite: 1.2106968510177099, barite: 1.0358153480322465,
};
// what the kinds of data are, for the table of the model values and the plots: the ages (with the name of the measurement and the plots'
// name and color), and the track lengths
const AGES = new Map([
  [ZIRCON_HE, { measurement: 'He age (Ma)', name: 'zircon He', color: '#1f77b4' }],
  [APATITE_HE, { measurement: 'He age (Ma)', name: 'apatite He', color: '#d95f02' }],
  [APATITE_FT, { measurement: 'fission track age (Ma)', name: 'apatite FT', color: '#1b9e77' }],
  [ZIRCON_FT, { measurement: 'fission track age (Ma)', name: 'zircon FT', color: '#7570b3' }],
  [MONAZITE_FT, { measurement: 'fission track age (Ma)', name: 'monazite FT', color: '#e7298a' }],
  [SPHERICAL_HE, { measurement: 'He age (Ma)', name: 'other He, sphere', color: '#a6761d' }],
  [PLANAR_HE, { measurement: 'He age (Ma)', name: 'other He, slab', color: '#8c510a' }],
  [SPHERICAL_AR, { measurement: 'Ar age (Ma)', name: 'Ar, sphere', color: '#666666' }],
  [PLANAR_AR, { measurement: 'Ar age (Ma)', name: 'Ar, slab', color: '#17becf' }],
]);
const LENGTHS = new Map([[TRACK_LENGTH, 'track lengths'], [ORIENTED_TRACK_LENGTH, 'c-axis projected track lengths'], [ZIRCON_TRACK_LENGTH, 'zircon track lengths'], [MONAZITE_TRACK_LENGTH, 'monazite track lengths']]);

// the measurements of the text, checked here: an error in the compiled code would stop the library. A row can have a He
// age, a fission track age and a track length, each of which is a measurement of its own.
function parse(text) {
  const lines = text.split(/\r?\n/).filter((line) => line.trim() && !line.startsWith('#'));
  if (lines.length < 2) throw new Error('There are no data.');
  const head = fields(lines[0]);
  for (const c of ['mineral', 'crystallization age [Ma]']) if (!head.includes(c)) throw new Error(`There is no column named "${c}".`);
  const used = [], skipped = [];
  lines.slice(1).forEach((line, k) => {
    const f = fields(line);
    const text = (c) => f[head.indexOf(c)] ?? '';
    const name = text('grain name') || `row ${k + 1}`;
    // (`NaN` for what is not there)
    const number = (c) => {
      const s = text(c);
      if (s === '') return NaN;
      const x = Number(s);
      if (!Number.isFinite(x)) throw new Error(`${name}: "${s}" in the column "${c}" is not a number.`);
      return x;
    };
    const zeroIfMissing = (c) => number(c) || 0;
    const mineral = text('mineral').toLowerCase();
    const oldest = number('crystallization age [Ma]');
    const kinetics = ['dpar [um]', 'F [apfu]', 'Cl [apfu]', 'OH [apfu]', 'rmr0'].map(number);
    const before = used.length;
    const add = (kind, value, second, extra) => {
      if (!(oldest > 0)) throw new Error(`${name}: the crystallization age has to be positive.`);
      used.push({ name, kind, value, second, values: [kind, oldest, ...extra.halfwidth, value, second, ...extra.concentrations, ...extra.kinetics] });
    };
    const none = { halfwidth: [0], concentrations: [0, 0, 0, 0, 0, 0], kinetics: [NaN, NaN, NaN, NaN, NaN] };
    const checkAge = (age, sigma) => {
      if (!(age > 0 && age < oldest && sigma > 0)) throw new Error(`${name}: an age has to be positive and less than the crystallization age, and its sigma positive.`);
    };

    const he = number('raw He age [Ma]'), heSigma = number('raw He age sigma [Ma]');
    // the grain of a He age: its halfwidth and the concentrations in it and around it
    const grain = () => {
      const halfwidth = number('halfwidth [um]');
      if (!(halfwidth >= 5 && halfwidth <= 1000)) throw new Error(`${name}: the halfwidth has to be between 5 and 1000 um.`);
      const concentrations = ['U238 [ppm]', 'Th232 [ppm]', 'Sm147 [ppm]', 'U238_matrix [ppm]', 'Th232_matrix [ppm]', 'Sm147_matrix [ppm]'].map(zeroIfMissing);
      if (concentrations.some((x) => x < 0) || !(concentrations[0] + concentrations[1] > 0)) throw new Error(`${name}: concentrations cannot be negative, and U or Th must be present.`);
      return { halfwidth: [halfwidth], concentrations };
    };
    if ((mineral === 'zircon' || mineral === 'apatite') && !Number.isNaN(he)) {
      checkAge(he, heSigma);
      add(mineral === 'zircon' ? ZIRCON_HE : APATITE_HE, he, heSigma, { ...none, ...grain() });
    }
    // the geometry of a grain of another mineral: a sphere, or a slab (planar)
    const geometry = text('geometry').toLowerCase(), planar = geometry === 'slab' || geometry === 'planar';
    const checkGeometry = () => { if (!planar && geometry !== '' && geometry !== 'spherical') throw new Error(`${name}: the geometry has to be spherical or slab (planar), and not "${text('geometry')}".`); };
    // the diffusion kinetics that are given for the He or Ar of another mineral: D0 [cm^2/s] and Ea [kJ/mol], and the log sigma of each, if it is known
    const diffusion = (what) => {
      const D0 = number('D0 [cm^2/s]'), Ea = number('Ea [kJ/mol]'), D0LogSigma = number('D0_logsigma'), EaLogSigma = number('Ea_logsigma');
      if (!(D0 > 0 && Ea > 0)) throw new Error(`${name}: the ${what} of ${mineral ? `a ${mineral}` : 'a mineral'} needs its diffusion kinetics: D0 [cm^2/s] and Ea [kJ/mol], both positive.`);
      if (D0LogSigma < 0 || EaLogSigma < 0) throw new Error(`${name}: the log sigmas of D0 and Ea cannot be negative.`);
      return [D0, Ea, D0LogSigma, EaLogSigma];
    };
    // He of any other mineral, in a sphere or a slab
    if (mineral !== 'zircon' && mineral !== 'apatite' && !Number.isNaN(he)) {
      checkAge(he, heSigma); checkGeometry();
      add(planar ? PLANAR_HE : SPHERICAL_HE, he, heSigma, { ...none, ...grain(), kinetics: [...diffusion('He'), STOPPING_POWER[mineral] ?? NaN] });
    }
    // Ar of any mineral, in a sphere or a slab: with its K40 and that of the matrix (16.34 ppm, as Thermochron has, and none) where the U238 and its matrix go
    const ar = number('raw Ar age [Ma]'), arSigma = number('raw Ar age sigma [Ma]');
    if (!Number.isNaN(ar)) {
      checkAge(ar, arSigma); checkGeometry();
      const halfwidth = number('halfwidth [um]');
      if (!(halfwidth >= 5 && halfwidth <= 1000)) throw new Error(`${name}: the halfwidth has to be between 5 and 1000 um.`);
      const K40 = number('K40 [ppm]'), K40Matrix = number('K40_matrix [ppm]');
      if (K40 < 0 || K40Matrix < 0) throw new Error(`${name}: the K40 cannot be negative.`);
      add(planar ? PLANAR_AR : SPHERICAL_AR, ar, arSigma, { halfwidth: [halfwidth], concentrations: [Number.isNaN(K40) ? 16.34 : K40, 0, 0, Number.isNaN(K40Matrix) ? 0 : K40Matrix, 0, 0], kinetics: [...diffusion('Ar'), NaN] });
    }

    const ft = number('FT age [Ma]'), ftSigma = number('FT age sigma [Ma]'), length = number('track length [um]');
    if (mineral === 'apatite' && (!Number.isNaN(ft) || !Number.isNaN(length))) {
      const [dpar, F, Cl, OH, rmr0] = kinetics;
      if ([dpar, Cl, rmr0].every(Number.isNaN)) throw new Error(`${name}: apatite fission track data need dpar, Cl or rmr0.`);
      if (dpar <= 0 || F < 0 || Cl < 0 || OH < 0) throw new Error(`${name}: dpar has to be positive, and F, Cl and OH cannot be negative.`);
      if (!Number.isNaN(ft)) {
        checkAge(ft, ftSigma);
        add(APATITE_FT, ft, ftSigma, { ...none, kinetics });
      }
      if (!Number.isNaN(length)) {
        if (!(length > 0 && length < 25)) throw new Error(`${name}: a track length has to be between 0 and 25 um.`);
        const angle = number('track angle [degrees]');
        const oriented = !Number.isNaN(angle) && text('track oriented') !== '0';
        if (oriented && !(angle >= 0 && angle <= 90)) throw new Error(`${name}: the angle of a track has to be between 0 and 90 degrees.`);
        add(oriented ? ORIENTED_TRACK_LENGTH : TRACK_LENGTH, length, oriented ? angle : 0, { ...none, kinetics });
      }
    }
    // zircons and monazites: fission track ages and track lengths (with the length that the tracks start with, if it is given: otherwise Thermochron's for the mineral)
    if ((mineral === 'zircon' || mineral === 'monazite') && (!Number.isNaN(ft) || !Number.isNaN(length))) {
      const zircon = mineral === 'zircon';
      if (!Number.isNaN(ft)) {
        checkAge(ft, ftSigma);
        add(zircon ? ZIRCON_FT : MONAZITE_FT, ft, ftSigma, none);
      }
      if (!Number.isNaN(length)) {
        if (!(length > 0 && length < 25)) throw new Error(`${name}: a track length has to be between 0 and 25 um.`);
        const l0 = number('l0 [um]'), l0Sigma = number('l0 sigma [um]');
        if (!Number.isNaN(l0) && !(l0 > 0 && l0 < 25)) throw new Error(`${name}: the length that the tracks start with has to be between 0 and 25 um.`);
        if (!Number.isNaN(l0Sigma) && !(l0Sigma >= 0)) throw new Error(`${name}: the sigma of the length that the tracks start with cannot be negative.`);
        add(zircon ? ZIRCON_TRACK_LENGTH : MONAZITE_TRACK_LENGTH, length, 0, { ...none, kinetics: [l0, l0Sigma, NaN, NaN, NaN] });
      }
    }
    if (used.length === before) skipped.push(name);
  });
  if (!used.length) throw new Error('There is nothing to invert: no He age, no Ar age, and no fission track age or length of an apatite, a zircon or a monazite.');
  return { used, skipped };
}

function integer(id, lo) {
  const n = Number($(id).value);
  if (!Number.isInteger(n) || n < lo) throw new Error(`${$(id).parentElement.textContent.trim()} has to be a whole number of at least ${lo}.`);
  return n;
}

// the viridis colors, between those at equal steps
const STOPS = [[68, 1, 84], [71, 44, 122], [59, 81, 139], [44, 113, 142], [33, 144, 141], [39, 173, 129], [92, 200, 99], [170, 220, 50], [253, 231, 37]];
const COLORS = Array.from({ length: 256 }, (_, i) => {
  const x = i / 255 * (STOPS.length - 1), k = Math.min(Math.floor(x), STOPS.length - 2), f = x - k;
  return STOPS[k].map((c, j) => c + f * (STOPS[k + 1][j] - c));
});

const MARGIN = { left: 64, right: 28, top: 10, bottom: 44 }; // (the right one leaves room for the last mark of an axis, `50000` of the steps)
function axes(ctx, canvas, xlabel, ylabel, xticks, yticks) {
  const w = canvas.width - MARGIN.left - MARGIN.right, h = canvas.height - MARGIN.top - MARGIN.bottom;
  ctx.strokeStyle = ctx.fillStyle = '#222'; ctx.font = '13px system-ui, sans-serif'; ctx.lineWidth = 1;
  ctx.strokeRect(MARGIN.left, MARGIN.top, w, h);
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const [f, label] of xticks) { ctx.fillRect(MARGIN.left + f * w, MARGIN.top + h, 1, 5); ctx.fillText(label, MARGIN.left + f * w, MARGIN.top + h + 7); }
  ctx.fillText(xlabel, MARGIN.left + w / 2, MARGIN.top + h + 25);
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (const [f, label] of yticks) { ctx.fillRect(MARGIN.left - 5, MARGIN.top + f * h, 5, 1); ctx.fillText(label, MARGIN.left - 8, MARGIN.top + f * h); }
  ctx.save(); ctx.translate(14, MARGIN.top + h / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.fillText(ylabel, 0, 0); ctx.restore();
}

// the color bar of the plot of the paths, which is beside it: the number of paths through a point, from none to the most that the colors go to
function drawColorbar() {
  const canvas = $('colorbar'), ctx = canvas.getContext('2d'), h = canvas.height - MARGIN.top - MARGIN.bottom;
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  const gradient = ctx.createLinearGradient(0, MARGIN.top + h, 0, MARGIN.top);
  COLORS.forEach((c, i) => gradient.addColorStop(i / 255, `rgb(${c.map(Math.round)})`));
  ctx.fillStyle = gradient; ctx.fillRect(8, MARGIN.top, 20, h);
  ctx.strokeStyle = ctx.fillStyle = '#222'; ctx.lineWidth = 1; ctx.font = '13px system-ui, sans-serif';
  ctx.strokeRect(8, MARGIN.top, 20, h);
  ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
  for (let f = 0; f <= 1.0001; f += 0.25) { const y = MARGIN.top + (1 - f) * h; ctx.fillRect(28, y, 5, 1); ctx.fillText(f === 0 || f === 1 ? String(f) : f.toFixed(2), 36, y); }
  ctx.save(); ctx.translate(82, MARGIN.top + h / 2); ctx.rotate(Math.PI / 2); ctx.textAlign = 'center'; ctx.fillText('Relative path density', 0, 0); ctx.restore();
}

// the number of paths through each point, as colors: the oldest at the left and the hottest at the bottom
function drawPaths({ image, tmax, Tmin, Tmax }) {
  const canvas = $('paths'), ctx = canvas.getContext('2d'), nT = 200, nt = 300;
  // (the color scale ends at the 99.5th percentile, as that of Thermochron does)
  const sorted = Float64Array.from(image).sort(), top = sorted[Math.floor(0.995 * (sorted.length - 1))] || sorted[sorted.length - 1] || 1;
  const pixels = new ImageData(nt, nT);
  for (let col = 0; col < nt; col++) for (let row = 0; row < nT; row++) {
    const color = COLORS[Math.min(255, Math.round(255 * image[row + nT * col] / top))];
    pixels.data.set([...color, 255], 4 * (row * nt + (nt - 1 - col)));
  }
  const small = new OffscreenCanvas(nt, nT);
  small.getContext('2d').putImageData(pixels, 0, 0);
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  ctx.imageSmoothingEnabled = false;
  const w = canvas.width - MARGIN.left - MARGIN.right, h = canvas.height - MARGIN.top - MARGIN.bottom;
  ctx.drawImage(small, MARGIN.left, MARGIN.top, w, h);
  pathAxes({ tmax, Tmin, Tmax });
  drawColorbar();
  current = { image, tmax, Tmin, Tmax };
  if ($('summary').checked) drawSummary(current);
}

// the median and the 95% interval of the temperature at each age, from the number of paths through each point of the image (the
// temperature below which 2.5%, 50% and 97.5% of what crosses the age is, between the points of the image): the ages, and the three temperatures at each
function summaryPaths({ image, tmax, Tmin, Tmax }) {
  const nT = 200, nt = 300, fractions = [0.025, 0.5, 0.975];
  const out = { age: [], T: fractions.map(() => []) };
  for (let col = 0; col < nt; col++) {
    let total = 0;
    for (let row = 0; row < nT; row++) total += image[row + nT * col];
    if (!(total > 0)) continue;
    const found = [];
    let cumulative = 0;
    for (let row = 0; row < nT && found.length < fractions.length; row++) {
      const count = image[row + nT * col];
      while (found.length < fractions.length && cumulative + count >= fractions[found.length] * total)
        found.push(Tmin + (row + (count > 0 ? (fractions[found.length] * total - cumulative) / count : 0)) / nT * (Tmax - Tmin));
      cumulative += count;
    }
    while (found.length < fractions.length) found.push(Tmax); // (the last of them, where rounding left it a little short of the total)
    out.age.push((col + 0.5) / nt * tmax);
    found.forEach((T, k) => out.T[k].push(T));
  }
  return out;
}

// drawn over the image (the lower and upper limits dashed)
function drawSummary(shown) {
  const { tmax, Tmin, Tmax } = shown, summary = summaryPaths(shown);
  const canvas = $('paths'), ctx = canvas.getContext('2d');
  const w = canvas.width - MARGIN.left - MARGIN.right, h = canvas.height - MARGIN.top - MARGIN.bottom;
  ctx.save();
  summary.T.forEach((temperatures, k) => {
    ctx.beginPath();
    temperatures.forEach((T, i) => {
      const x = MARGIN.left + (1 - summary.age[i] / tmax) * w, y = MARGIN.top + (T - Tmin) / (Tmax - Tmin) * h;
      i ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
    });
    ctx.strokeStyle = 'rgba(255,255,255,0.95)'; ctx.lineWidth = k === 1 ? 2.5 : 1.5; ctx.setLineDash(k === 1 ? [] : [6, 4]);
    ctx.stroke();
  });
  ctx.restore();
}

// a step between marks of an axis that makes at most eight of them
const markStep = (span) => [1, 2, 5].flatMap((m) => [m, 10 * m, 100 * m, 1000 * m]).sort((a, b) => a - b).find((s) => span / s <= 8) ?? 5000;

function pathAxes(ranges) {
  shown = ranges;
  const { tmax, Tmin, Tmax } = ranges, canvas = $('paths'), ctx = canvas.getContext('2d');
  const tstep = markStep(tmax), Tstep = markStep(Tmax - Tmin);
  const xticks = []; for (let t = 0; t <= tmax; t += tstep) xticks.push([1 - t / tmax, String(t)]);
  const yticks = []; for (let T = Math.ceil(Tmin / Tstep) * Tstep; T <= Tmax; T += Tstep) yticks.push([(T - Tmin) / (Tmax - Tmin), String(T)]);
  axes(ctx, canvas, 'Time [Ma]', 'Temperature [°C]', xticks, yticks);
  drawBoxes();
}

// from age and temperature to the pixels of the plot, and back (inside its ranges)
function toPixels(age, T) {
  const { tmax, Tmin, Tmax } = shown, canvas = $('overlay');
  const w = canvas.width - MARGIN.left - MARGIN.right, h = canvas.height - MARGIN.top - MARGIN.bottom;
  return [MARGIN.left + (1 - age / tmax) * w, MARGIN.top + (T - Tmin) / (Tmax - Tmin) * h];
}
function fromPointer(event) {
  const { tmax, Tmin, Tmax } = shown, canvas = $('overlay'), r = canvas.getBoundingClientRect();
  const x = (event.clientX - r.left) * canvas.width / r.width, y = (event.clientY - r.top) * canvas.height / r.height;
  const w = canvas.width - MARGIN.left - MARGIN.right, h = canvas.height - MARGIN.top - MARGIN.bottom;
  const fx = Math.min(1, Math.max(0, (x - MARGIN.left) / w)), fy = Math.min(1, Math.max(0, (y - MARGIN.top) / h));
  return [Math.round(tmax * (1 - fx)), Math.round(Tmin + fy * (Tmax - Tmin))];
}

function drawBoxes() {
  const canvas = $('overlay'), ctx = canvas.getContext('2d');
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  if (!shown) return;
  ctx.strokeStyle = '#e0201c'; ctx.lineWidth = 2; ctx.fillStyle = '#e0201c'; ctx.font = '13px system-ui, sans-serif';
  const dragged = drag ? [[...[drag[0][0], drag[1][0]].sort((a, b) => a - b), ...[drag[0][1], drag[1][1]].sort((a, b) => a - b)]] : [];
  [...boxes, ...dragged].forEach(([t0, t1, T0, T1], i) => {
    if (![t0, t1, T0, T1].every(Number.isFinite)) return;
    const [x0, y0] = toPixels(t1, T0), [x1, y1] = toPixels(t0, T1);
    ctx.strokeRect(x0, y0, x1 - x0, y1 - y0);
    ctx.fillText(String(i + 1), x0 + 4, y0 + 14);
  });
}

// (the results of a run are for the boxes that it began with, so they are not changed until the page is reset)
function lockBoxes(locked) {
  busy = locked; drag = undefined;
  $('add').disabled = locked; $('overlay').style.cursor = locked ? 'default' : '';
  listBoxes();
}
function listBoxes() {
  const table = $('boxes');
  table.replaceChildren();
  if (boxes.length) {
    const head = table.insertRow();
    for (const c of ['Box', 'Youngest (Ma)', 'Oldest (Ma)', 'Lowest (°C)', 'Highest (°C)', '']) { const th = document.createElement('th'); th.textContent = c; head.append(th); }
  }
  boxes.forEach((box, i) => {
    const row = table.insertRow();
    row.insertCell().textContent = i + 1;
    box.forEach((value, j) => {
      const input = document.createElement('input');
      input.type = 'number'; input.value = value; input.disabled = busy; input.setAttribute('aria-label', `box ${i + 1}, limit ${j + 1}`);
      input.addEventListener('input', () => { box[j] = input.value === '' ? NaN : Number(input.value); drawBoxes(); });
      row.insertCell().append(input);
    });
    const remove = document.createElement('button');
    remove.type = 'button'; remove.textContent = 'Remove'; remove.disabled = busy;
    remove.addEventListener('click', () => { boxes.splice(i, 1); listBoxes(); });
    row.insertCell().append(remove);
  });
  drawBoxes();
}

// the temperatures of the present and of the start, and the range of the plot that they make
function boundaries() {
  const [nowLo, nowHi, startLo, startHi] = ['nowLo', 'nowHi', 'startLo', 'startHi'].map((id) => $(id).value === '' ? NaN : Number($(id).value));
  if (![nowLo, nowHi, startLo, startHi].every(Number.isFinite)) throw new Error('Each boundary temperature has to be a number.');
  if (!(nowLo <= nowHi && startLo <= startHi && nowHi < startLo)) throw new Error('Each boundary needs its lower temperature first, and the present has to be colder than the start.');
  return { now: [nowLo, nowHi], start: [startLo, startHi] };
}

// an empty plot for the data and boundaries as they are now, to draw boxes on before a run
function preview() {
  try {
    const { used } = parse($('data').value), { now, start } = boundaries();
    const canvas = $('paths');
    canvas.getContext('2d').clearRect(0, 0, canvas.width, canvas.height);
    $('title').textContent = 't-T paths';
    const bar = $('colorbar'); bar.getContext('2d').clearRect(0, 0, bar.width, bar.height);
    pathAxes({ tmax: Math.max(...used.map((g) => g.values[1])), Tmin: now[0], Tmax: start[1] });
  } catch (e) {
    $('status').textContent = e.message;
  }
}

function checkBoxes(tmax, Tmin, Tmax) {
  boxes.forEach(([t0, t1, T0, T1], i) => {
    if (![t0, t1, T0, T1].every(Number.isFinite)) throw new Error(`Box ${i + 1} is missing a limit.`);
    if (!(t0 < t1 && T0 < T1)) throw new Error(`Box ${i + 1}: the first limit of its ages and of its temperatures has to be the smaller.`);
    if (t0 < 0 || t1 > tmax || T0 < Tmin || T1 > Tmax) throw new Error(`Box ${i + 1} has to be within ages 0 to ${tmax} Ma and temperatures ${Tmin} to ${Tmax} °C.`);
  });
}


function drawLikelihood(ll, n, nsteps) {
  const canvas = $('ll'), ctx = canvas.getContext('2d');
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  const finite = Array.from(ll).filter(Number.isFinite);
  if (!finite.length) return;
  const lo = Math.min(...finite), hi = Math.max(...finite), span = hi - lo || 1;
  const w = canvas.width - MARGIN.left - MARGIN.right, h = canvas.height - MARGIN.top - MARGIN.bottom;
  ctx.strokeStyle = '#1f77b4'; ctx.lineWidth = 1.5; ctx.beginPath();
  ll.forEach((v, i) => { const x = MARGIN.left + w * (n / nsteps) * i / Math.max(1, ll.length - 1), y = MARGIN.top + h * (hi - v) / span; i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
  ctx.stroke();
  axes(ctx, canvas, 'Step number', 'Log likelihood', [[0, '0'], [1, String(nsteps)]], [[0, hi.toPrecision(3)], [1, lo.toPrecision(3)]]);
}


// --- how the model ages compare with the observed ones

const ticksOf = (lo, hi) => { const step = markStep(hi - lo), out = []; for (let t = Math.ceil(lo / step) * step; t <= hi + step * 1e-9; t += step) out.push(t); return out; };

// the axes of a scatter plot (the white background, the marks), and the functions from its values to pixels
function scatterFrame(canvas, [x0, x1], [y0, y1], xlabel, ylabel) {
  const ctx = canvas.getContext('2d');
  ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, canvas.width, canvas.height);
  const w = canvas.width - MARGIN.left - MARGIN.right, h = canvas.height - MARGIN.top - MARGIN.bottom;
  axes(ctx, canvas, xlabel, ylabel, ticksOf(x0, x1).map((t) => [(t - x0) / (x1 - x0), String(+t.toPrecision(6))]), ticksOf(y0, y1).map((t) => [1 - (t - y0) / (y1 - y0), String(+t.toPrecision(6))]));
  return { ctx, X: (x) => MARGIN.left + (x - x0) / (x1 - x0) * w, Y: (y) => MARGIN.top + (1 - (y - y0) / (y1 - y0)) * h };
}

// a point with a bar in each direction, as long as the 2σ (filled, or open)
function pointWithBars(ctx, x, y, hx, hy, color, filled) {
  ctx.strokeStyle = color; ctx.lineWidth = 1.2;
  ctx.beginPath(); ctx.moveTo(x - hx, y); ctx.lineTo(x + hx, y); ctx.moveTo(x, y - hy); ctx.lineTo(x, y + hy); ctx.stroke();
  ctx.beginPath(); ctx.arc(x, y, 4, 0, 2 * Math.PI);
  ctx.fillStyle = filled ? color : '#fff'; ctx.fill(); ctx.lineWidth = 1.6; ctx.stroke();
}

function clearFit() {
  for (const id of ['fitAges', 'fitEU']) { const c = $(id); c.getContext('2d').clearRect(0, 0, c.width, c.height); }
}

// the ages that were given (He and fission track ages), of the observed and the model values that the calculation sends
function drawFit({ observed, mean, sigma }) {
  clearFit();
  const ages = measurements.map((m, i) => ({ m, obs: observed[i], sObs: m.second, model: mean[i], sModel: sigma[i] })).filter((p) => AGES.has(p.m.kind));
  if (!ages.length) return;
  // the observed against the model
  const top = 1.05 * Math.max(...ages.map((p) => Math.max(p.obs + 2 * p.sObs, p.model + 2 * p.sModel)));
  const a = scatterFrame($('fitAges'), [0, top], [0, top], 'Observed age [Ma]', 'Model age [Ma]');
  a.ctx.save(); a.ctx.setLineDash([5, 4]); a.ctx.strokeStyle = '#777'; a.ctx.beginPath(); a.ctx.moveTo(a.X(0), a.Y(0)); a.ctx.lineTo(a.X(top), a.Y(top)); a.ctx.stroke(); a.ctx.restore();
  for (const p of ages) pointWithBars(a.ctx, a.X(p.obs), a.Y(p.model), a.X(2 * p.sObs) - a.X(0), a.Y(0) - a.Y(2 * p.sModel), AGES.get(p.m.kind).color, true);
  a.ctx.font = '13px system-ui, sans-serif'; a.ctx.textAlign = 'left'; a.ctx.textBaseline = 'middle';
  [...new Set(ages.map((p) => p.m.kind))].forEach((kind, i) => { a.ctx.fillStyle = AGES.get(kind).color; a.ctx.fillRect(MARGIN.left + 10, MARGIN.top + 14 + 18 * i - 4, 8, 8); a.ctx.fillStyle = '#222'; a.ctx.fillText(AGES.get(kind).name, MARGIN.left + 24, MARGIN.top + 14 + 18 * i); });
  // the He ages against the eU: what the observed ages and the model ages do with it (eU is U + 0.238 Th + 0.0083 Sm, as in Thermochron)
  const he = ages.filter((p) => p.m.kind <= APATITE_HE || p.m.kind === SPHERICAL_HE || p.m.kind === PLANAR_HE).map((p) => ({ ...p, eU: p.m.values[5] + 0.238 * p.m.values[6] + 0.0083 * p.m.values[7] }));
  if (!he.length) return;
  const xmax = 1.05 * Math.max(...he.map((p) => p.eU)) || 1, ymax = 1.05 * Math.max(...he.map((p) => Math.max(p.obs + 2 * p.sObs, p.model + 2 * p.sModel)));
  const b = scatterFrame($('fitEU'), [0, xmax], [0, ymax], 'eU [ppm]', 'He age [Ma]');
  for (const p of he) {
    pointWithBars(b.ctx, b.X(p.eU), b.Y(p.obs), 0, b.Y(0) - b.Y(2 * p.sObs), AGES.get(p.m.kind).color, true);
    pointWithBars(b.ctx, b.X(p.eU), b.Y(p.model), 0, b.Y(0) - b.Y(2 * p.sModel), AGES.get(p.m.kind).color, false);
  }
  b.ctx.font = '13px system-ui, sans-serif'; b.ctx.textAlign = 'left'; b.ctx.textBaseline = 'middle'; b.ctx.fillStyle = '#222';
  // (the key is at the right, where the ages of the grains of the most eU are: there are few)
  const kx = $('fitEU').width - MARGIN.right - 90;
  b.ctx.beginPath(); b.ctx.arc(kx, MARGIN.top + 14, 4, 0, 2 * Math.PI); b.ctx.fillStyle = '#555'; b.ctx.fill(); b.ctx.fillStyle = '#222'; b.ctx.fillText('observed', kx + 12, MARGIN.top + 14);
  b.ctx.beginPath(); b.ctx.arc(kx, MARGIN.top + 32, 4, 0, 2 * Math.PI); b.ctx.fillStyle = '#fff'; b.ctx.fill(); b.ctx.strokeStyle = '#555'; b.ctx.stroke(); b.ctx.fillStyle = '#222'; b.ctx.fillText('model', kx + 12, MARGIN.top + 32);
}

// --- the posteriors of the kinetic parameters (the page that inverts for them)

let kinetics = new Map();   // for each kinetic model that was varied (by its number): its kind, the first of the data that it is for and how many there are, and its parameters, each with its samples
const clearKinetics = () => { kinetics = new Map(); $('kinetics')?.replaceChildren(); if ($('saveKinetics')) $('saveKinetics').disabled = true; };

function addKinetic({ model, kind, first, count, name, samples }) {
  if (!kinetics.has(model)) kinetics.set(model, { kind, first, count, parameters: [] });
  kinetics.get(model).parameters.push({ name, samples });
}

// the mean, and the limits that 95% of the samples are between, of a parameter
function summarize(samples) {
  const sorted = Float64Array.from(samples).sort(), n = sorted.length, at = (f) => sorted[Math.min(n - 1, Math.max(0, Math.round(f * (n - 1))))];
  return { mean: samples.reduce((a, b) => a + b, 0) / n, lo: at(0.025), median: at(0.5), hi: at(0.975) };
}

// a histogram of the samples of a parameter, with the mean (dashed) and the 95% interval (shaded)
function drawParameter(canvas, samples) {
  const g = canvas.getContext('2d'), W = canvas.width, H = canvas.height, { mean, lo, hi } = summarize(samples);
  g.fillStyle = '#fff'; g.fillRect(0, 0, W, H);
  const left = 12, right = 12, top = 8, bottom = 30;
  let x0 = Math.min(...samples), x1 = Math.max(...samples);
  if (!(x1 > x0)) { x0 -= 1; x1 += 1; }
  const nbins = 20, bins = new Array(nbins).fill(0);
  for (const v of samples) bins[Math.min(nbins - 1, Math.floor((v - x0) / (x1 - x0) * nbins))]++;
  const peak = Math.max(...bins), w = W - left - right, h = H - top - bottom;
  const X = (x) => left + (x - x0) / (x1 - x0) * w;
  g.fillStyle = 'rgba(0,0,0,0.08)'; g.fillRect(X(lo), top, X(hi) - X(lo), h);
  g.fillStyle = 'rgba(31,119,180,0.75)';
  bins.forEach((c, i) => g.fillRect(left + i * w / nbins, top + h - c / peak * h, w / nbins - 1, c / peak * h));
  g.strokeStyle = '#222'; g.lineWidth = 1; g.strokeRect(left, top, w, h);
  g.setLineDash([4, 3]); g.beginPath(); g.moveTo(X(mean), top); g.lineTo(X(mean), top + h); g.stroke(); g.setLineDash([]);
  g.fillStyle = '#222'; g.font = '12px system-ui, sans-serif'; g.textBaseline = 'top'; g.textAlign = 'left';
  const digits = (x1 - x0) >= 100 ? 0 : (x1 - x0) >= 10 ? 1 : (x1 - x0) >= 1 ? 2 : 3;
  g.fillText(x0.toFixed(digits), left, top + h + 4); g.textAlign = 'right'; g.fillText(x1.toFixed(digits), left + w, top + h + 4);
  g.textAlign = 'center'; g.fillText(`${mean.toFixed(digits)} (${lo.toFixed(digits)} to ${hi.toFixed(digits)})`, left + w / 2, top + h + 16);
}

function drawKinetics() {
  const container = $('kinetics');
  if (!container) return;
  container.replaceChildren();
  if (!kinetics.size) { container.textContent = 'No kinetic model of these data was varied.'; return; }
  for (const [, model] of [...kinetics].sort((a, b) => a[0] - b[0])) {
    const first = measurements[model.first - 1]?.name ?? '?';
    const heading = document.createElement('h3');
    heading.textContent = `${model.kind}: ${model.count === 1 ? first : `${model.count} data, from ${first}`}`;
    const grid = document.createElement('div'); grid.className = 'grid';
    for (const { name, samples } of model.parameters) {
      const cell = document.createElement('figure'), canvas = document.createElement('canvas');
      canvas.width = 280; canvas.height = 150;
      const caption = document.createElement('figcaption'); caption.textContent = name;
      cell.append(canvas, caption); grid.append(cell);
      drawParameter(canvas, samples);
    }
    container.append(heading, grid);
  }
  $('saveKinetics').disabled = false;
}

// the mean and the limits of 95% of each of the parameters, as a table
function saveKinetics() {
  const lines = ['kinetic model,data,first datum,parameter,mean,2.5%,median,97.5%'];
  for (const [, model] of [...kinetics].sort((a, b) => a[0] - b[0]))
    for (const { name, samples } of model.parameters) {
      const { mean, lo, median, hi } = summarize(samples);
      lines.push([`"${model.kind}"`, model.count, `"${measurements[model.first - 1]?.name ?? ''}"`, `"${name}"`, mean, lo, median, hi].join(','));
    }
  save('kinetics.csv', new Blob([lines.join('\n') + '\n'], { type: 'text/csv' }));
}

// an age and its sigma, with a decimal place or two where it is young
const plusMinus = (age, sigma) => { const d = age >= 100 ? 0 : age >= 10 ? 1 : 2; return `${age.toFixed(d)} ± ${sigma.toFixed(d)}`; };

// one row for each age, and one for the track lengths of each sample
function table({ observed, mean, sigma }) {
  const rows = [], lengths = new Map();
  measurements.forEach((m, i) => {
    if (AGES.has(m.kind)) {
      rows.push([m.name, AGES.get(m.kind).measurement, plusMinus(m.value, m.second), plusMinus(mean[i], sigma[i])]);
    } else {
      const key = `${m.name}\n${m.kind}`;
      if (!lengths.has(key)) lengths.set(key, { name: m.name, kind: m.kind, n: 0, observed: 0, model: 0 });
      const s = lengths.get(key);
      s.n += 1; s.observed += observed[i]; s.model += mean[i];
    }
  });
  for (const s of lengths.values())
    rows.push([s.name, `mean of ${s.n} ${LENGTHS.get(s.kind)} (um)`, (s.observed / s.n).toFixed(2), (s.model / s.n).toFixed(2)]);
  results = [['Sample', 'Measurement', 'Observed', 'Model'], ...rows];
  $('saveValues').disabled = false;
  const t = document.createElement('table');
  [['Sample', 'Measurement', 'Observed', 'Model'], ...rows].forEach((cells, k) => {
    const tr = t.insertRow();
    for (const c of cells) { const cell = document.createElement(k ? 'td' : 'th'); cell.textContent = c; tr.append(cell); }
  });
  $('ages').replaceChildren(t);
}

// offer a file to save
function save(name, blob) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

// the paths with the constraint boxes over them, on white
function savePlot() {
  const canvas = new OffscreenCanvas($('paths').width, $('paths').height), ctx = canvas.getContext('2d');
  ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, canvas.width, canvas.height);
  ctx.drawImage($('paths'), 0, 0); ctx.drawImage($('overlay'), 0, 0);
  canvas.convertToBlob().then((blob) => save('tT-paths.png', blob));
}

// ---- The figure of a finished inversion, as the one of `examples/tTinversion.jl`: the density of the paths (in viridis, up to the 98.5th percentile of the image), with the constraint boxes and a color bar.
// Its axes, boxes and text are vector graphics (an SVG, which opens in a vector editor and can be saved from there as a PDF), and the paths are an image of 1800 by 1200 points
// (the whole of viridis, 256 colors, as that of `StatGeochemBase` that Thermochron uses; the plot above, which is redrawn as the inversion goes, has the nine colors of `STOPS`)
const VIRIDIS = Array.from({ length: 256 }, (_, i) => [0, 2, 4].map((k) => parseInt('44015444025645045745055946075a46085c460a5d460b5e470d60470e6147106347116447136548146748166848176948186a481a6c481b6d481c6e481d6f481f70482071482173482374482475482576482677482878482979472a7a472c7a472d7b472e7c472f7d46307e46327e46337f463480453581453781453882443983443a83443b84433d84433e85423f854240864241864142874144874045884046883f47883f48893e49893e4a893e4c8a3d4d8a3d4e8a3c4f8a3c508b3b518b3b528b3a538b3a548c39558c39568c38588c38598c375a8c375b8d365c8d365d8d355e8d355f8d34608d34618d33628d33638d32648e32658e31668e31678e31688e30698e306a8e2f6b8e2f6c8e2e6d8e2e6e8e2e6f8e2d708e2d718e2c718e2c728e2c738e2b748e2b758e2a768e2a778e2a788e29798e297a8e297b8e287c8e287d8e277e8e277f8e27808e26818e26828e26828e25838e25848e25858e24868e24878e23888e23898e238a8d228b8d228c8d228d8d218e8d218f8d21908d21918c20928c20928c20938c1f948c1f958b1f968b1f978b1f988b1f998a1f9a8a1e9b8a1e9c891e9d891f9e891f9f881fa0881fa1881fa1871fa28720a38620a48621a58521a68522a78522a88423a98324aa8325ab8225ac8226ad8127ad8128ae8029af7f2ab07f2cb17e2db27d2eb37c2fb47c31b57b32b67a34b67935b77937b87838b9773aba763bbb753dbc743fbc7340bd7242be7144bf7046c06f48c16e4ac16d4cc26c4ec36b50c46a52c56954c56856c66758c7655ac8645cc8635ec96260ca6063cb5f65cb5e67cc5c69cd5b6ccd5a6ece5870cf5773d05675d05477d1537ad1517cd2507fd34e81d34d84d44b86d54989d5488bd6468ed64590d74393d74195d84098d83e9bd93c9dd93ba0da39a2da37a5db36a8db34aadc32addc30b0dd2fb2dd2db5de2bb8de29bade28bddf26c0df25c2df23c5e021c8e020cae11fcde11dd0e11cd2e21bd5e21ad8e219dae319dde318dfe318e2e418e5e419e7e419eae51aece51befe51cf1e51df4e61ef6e620f8e621fbe723fde725'.slice(6 * i + k, 6 * i + k + 2), 16)));
const viridis = (f) => VIRIDIS[Math.min(255, Math.max(0, Math.round(255 * f)))]; // (0 to 1)
async function densityImage({ image, nT, nt }) {
  const sorted = Float64Array.from(image).sort(), top = sorted[Math.floor(0.985 * (sorted.length - 1))] || sorted[sorted.length - 1] || 1;
  const lookup = Array.from({ length: 1024 }, (_, i) => viridis(i / 1023));
  const pixels = new ImageData(nt, nT);
  for (let col = 0; col < nt; col++) for (let row = 0; row < nT; row++) {
    const c = lookup[Math.min(1023, Math.round(1023 * image[row + nT * col] / top))], o = 4 * (row * nt + (nt - 1 - col)); // (the oldest at the left)
    pixels.data[o] = c[0]; pixels.data[o + 1] = c[1]; pixels.data[o + 2] = c[2]; pixels.data[o + 3] = 255;
  }
  const canvas = new OffscreenCanvas(nt, nT);
  canvas.getContext('2d').putImageData(pixels, 0, 0);
  return canvas;
}
const blobToDataURL = (blob) => new Promise((resolve) => { const r = new FileReader(); r.onload = () => resolve(r.result); r.readAsDataURL(blob); });
async function figureSVG(fig) {
  const { tmax, Tmin, Tmax, boxes: constraints } = fig, M = { left: 78, top: 20, w: 720, h: 480, bar: 22, gap: 30, right: 80, bottom: 60 };
  const W = M.left + M.w + M.gap + M.bar + M.right, H = M.top + M.h + M.bottom;
  const png = await blobToDataURL(await (await densityImage(fig)).convertToBlob());
  const x = (age) => M.left + (1 - age / tmax) * M.w, y = (T) => M.top + (T - Tmin) / (Tmax - Tmin) * M.h;
  const font = 'font-family="Helvetica, Arial, sans-serif"';
  const out = [`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" ${font} font-size="15">`,
    `<defs><linearGradient id="density" x1="0" y1="1" x2="0" y2="0">${VIRIDIS.map(([r, g, b], i) => `<stop offset="${(i / 255).toFixed(4)}" stop-color="rgb(${r},${g},${b})"/>`).join('')}</linearGradient>`,
    `<clipPath id="plot"><rect x="${M.left}" y="${M.top}" width="${M.w}" height="${M.h}"/></clipPath></defs>`,
    `<rect width="${W}" height="${H}" fill="#fff"/>`,
    `<image x="${M.left}" y="${M.top}" width="${M.w}" height="${M.h}" preserveAspectRatio="none" href="${png}"/>`,
    `<g clip-path="url(#plot)" fill="none" stroke="#e0201c" stroke-width="1.5">`,
    ...constraints.map(([t0, t1, T0, T1]) => `<rect x="${x(t1).toFixed(2)}" y="${y(T0).toFixed(2)}" width="${(x(t0) - x(t1)).toFixed(2)}" height="${(y(T1) - y(T0)).toFixed(2)}"/>`), `</g>`,
    `<g stroke="#000" stroke-width="1" fill="none"><rect x="${M.left}" y="${M.top}" width="${M.w}" height="${M.h}"/>`];
  const tstep = markStep(tmax), Tstep = markStep(Tmax - Tmin), labels = [];
  for (let t = 0; t <= tmax + tstep * 1e-9; t += tstep) { out.push(`<path d="M${x(t)} ${M.top + M.h}v6"/>`); labels.push(`<text x="${x(t)}" y="${M.top + M.h + 24}" text-anchor="middle">${t}</text>`); }
  for (let T = Math.ceil(Tmin / Tstep) * Tstep; T <= Tmax + Tstep * 1e-9; T += Tstep) { out.push(`<path d="M${M.left} ${y(T)}h-6"/>`); labels.push(`<text x="${M.left - 10}" y="${y(T) + 5}" text-anchor="end">${T}</text>`); }
  const bx = M.left + M.w + M.gap;
  out.push(`</g>`, `<rect x="${bx}" y="${M.top}" width="${M.bar}" height="${M.h}" fill="url(#density)" stroke="#000"/>`, `<g stroke="#000">`);
  for (let f = 0; f <= 1.0001; f += 0.2) { const yy = M.top + (1 - f) * M.h; out.push(`<path d="M${bx + M.bar} ${yy}h6"/>`); labels.push(`<text x="${bx + M.bar + 10}" y="${yy + 5}">${f.toFixed(1)}</text>`); }
  out.push(`</g>`, ...labels,
    `<text x="${M.left + M.w / 2}" y="${H - 14}" text-anchor="middle" font-size="17">Time (Ma)</text>`,
    `<text transform="translate(20 ${M.top + M.h / 2}) rotate(-90)" text-anchor="middle" font-size="17">Temperature (°C)</text>`,
    `<text transform="translate(${W - 14} ${M.top + M.h / 2}) rotate(-90)" text-anchor="middle" font-size="17">Relative path density</text>`, `</svg>`);
  return out.join('\n');
}
const saveFigure = async () => save('tT-figure.svg', new Blob([await figureSVG(hires)], { type: 'image/svg+xml' }));
// (the same, as a bitmap of twice the size)
async function saveFigurePng() {
  const svg = await figureSVG(hires), img = new Image();
  img.src = URL.createObjectURL(new Blob([svg], { type: 'image/svg+xml' }));
  await img.decode();
  const canvas = new OffscreenCanvas(2 * img.width, 2 * img.height), ctx = canvas.getContext('2d');
  ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
  URL.revokeObjectURL(img.src);
  save('tT-figure.png', await canvas.convertToBlob());
}
$('saveFigure').addEventListener('click', saveFigure);
$('saveFigurePng').addEventListener('click', saveFigurePng);

// the median and the 95% interval of the temperature at each age, as a table
const saveSummary = () => {
  const summary = summaryPaths(current);
  const lines = ['age [Ma],temperature 2.5% [C],temperature median [C],temperature 97.5% [C]',
    ...summary.age.map((age, i) => [age.toFixed(2), ...summary.T.map((T) => T[i].toFixed(1))].join(','))];
  save('tT-summary.csv', new Blob([lines.join('\n') + '\n'], { type: 'text/csv' }));
};

const saveValues = () => save('model-values.csv', new Blob([results.map((row) => row.map((c) => `"${c.replaceAll('"', '""')}"`).join(',')).join('\n') + '\n'], { type: 'text/csv' }));

// how much longer it will take, from how long the steps so far have taken
function remaining(done) {
  if (done <= 0 || done >= 1) return '';
  const s = Math.round((performance.now() - started) / 1000 * (1 - done) / done);
  return s < 90 ? `, about ${s} s left` : s < 5400 ? `, about ${Math.round(s / 60)} min left` : `, about ${(s / 3600).toFixed(1)} h left`;
}

function finish() {
  julia?.terminate(); julia = undefined;
  $('run').disabled = false; $('stop').disabled = true;
}

async function run() {
  try {
    const { used, skipped } = parse($('data').value);
    measurements = used;
    const { now, start } = boundaries();
    const oldest = Math.max(...used.map((g) => g.values[1]));
    checkBoxes(oldest, now[0], start[1]);
    const settings = { burnin: integer('burnin', 100), nsteps: integer('nsteps', 100), resolution: integer('resolution', 30), seed: integer('seed', 0) };
    const note = skipped.length ? `\nRows with nothing that can be used: ${skipped.join(', ')}` : '';
    lockBoxes(true); $('reset').disabled = false; $('run').disabled = true; $('stop').disabled = false; $('ages').replaceChildren(); $('bar').value = 0;
    $('saveValues').disabled = true; $('savePlot').disabled = true; $('saveSummary').disabled = true; hires = undefined; $('saveFigure').disabled = $('saveFigurePng').disabled = true; clearFit(); clearKinetics(); started = performance.now();
    $('status').textContent = `Starting with ${used.length} measurements…${note}`;
    // What the library says while it runs: the functions that the Julia code of `build.jl` calls (`@jsimport`), with the arguments that it gives them
    const stageName = (stage) => ['', 'Burn-in', 'Collection', 'All of the collection'][stage];
    const handlers = {
      progress(stage, n, nsteps, ll) {
        $('bar').value = ((stage === 1 ? 0 : settings.burnin) + n) / (settings.burnin + settings.nsteps);
        $('status').textContent = `${stageName(stage)}: ${n} of ${nsteps} steps, log likelihood ${ll.toFixed(2)}${remaining($('bar').value)}${note}`;
      },
      frame(stage, n, nsteps, image, ll, tmax, Tmin, Tmax) {
        $('title').textContent = `t-T paths: ${stage === 3 ? 'collection (complete)' : `${stageName(stage).toLowerCase()} (${n} steps)`}`; // (the steps that are done)
        drawPaths({ image, tmax, Tmin, Tmax });
        $('savePlot').disabled = $('saveSummary').disabled = false; // (what is shown stays, and can be saved, if the run is stopped)
        drawLikelihood(ll, n, nsteps);
      },
      figure(image, nT, nt) { hires = { ...current, image, nT, nt, boxes: boxes.map((b) => [...b]) }; $('saveFigure').disabled = $('saveFigurePng').disabled = false; },
      modelvalues(observed, mean, sigma) { table({ observed, mean, sigma }); drawFit({ observed, mean, sigma }); },
      kinetic(model, kind, first, count, name, samples) { addKinetic({ model, kind, first, count, name, samples }); },
    };
    const { Julia } = await import(`./${document.body.dataset.library || 'build/thermochron.worker.mjs'}`);
    julia = new Julia(handlers);
    const { value: ll, seconds } = await julia.call(document.body.dataset.call || 'invert', new Float64Array(used.flatMap((g) => g.values)), used.length, new Float64Array(boxes.flat()), boxes.length,
      now[0], now[1], start[0], start[1], settings.burnin, settings.nsteps, settings.resolution, settings.seed);
    $('status').textContent = `Done in ${seconds.toFixed(1)} s. Mean log likelihood ${ll.toPrecision(6)}.${note}`;
    drawKinetics();
    window.demoDone = true;
    finish();
  } catch (e) {
    if (e.stopped) return; // (the stop button has said so)
    $('status').textContent = e.message;
    finish();
  }
}

$('run').addEventListener('click', run);
$('savePlot').addEventListener('click', savePlot);
$('saveValues').addEventListener('click', saveValues);
const INITIAL_STATUS = $('status').textContent;
// stops a run if there is one, clears what it showed, and lets the boxes be changed again
function reset() {
  finish();
  lockBoxes(false);
  hires = current = undefined;
  for (const id of ['ll']) { const c = $(id); c.getContext('2d').clearRect(0, 0, c.width, c.height); }
  clearFit(); clearKinetics(); $('ages').replaceChildren(); $('bar').value = 0;
  for (const id of ['savePlot', 'saveFigure', 'saveFigurePng', 'saveSummary', 'saveValues', 'reset']) $(id).disabled = true;
  $('status').textContent = INITIAL_STATUS;
  preview();
}
$('reset').addEventListener('click', reset);
$('stop').addEventListener('click', () => { finish(); $('status').textContent += '\nStopped.'; });
$('file').addEventListener('change', async (event) => {
  const file = event.target.files[0];
  if (file) $('data').value = await file.text();
  event.target.value = '';
  preview();
});
for (const id of ['data', 'nowLo', 'nowHi', 'startLo', 'startHi']) $(id).addEventListener('change', preview);
$('add').addEventListener('click', () => {
  const { tmax, Tmin, Tmax } = shown ?? { tmax: 100, Tmin: 0, Tmax: 100 };
  boxes.push([Math.round(0.4 * tmax), Math.round(0.6 * tmax), Math.round(Tmin + 0.1 * (Tmax - Tmin)), Math.round(Tmin + 0.3 * (Tmax - Tmin))]);
  listBoxes();
});
$('overlay').addEventListener('pointerdown', (event) => {
  if (!shown || busy) return;
  $('overlay').setPointerCapture(event.pointerId);
  const at = fromPointer(event);
  drag = [at, at];
});
$('overlay').addEventListener('pointermove', (event) => { if (drag) { drag[1] = fromPointer(event); drawBoxes(); } });
$('overlay').addEventListener('pointercancel', () => { drag = undefined; drawBoxes(); });
$('overlay').addEventListener('pointerup', (event) => {
  if (!drag) return;
  const [a, b] = [drag[0], fromPointer(event)];
  drag = undefined;
  // (a click, or a box too thin to see, is not a box)
  if (Math.abs(a[0] - b[0]) > 0.01 * shown.tmax && Math.abs(a[1] - b[1]) > 0.01 * (shown.Tmax - shown.Tmin))
    boxes.push([Math.min(a[0], b[0]), Math.max(a[0], b[0]), Math.min(a[1], b[1]), Math.max(a[1], b[1])]);
  listBoxes();
});
// A banner if this browser looks as if it can not run the library: it is compiled with 64-bit memory (memory64) and the fused multiply-add of relaxed SIMD, which a browser of a few years ago does not have.
// (the checks are small modules, as the host of the library makes: one that has a 64-bit memory, and one that fuses `x * y + z`, for which 2^-54 is what is left of `a * a - (a * a rounded)`)
function unsupported() {
  const missing = [];
  const memory64 = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0, 5, 3, 1, 4, 1]);
  const madd = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0, 1, 8, 1, 96, 3, 124, 124, 124, 1, 124, 3, 2, 1, 0, 7, 5, 1, 1, 102, 0, 0,
    10, 22, 1, 20, 0, 32, 0, 253, 20, 32, 1, 253, 20, 32, 2, 253, 20, 253, 135, 2, 253, 33, 0, 11]);
  if (typeof WebAssembly !== 'object') return ['WebAssembly'];
  if (!WebAssembly.validate(memory64)) missing.push('64-bit WebAssembly memory');
  if (!WebAssembly.validate(madd)) missing.push('relaxed SIMD');
  else {
    try {
      const a = 1 + 2 ** -27;
      if (new WebAssembly.Instance(new WebAssembly.Module(madd)).exports.f(a, a, -(1 + 2 ** -26)) !== 2 ** -54) missing.push('fused multiply-add (relaxed SIMD that does not fuse)');
    } catch (e) { missing.push('relaxed SIMD'); }
  }
  return missing;
}
const missing = unsupported();
if (missing.length) {
  const banner = document.createElement('div');
  banner.setAttribute('role', 'alert');
  banner.style.cssText = 'background:#fff3cd;border:1px solid #d4a017;color:#4a3800;padding:10px 14px;margin:0 0 12px;border-radius:4px';
  banner.textContent = `This browser may not be supported: it lacks ${missing.join(' and ')}, which the inversion needs. It may fail to load or give wrong results. A recent desktop Firefox, Chrome or Safari should work.`;
  document.body.prepend(banner);
}

async function loadExample() {
  $('data').value = await (await fetch($('example').value)).text();
  preview();
}
$('saveSummary').addEventListener('click', saveSummary);
$('saveKinetics')?.addEventListener('click', saveKinetics);
$('summary').addEventListener('change', () => { if (current) drawPaths(current); });
$('example').addEventListener('change', loadExample);
// (`?example=manitoba.csv` after the address: that example, as the list has it)
const wanted = new URLSearchParams(location.search).get('example');
if ([...$('example').options].some((o) => o.value === wanted)) $('example').value = wanted;
await loadExample();
// (`?run` after the address: runs the example, for a picture of the page with a result, and for tests)
if (new URLSearchParams(location.search).has('run')) run();
