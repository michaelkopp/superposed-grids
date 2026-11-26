import { makeOverlay, overlayTiling, drawTiles, drawGrids, fitCanvas, TYPES } from './grids.js';

// fixed generic offsets of the layers, and a direction in which the slider moves them
const BASE = [[0.137, 0.291], [0.613, 0.077], [0.371, 0.842], [0.905, 0.433]];
const TURN = { 8: 'turned by 45°', 12: 'turned by 30°', 9: 'turned by 20° and 40°', 16: 'turned by 22.5° each', 24: 'turned by 15° each' };
const DIR = [[0.31, -0.17], [-0.23, 0.29], [0.11, 0.37], [-0.36, -0.08]];

function hero() {
  const canvas = document.getElementById('hero-canvas');
  function render() {
    const W = canvas.parentElement.clientWidth, H = canvas.getBoundingClientRect().height || 600;
    const { ctx, w, h } = fitCanvas(canvas, W, H);
    const e = W >= 1100 ? 13 : W >= 700 ? 11 : 8;              // px per tile edge
    const cx = W >= 700 ? 0.62 * w : 0.5 * w, cy = 0.46 * h;      // centre of the rosette
    const box = { x0: -cx / e - 2, x1: (w - cx) / e + 2, y0: -(h - cy) / e - 2, y1: cy / e + 2 };
    // nearly the symmetric slice: tiny offsets, so the 18-fold rosette is large
    const O = makeOverlay(9, [[1e-4, 2e-4], [-1.7e-4, 0.6e-4], [0.9e-4, -1.3e-4]]);
    const { tiles, lines } = overlayTiling(O, box);
    const view = { scale: e, ox: cx, oy: cy };
    ctx.fillStyle = '#1b2a48'; ctx.fillRect(0, 0, w, h);
    drawTiles(ctx, tiles, view, '#1a2238', 0.6);
    // the three honeycombs over the left part, fading out towards the centre
    ctx.save();
    ctx.beginPath(); ctx.rect(0, 0, cx * 0.8, h); ctx.clip();
    drawGrids(ctx, lines, view, 0.9, 1.4);
    ctx.restore();
  }
  let rt = null, lastW = 0;
  window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(() => { const W = canvas.parentElement.clientWidth; if (Math.abs(W - lastW) > 40) { lastW = W; render(); } }, 250); });
  lastW = canvas.parentElement.clientWidth;
  render();
}

function overlay() {
  const canvas = document.getElementById('ov-canvas');
  const shift = document.getElementById('ov-shift'), status = document.getElementById('ov-status');
  const typeBtns = [...document.querySelectorAll('#ov-type button')], viewBtns = [...document.querySelectorAll('#ov-view button')];
  let type = 8, view = 'both';
  function render() {
    const T = TYPES[type], s = +shift.value;
    const t = [...Array(T.d)].map((_, j) => [BASE[j][0] + s * DIR[j][0], BASE[j][1] + s * DIR[j][1]]);
    const O = makeOverlay(type, t);
    const W = canvas.parentElement.clientWidth, H = W < 640 ? 380 : 520;
    const { ctx, w, h } = fitCanvas(canvas, W, H);
    const e = W < 640 ? 18 : 26;
    const box = { x0: -w / 2 / e - 2, x1: w / 2 / e + 2, y0: -h / 2 / e - 2, y1: h / 2 / e + 2 };
    const { tiles, lines } = overlayTiling(O, box);
    const v = { scale: e, ox: w / 2, oy: h / 2 };
    ctx.fillStyle = '#fbfbf7'; ctx.fillRect(0, 0, w, h);
    if (view !== 'grids') drawTiles(ctx, tiles, v, '#1a2238', 0.8, view === 'both' ? 0.55 : 1);
    if (view !== 'tiles') drawGrids(ctx, lines, v, 0.95, view === 'both' ? 1.6 : 1.8);
    // counts in the visible part
    const counts = new Map();
    for (const tl of tiles) {
      const c = tl.pts.reduce((a, p) => [a[0] + p[0] / tl.pts.length, a[1] + p[1] / tl.pts.length], [0, 0]);
      if (Math.abs(c[0]) * e > w / 2 || Math.abs(c[1]) * e > h / 2) continue;
      const k = tl.kind === 'vertex' ? (T.hex ? 'triangles' : 'squares') : (tl.angle >= 89 ? 'squares at crossings' : `${tl.angle}° rhombi`);
      counts.set(k, (counts.get(k) || 0) + 1);
    }
    const parts = [...counts].sort((a, b) => (a[0] < b[0] ? -1 : 1)).map(([k, n]) => `${n} ${k}`);
    status.innerHTML = `<strong>${T.name}</strong>, ${TURN[type]}: ${parts.join(', ')}.`;
  }
  typeBtns.forEach(b => b.addEventListener('click', () => { type = +b.dataset.v; typeBtns.forEach(x => x.setAttribute('aria-pressed', x === b ? 'true' : 'false')); render(); }));
  viewBtns.forEach(b => b.addEventListener('click', () => { view = b.dataset.v; viewBtns.forEach(x => x.setAttribute('aria-pressed', x === b ? 'true' : 'false')); render(); }));
  shift.addEventListener('input', render);
  window.addEventListener('resize', render);
  render();
}

hero();
overlay();
