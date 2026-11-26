// Superposed square or hexagonal grids and their dual tilings.
// Grid j (j = 0..d-1) consists of the cells d zeta^j (C + a - t_j), a in Z[i] (square) or Z[omega] (hexagonal),
// C the Voronoi cell of the lattice at 0, zeta = exp(2 pi i / n).  A point x lies in the cell a_j of grid j when
// a_j is the lattice point nearest to zeta^-j x / d + t_j, and the vertex of the dual tiling for the cell of the
// overlay containing x is lambda = sum_j zeta^j a_j.  Every vertex of a grid gives a square or a triangle, every
// crossing of edges of two grids a rhombus (Claude and Kopp, superposed grids, Theorem 2).

export const TYPES = {
  8: { n: 8, d: 2, hex: false, name: 'two square grids' },
  12: { n: 12, d: 2, hex: true, name: 'two hexagonal grids' },
  9: { n: 9, d: 3, hex: true, name: 'three hexagonal grids' },
  16: { n: 16, d: 4, hex: false, name: 'four square grids' },
  24: { n: 24, d: 4, hex: true, name: 'four hexagonal grids' },
};

const S3 = Math.sqrt(3);
const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1]];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1]];
const cis = t => [Math.cos(t), Math.sin(t)];
const OMEGA = [-0.5, S3 / 2];

// nearest lattice point, as integer coordinates (p, q) meaning p + q i or p + q omega
function nearest(z, hex) {
  if (!hex) return [Math.round(z[0]), Math.round(z[1])];
  const q = z[1] / (S3 / 2), p = z[0] + q / 2;
  const p0 = Math.floor(p), q0 = Math.floor(q);
  let best = null, bd = Infinity;
  for (const [dp, dq] of [[0, 0], [1, 0], [0, 1], [1, 1]]) {
    const pp = p0 + dp, qq = q0 + dq, x = pp - qq / 2, y = qq * S3 / 2;
    const dd = (x - z[0]) ** 2 + (y - z[1]) ** 2;
    if (dd < bd) { bd = dd; best = [pp, qq]; }
  }
  return best;
}
const lat = (pq, hex) => hex ? [pq[0] - pq[1] / 2, pq[1] * S3 / 2] : [pq[0], pq[1]];

export function makeOverlay(type, t) {
  const T = TYPES[type], { n, d, hex } = T;
  const zeta = [...Array(d)].map((_, j) => cis(2 * Math.PI * j / n));
  const zinv = zeta.map(z => [z[0], -z[1]]);
  const toZ = (x, j) => add(mul(zinv[j], [x[0] / d, x[1] / d]), t[j]);
  const toX = (z, j) => { const w = mul(zeta[j], sub(z, t[j])); return [d * w[0], d * w[1]]; };
  const cellOf = (x, j) => nearest(toZ(x, j), hex);
  // vertex of the dual tiling from the cells of all grids
  const lambda = cells => cells.reduce((s, c, j) => add(s, mul(zeta[j], lat(c, hex))), [0, 0]);
  return { ...T, zeta, toZ, toX, cellOf, lambda, t };
}

// unit steps of the lattice: neighbours across the edges of a cell
const STEPS_SQ = [[1, 0], [0, 1]];
const STEPS_HEX = [[1, 0], [1, 1], [0, 1]];          // 1, 1 + omega = e^{i pi/3}, omega

// Grid edges and vertices in the box (x-plane), and the tiles of the dual whose defining point lies in the box.
export function overlayTiling(O, box) {
  const { d, hex } = O;
  const lines = [];   // per grid: list of [x1, y1, x2, y2, a, b] with the two adjacent cells
  const verts = [];   // per grid: list of [x, cells around]
  for (let j = 0; j < d; j++) {
    const corners = [[box.x0, box.y0], [box.x1, box.y0], [box.x0, box.y1], [box.x1, box.y1]].map(x => O.toZ(x, j));
    let zr = [Infinity, -Infinity, Infinity, -Infinity];
    for (const z of corners) { zr = [Math.min(zr[0], z[0]), Math.max(zr[1], z[0]), Math.min(zr[2], z[1]), Math.max(zr[3], z[1])]; }
    const L = [], V = [];
    const qlo = Math.floor((hex ? zr[2] / (S3 / 2) : zr[2])) - 2, qhi = Math.ceil((hex ? zr[3] / (S3 / 2) : zr[3])) + 2;
    for (let q = qlo; q <= qhi; q++) {
      const plo = Math.floor(zr[0] + (hex ? q / 2 : 0)) - 2, phi = Math.ceil(zr[1] + (hex ? q / 2 : 0)) + 2;
      for (let p = plo; p <= phi; p++) {
        const a = [p, q], A = lat(a, hex);
        for (const s of hex ? STEPS_HEX : STEPS_SQ) {
          const b = [p + s[0], q + s[1]], u = sub(lat(b, hex), A);
          const m = add(A, [u[0] / 2, u[1] / 2]), h = hex ? 1 / (2 * S3) : 0.5, v = [-u[1] * h, u[0] * h];
          const P1 = O.toX(add(m, v), j), P2 = O.toX(sub(m, v), j);
          L.push([P1[0], P1[1], P2[0], P2[1], a, b]);
        }
        if (hex) {
          V.push([O.toX(add(A, [0.5, 1 / (2 * S3)]), j), [a, [p + 1, q], [p + 1, q + 1]]]);
          V.push([O.toX(add(A, [0, 1 / S3]), j), [a, [p + 1, q + 1], [p, q + 1]]]);
        } else {
          V.push([O.toX(add(A, [0.5, 0.5]), j), [a, [p + 1, q], [p + 1, q + 1], [p, q + 1]]]);
        }
      }
    }
    lines.push(L); verts.push(V);
  }
  const inBox = x => x[0] >= box.x0 && x[0] <= box.x1 && x[1] >= box.y0 && x[1] <= box.y1;
  const tiles = [];   // {pts: [[x, y], ...], kind: 'vertex' | 'rhombus', angle}
  // squares or triangles at the vertices of each grid
  for (let j = 0; j < d; j++) {
    for (const [x, around] of verts[j]) {
      if (!inBox(x)) continue;
      const cells = [...Array(d)].map((_, k) => k === j ? null : O.cellOf(x, k));
      const pts = around.map(c => { cells[j] = c; return O.lambda(cells); });
      tiles.push({ pts, kind: 'vertex', angle: hex ? 60 : 90, grids: [j] });
    }
  }
  // rhombi at crossings of edges of two grids
  for (let i = 0; i < d; i++) {
    for (let j = i + 1; j < d; j++) {
      const B = 2.0, bins = new Map();
      lines[j].forEach((e, idx) => {
        const bx0 = Math.floor(Math.min(e[0], e[2]) / B), bx1 = Math.floor(Math.max(e[0], e[2]) / B);
        const by0 = Math.floor(Math.min(e[1], e[3]) / B), by1 = Math.floor(Math.max(e[1], e[3]) / B);
        for (let bx = bx0; bx <= bx1; bx++) for (let by = by0; by <= by1; by++) {
          const k = bx * 100003 + by; (bins.get(k) || bins.set(k, []).get(k)).push(idx);
        }
      });
      for (const e of lines[i]) {
        const seen = new Set();
        const bx0 = Math.floor(Math.min(e[0], e[2]) / B), bx1 = Math.floor(Math.max(e[0], e[2]) / B);
        const by0 = Math.floor(Math.min(e[1], e[3]) / B), by1 = Math.floor(Math.max(e[1], e[3]) / B);
        for (let bx = bx0; bx <= bx1; bx++) for (let by = by0; by <= by1; by++) {
          for (const idx of bins.get(bx * 100003 + by) || []) {
            if (seen.has(idx)) continue; seen.add(idx);
            const f = lines[j][idx];
            const r = [e[2] - e[0], e[3] - e[1]], s = [f[2] - f[0], f[3] - f[1]];
            const den = r[0] * s[1] - r[1] * s[0];
            if (Math.abs(den) < 1e-12) continue;
            const qp = [f[0] - e[0], f[1] - e[1]];
            const u = (qp[0] * s[1] - qp[1] * s[0]) / den, v = (qp[0] * r[1] - qp[1] * r[0]) / den;
            if (u < 0 || u > 1 || v < 0 || v > 1) continue;
            const x = [e[0] + u * r[0], e[1] + u * r[1]];
            if (!inBox(x)) continue;
            const cells = [...Array(d)].map((_, k) => (k === i || k === j) ? null : O.cellOf(x, k));
            const pts = [];
            for (const [ci, cj] of [[e[4], f[4]], [e[5], f[4]], [e[5], f[5]], [e[4], f[5]]]) {
              cells[i] = ci; cells[j] = cj; pts.push(O.lambda(cells));
            }
            // order the corners around their centre
            const cx = pts.reduce((s, p) => s + p[0], 0) / 4, cy = pts.reduce((s, p) => s + p[1], 0) / 4;
            pts.sort((p, q) => Math.atan2(p[1] - cy, p[0] - cx) - Math.atan2(q[1] - cy, q[0] - cx));
            const a1 = sub(pts[1], pts[0]), a2 = sub(pts[3], pts[0]);
            let ang = Math.abs(Math.atan2(a1[0] * a2[1] - a1[1] * a2[0], a1[0] * a2[0] + a1[1] * a2[1])) * 180 / Math.PI;
            if (ang > 90) ang = 180 - ang;
            tiles.push({ pts, kind: 'rhombus', angle: Math.round(ang), grids: [i, j] });
          }
        }
      }
    }
  }
  return { tiles, lines };
}

export const GRID_COL = ['#c4473a', '#3f8a5a', '#3a63b5', '#9a5cb4'];
export function tileColour(t) {
  if (t.kind === 'vertex') return '#e2a43b';
  if (t.angle < 26) return '#a9cbd2';
  if (t.angle < 50) return '#6492b8';
  if (t.angle < 89) return '#2b4470';
  return '#1b2a48';
}

export function fitCanvas(canvas, cssW, cssH) {
  const dpr = Math.min(window.devicePixelRatio || 1, 2.5);
  canvas.width = Math.round(cssW * dpr); canvas.height = Math.round(cssH * dpr);
  canvas.style.width = cssW + 'px'; canvas.style.height = cssH + 'px';
  const ctx = canvas.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w: cssW, h: cssH };
}

export function drawTiles(ctx, tiles, view, stroke = '#1a2238', lw = 0.6, alpha = 1) {
  const { scale, ox, oy } = view;
  ctx.globalAlpha = alpha; ctx.lineJoin = 'round';
  for (const t of tiles) {
    ctx.beginPath();
    t.pts.forEach((p, k) => k ? ctx.lineTo(ox + p[0] * scale, oy - p[1] * scale) : ctx.moveTo(ox + p[0] * scale, oy - p[1] * scale));
    ctx.closePath(); ctx.fillStyle = tileColour(t); ctx.fill();
  }
  if (lw > 0) {
    ctx.strokeStyle = stroke; ctx.lineWidth = lw;
    for (const t of tiles) {
      ctx.beginPath();
      t.pts.forEach((p, k) => k ? ctx.lineTo(ox + p[0] * scale, oy - p[1] * scale) : ctx.moveTo(ox + p[0] * scale, oy - p[1] * scale));
      ctx.closePath(); ctx.stroke();
    }
  }
  ctx.globalAlpha = 1;
}

export function drawGrids(ctx, lines, view, alpha = 1, lw = 1.2) {
  const { scale, ox, oy } = view;
  lines.forEach((L, j) => {
    ctx.strokeStyle = GRID_COL[j % GRID_COL.length]; ctx.globalAlpha = alpha; ctx.lineWidth = lw;
    ctx.beginPath();
    for (const e of L) { ctx.moveTo(ox + e[0] * scale, oy - e[1] * scale); ctx.lineTo(ox + e[2] * scale, oy - e[3] * scale); }
    ctx.stroke();
  });
  ctx.globalAlpha = 1;
}
