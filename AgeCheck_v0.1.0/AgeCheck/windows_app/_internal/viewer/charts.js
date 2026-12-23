// 手写图表：不依赖外部库，离线可用。散点用 canvas（上万点），其余用 SVG。颜色取自 style.css 的变量，自动跟随深浅色。
(function () {
  const C = {};
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  C.css = css;
  const NS = 'http://www.w3.org/2000/svg';
  const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  C.esc = esc;
  // 提示框
  let tipEl;
  C.tip = (html, ev) => {
    if (!tipEl) { tipEl = document.createElement('div'); tipEl.className = 'tip'; document.body.appendChild(tipEl); }
    if (!html) { tipEl.style.display = 'none'; return; }
    tipEl.innerHTML = html; tipEl.style.display = 'block';
    const w = tipEl.offsetWidth, h = tipEl.offsetHeight;
    let x = ev.clientX + 14, y = ev.clientY + 14;
    if (x + w > innerWidth - 8) x = ev.clientX - w - 14;
    if (y + h > innerHeight - 8) y = ev.clientY - h - 14;
    tipEl.style.left = x + 'px'; tipEl.style.top = y + 'px';
  };
  // 好看的刻度
  C.ticks = (lo, hi, n = 5) => {
    const span = hi - lo || 1, step0 = span / n, mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const step = [1, 2, 2.5, 5, 10].map(k => k * mag).find(s => span / s <= n) || 10 * mag;
    const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
    return out;
  };
  const fmtTick = v => Math.abs(v) >= 1000 ? (v / 1000) + 'k' : (Math.round(v * 100) / 100).toString();
  function svg(w, h) {
    const s = document.createElementNS(NS, 'svg'); s.setAttribute('viewBox', `0 0 ${w} ${h}`); s.setAttribute('xmlns', NS);
    s.style.fontFamily = css('--font'); s.style.fontSize = '13px'; return s;
  }
  function el(tag, attrs, parent, text) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (text != null) e.textContent = text;
    if (parent) parent.appendChild(e); return e;
  }
  C.svgEl = el;

  // ---------- 散点（canvas） ----------
  // opt: x[], y[], cls[] (0 普通, 1 高亮), colors[], size, xlab, ylab, label(i)->html, onClick(i), diag, zero, xr, yr, lines:[{x0,y0,x1,y1,color,dash}], pointColor(i)
  C.scatter = (box, opt) => {
    box.innerHTML = ''; box.classList.add('chartbox');
    const W = box.clientWidth || 600, H = opt.height || Math.min(520, Math.max(300, W * 0.72));
    const cv = document.createElement('canvas'), dpr = window.devicePixelRatio || 1;
    cv.width = W * dpr; cv.height = H * dpr; cv.style.height = H + 'px'; box.appendChild(cv);
    const ctx = cv.getContext('2d'); ctx.scale(dpr, dpr);
    const m = { l: 52, r: 14, t: 12, b: 42 }, pw = W - m.l - m.r, ph = H - m.t - m.b;
    const n = opt.x.length, fin = i => Number.isFinite(opt.x[i]) && Number.isFinite(opt.y[i]);
    let xs = [], ys = []; for (let i = 0; i < n; i++) if (fin(i)) { xs.push(opt.x[i]); ys.push(opt.y[i]); }
    const pad = (a, b) => { const d = (b - a) * 0.05 || 1; return [a - d, b + d]; };
    const xr = opt.xr || pad(Math.min(...xs), Math.max(...xs)), yr = opt.yr || pad(Math.min(...ys), Math.max(...ys));
    const sx = v => m.l + (v - xr[0]) / (xr[1] - xr[0]) * pw, sy = v => m.t + ph - (v - yr[0]) / (yr[1] - yr[0]) * ph;
    const ink = css('--ink2'), line = css('--line'), muted = css('--muted');
    // 期刊图式样：浅网格 + 左、下坐标轴 + 向外刻度
    ctx.font = `13px ${css('--font')}`; ctx.fillStyle = ink; ctx.strokeStyle = css('--grid'); ctx.lineWidth = 1;
    const xt = C.ticks(xr[0], xr[1], 6), yt = C.ticks(yr[0], yr[1], 6);
    xt.forEach(v => { const X = Math.round(sx(v)) + .5; ctx.beginPath(); ctx.moveTo(X, m.t); ctx.lineTo(X, m.t + ph); ctx.stroke(); });
    yt.forEach(v => { const Y = Math.round(sy(v)) + .5; ctx.beginPath(); ctx.moveTo(m.l, Y); ctx.lineTo(m.l + pw, Y); ctx.stroke(); });
    ctx.strokeStyle = ink; ctx.beginPath(); ctx.moveTo(m.l - .5, m.t); ctx.lineTo(m.l - .5, m.t + ph + .5); ctx.lineTo(m.l + pw, m.t + ph + .5); ctx.stroke();
    xt.forEach(v => { const X = Math.round(sx(v)) + .5; ctx.beginPath(); ctx.moveTo(X, m.t + ph); ctx.lineTo(X, m.t + ph + 4); ctx.stroke(); ctx.textAlign = 'center'; ctx.fillText(fmtTick(v), X, m.t + ph + 16); });
    yt.forEach(v => { const Y = Math.round(sy(v)) + .5; ctx.beginPath(); ctx.moveTo(m.l - 4, Y); ctx.lineTo(m.l, Y); ctx.stroke(); ctx.textAlign = 'right'; ctx.fillText(fmtTick(v), m.l - 7, Y + 4); });
    ctx.strokeStyle = line;
    ctx.strokeStyle = css('--line2');
    if (opt.zero) { [[sx(0), m.t, sx(0), m.t + ph], [m.l, sy(0), m.l + pw, sy(0)]].forEach(([a, b, c, d]) => { if (a >= m.l && a <= m.l + pw && b >= m.t - 1) { ctx.beginPath(); ctx.moveTo(a, b); ctx.lineTo(c, d); ctx.stroke(); } }); }
    if (opt.diag) { const lo = Math.max(xr[0], yr[0]), hi = Math.min(xr[1], yr[1]); ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(sx(lo), sy(lo)); ctx.lineTo(sx(hi), sy(hi)); ctx.stroke(); ctx.setLineDash([]); }
    ctx.fillStyle = ink; ctx.textAlign = 'center'; ctx.fillText(opt.xlab || '', m.l + pw / 2, H - 6);
    ctx.save(); ctx.translate(13, m.t + ph / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(opt.ylab || '', 0, 0); ctx.restore();
    ctx.save(); ctx.beginPath(); ctx.rect(m.l, m.t, pw, ph); ctx.clip();
    const size = opt.size || (n > 5000 ? 1.6 : n > 500 ? 2.6 : 4.5);
    const order = [...Array(n).keys()].filter(fin); if (opt.cls) order.sort((a, b) => (opt.cls[a] || 0) - (opt.cls[b] || 0));
    for (const i of order) {
      const c = opt.pointColor ? opt.pointColor(i) : (opt.colors ? opt.colors[opt.cls ? opt.cls[i] || 0 : 0] : css('--blue'));
      ctx.fillStyle = c; ctx.globalAlpha = opt.cls && !opt.cls[i] ? 0.35 : 0.85;
      ctx.beginPath(); ctx.arc(sx(opt.x[i]), sy(opt.y[i]), opt.cls && opt.cls[i] ? size + 0.8 : size, 0, 7); ctx.fill();
    }
    ctx.globalAlpha = 1;
    (opt.lines || []).forEach(L => { ctx.strokeStyle = L.color; ctx.lineWidth = L.width || 2; ctx.setLineDash(L.dash ? [6, 4] : []); ctx.beginPath(); ctx.moveTo(sx(L.x0), sy(L.y0)); ctx.lineTo(sx(L.x1), sy(L.y1)); ctx.stroke(); });
    ctx.setLineDash([]); ctx.restore();
    // 悬停：网格索引找最近点
    const G = 24, grid = new Map();
    for (const i of order) { const k = Math.floor(sx(opt.x[i]) / G) + ',' + Math.floor(sy(opt.y[i]) / G); (grid.get(k) || grid.set(k, []).get(k)).push(i); }
    const near = ev => {
      const r = cv.getBoundingClientRect(), px = ev.clientX - r.left, py = ev.clientY - r.top; let best = -1, bd = 100;
      const gx = Math.floor(px / G), gy = Math.floor(py / G);
      for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) (grid.get((gx + a) + ',' + (gy + b)) || []).forEach(i => {
        const d = (sx(opt.x[i]) - px) ** 2 + (sy(opt.y[i]) - py) ** 2; if (d < bd) { bd = d; best = i; } });
      return best;
    };
    cv.addEventListener('mousemove', ev => { const i = near(ev); cv.style.cursor = i >= 0 && opt.onClick ? 'pointer' : 'default'; C.tip(i >= 0 && opt.label ? opt.label(i) : '', ev); });
    cv.addEventListener('mouseleave', () => C.tip(''));
    if (opt.onClick) cv.addEventListener('click', ev => { const i = near(ev); if (i >= 0) { C.tip(''); opt.onClick(i); } });
    return cv;
  };

  // ---------- 堆叠柱（SVG）：rows=[{label, values:[..]}] ----------
  C.stacked = (box, rows, colors, opt = {}) => {
    box.innerHTML = ''; box.classList.add('chartbox');
    const W = 560, H = opt.height || 260, m = { l: 40, r: 10, t: 10, b: 34 }, pw = W - m.l - m.r, ph = H - m.t - m.b;
    const s = svg(W, H), tot = rows.map(r => r.values.reduce((a, b) => a + b, 0)), mx = Math.max(...tot, 1);
    const pct = !!opt.percent, bw = pw / rows.length * 0.72, step = pw / rows.length;
    const yt = pct ? [0, 0.25, 0.5, 0.75, 1] : C.ticks(0, mx, 4);
    const top = pct ? 1 : yt[yt.length - 1] < mx ? mx : yt[yt.length - 1];
    yt.forEach(v => { const y = m.t + ph - v / top * ph; el('line', { x1: m.l, x2: W - m.r, y1: y, y2: y, stroke: css('--grid') }, s); el('text', { x: m.l - 6, y: y + 4, 'text-anchor': 'end', fill: css('--muted') }, s, pct ? Math.round(v * 100) + '%' : fmtTick(v)); });
    rows.forEach((r, j) => {
      let acc = 0; const x = m.l + j * step + (step - bw) / 2, T = tot[j] || 1;
      r.values.forEach((v, k) => {
        const hh = (pct ? v / T : v / top) * ph, y = m.t + ph - acc - hh; acc += hh;
        const rc = el('rect', { x, y, width: bw, height: Math.max(0, hh), fill: colors[k] }, s);
        rc.addEventListener('mousemove', ev => C.tip(`<b>${esc(r.label)}</b><br>${esc((opt.names || [])[k] || k)}: ${v} (${Math.round(v / T * 100)}%)`, ev));
        rc.addEventListener('mouseleave', () => C.tip(''));
      });
      el('text', { x: x + bw / 2, y: H - m.b + 16, 'text-anchor': 'middle', fill: css('--ink2') }, s, r.label);
    });
    if (opt.xlab) el('text', { x: m.l + pw / 2, y: H - 3, 'text-anchor': 'middle', fill: css('--muted') }, s, opt.xlab);
    box.appendChild(s); return s;
  };

  // ---------- 森林图：rows=[{label, sub, est, lo, hi, color, bold}] ----------
  C.forest = (box, rows, opt = {}) => {
    box.innerHTML = ''; box.classList.add('chartbox');
    const lw = opt.labelWidth || 210, W = 640, rh = 24, m = { t: 8, b: 34 }, H = m.t + m.b + rows.length * rh, pw = W - lw - 70;
    const s = svg(W, H); const vals = rows.flatMap(r => [r.lo, r.hi, r.est, r.ref]).filter(Number.isFinite).concat(opt.ref != null ? [opt.ref] : []);
    let lo = opt.xr ? opt.xr[0] : Math.min(...vals), hi = opt.xr ? opt.xr[1] : Math.max(...vals); const d = (hi - lo) * 0.08 || 0.1; if (!opt.xr) { lo -= d; hi += d; }
    const sx = v => lw + (v - lo) / (hi - lo) * pw;
    C.ticks(lo, hi, 5).forEach(v => { el('line', { x1: sx(v), x2: sx(v), y1: m.t, y2: H - m.b, stroke: css('--grid') }, s); el('text', { x: sx(v), y: H - m.b + 14, 'text-anchor': 'middle', fill: css('--muted') }, s, opt.pct ? Math.round(v * 100) + '%' : fmtTick(v)); });
    if (opt.ref != null) el('line', { x1: sx(opt.ref), x2: sx(opt.ref), y1: m.t, y2: H - m.b, stroke: css('--ink2'), 'stroke-dasharray': '4 3' }, s);
    if (opt.xlab) el('text', { x: lw + pw / 2, y: H - 4, 'text-anchor': 'middle', fill: css('--muted') }, s, opt.xlab);
    rows.forEach((r, i) => {
      const y = m.t + i * rh + rh / 2, g = el('g', {}, s);
      if (r.sep) el('line', { x1: 0, x2: W, y1: y - rh / 2, y2: y - rh / 2, stroke: css('--grid') }, s);
      el('text', { x: 4, y: y + 4, fill: css('--ink'), 'font-weight': r.bold ? 600 : 400 }, g, r.label.length > 30 ? r.label.slice(0, 29) + '…' : r.label);
      if (Number.isFinite(r.lo) && Number.isFinite(r.hi)) el('line', { x1: sx(r.lo), x2: sx(r.hi), y1: y, y2: y, stroke: r.color, 'stroke-width': 2 }, g);
      if (Number.isFinite(r.ref)) el('line', { x1: sx(r.ref), x2: sx(r.ref), y1: y - 9, y2: y + 9, stroke: css('--ink2'), 'stroke-width': 2 }, g);   // 每行自己的参照值（如随机基线）
      if (Number.isFinite(r.est)) el(r.square ? 'rect' : 'circle', r.square ? { x: sx(r.est) - 5, y: y - 5, width: 10, height: 10, fill: r.color } : { cx: sx(r.est), cy: y, r: 5, fill: r.color }, g);
      if (r.right) el('text', { x: W - 4, y: y + 4, 'text-anchor': 'end', fill: css('--ink2') }, g, r.right);
      const hit = el('rect', { x: 0, y: y - rh / 2, width: W, height: rh, fill: 'transparent' }, g);
      if (r.tip) { hit.addEventListener('mousemove', ev => C.tip(r.tip, ev)); hit.addEventListener('mouseleave', () => C.tip('')); }
      if (r.onClick) { hit.style.cursor = 'pointer'; hit.addEventListener('click', r.onClick); }
    });
    box.appendChild(s); return s;
  };

  // ---------- 哑铃图：rows=[{label, a, b, flip, z, onClick}]，a=灰（不校正），b=彩（校正后） ----------
  C.dumbbell = (box, rows, opt = {}) => {
    box.innerHTML = ''; box.classList.add('chartbox');
    const lw = 230, W = 700, rh = 20, m = { t: 8, b: 34 }, H = m.t + m.b + rows.length * rh, pw = W - lw - 50;
    const s = svg(W, H), vals = rows.flatMap(r => [r.a, r.b]).filter(Number.isFinite), mx = Math.max(3, ...vals.map(Math.abs)) * 1.05;
    const sx = v => lw + (v + mx) / (2 * mx) * pw;
    C.ticks(-mx, mx, 6).forEach(v => { el('line', { x1: sx(v), x2: sx(v), y1: m.t, y2: H - m.b, stroke: css('--grid') }, s); el('text', { x: sx(v), y: H - m.b + 14, 'text-anchor': 'middle', fill: css('--muted') }, s, fmtTick(v)); });
    el('line', { x1: sx(0), x2: sx(0), y1: m.t, y2: H - m.b, stroke: css('--ink2') }, s);
    if (opt.xlab) el('text', { x: lw + pw / 2, y: H - 4, 'text-anchor': 'middle', fill: css('--muted') }, s, opt.xlab);
    rows.forEach((r, i) => {
      const y = m.t + i * rh + rh / 2, g = el('g', {}, s), col = r.b > 0 ? css('--bad') : css('--blue');
      el('text', { x: 4, y: y + 4, fill: r.flip ? css('--accent') : css('--ink'), 'font-weight': r.flip ? 600 : 400 }, g, (r.flip ? '⇄ ' : '') + (r.label.length > 32 ? r.label.slice(0, 31) + '…' : r.label));
      if (Number.isFinite(r.a) && Number.isFinite(r.b)) el('line', { x1: sx(r.a), x2: sx(r.b), y1: y, y2: y, stroke: css('--line2'), 'stroke-width': 2 }, g);
      if (Number.isFinite(r.a)) el('circle', { cx: sx(r.a), cy: y, r: 4, fill: css('--muted') }, g);
      if (Number.isFinite(r.b)) el('circle', { cx: sx(r.b), cy: y, r: 5, fill: col }, g);
      if (Number.isFinite(r.z)) el('text', { x: W - 4, y: y + 4, 'text-anchor': 'end', fill: r.z > 0 ? css('--bad') : css('--blue') }, g, (r.z > 0 ? '▲' : '▼'));
      const hit = el('rect', { x: 0, y: y - rh / 2, width: W, height: rh, fill: 'transparent' }, g);
      if (r.tip) { hit.addEventListener('mousemove', ev => C.tip(r.tip, ev)); hit.addEventListener('mouseleave', () => C.tip('')); }
      if (r.onClick) { hit.style.cursor = 'pointer'; hit.addEventListener('click', r.onClick); }
    });
    box.appendChild(s); return s;
  };

  // ---------- 热图：ids[], get(i,j)->值或 null，范围 -1..1 ----------
  C.heat = (box, ids, get, opt = {}) => {
    box.innerHTML = ''; box.classList.add('chartbox');
    const n = ids.length, lw = 170, cell = Math.max(16, Math.min(34, 460 / Math.max(n, 1))), W = lw + n * cell + 10, H = lw - 40 + n * cell + 10;
    const s = svg(W, H), top = lw - 40;
    const col = v => { if (v == null) return css('--neutral-bg'); const a = Math.min(1, Math.abs(v)); const c = v > 0 ? [0, 114, 178] : [213, 94, 0]; /* 发散色：正相关蓝、负相关朱红（色盲友好） */ return `rgba(${c},${0.12 + 0.88 * a})`; };
    ids.forEach((id, i) => {
      el('text', { x: lw - 6, y: top + i * cell + cell / 2 + 4, 'text-anchor': 'end', fill: css('--ink2') }, s, id.length > 24 ? id.slice(0, 23) + '…' : id);
      el('text', { x: 0, y: 0, transform: `translate(${lw + i * cell + cell / 2 + 4},${top - 6}) rotate(-50)`, fill: css('--ink2') }, s, id.length > 18 ? id.slice(0, 17) + '…' : id);
      ids.forEach((jd, j) => {
        const v = i === j ? 1 : get(i, j); if (v === undefined) return;
        const r = el('rect', { x: lw + j * cell, y: top + i * cell, width: cell - 2, height: cell - 2, rx: 3, fill: col(v) }, s);
        if (v != null && cell >= 26) el('text', { x: lw + j * cell + cell / 2 - 1, y: top + i * cell + cell / 2 + 3, 'text-anchor': 'middle', fill: Math.abs(v) > 0.55 ? '#fff' : css('--ink'), 'font-size': '11px', 'pointer-events': 'none' }, s, v.toFixed(2));
        r.addEventListener('mousemove', ev => C.tip(`${esc(id)} × ${esc(jd)}<br>ρ = ${v == null ? '—' : v.toFixed(3)}${opt.extra ? opt.extra(i, j) : ''}`, ev));
        r.addEventListener('mouseleave', () => C.tip(''));
      });
    });
    box.appendChild(s); return s;
  };

  // ---------- 导出 ----------
  const download = (blob, name) => { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500); };
  C.download = download;
  C.exportImage = (box, name) => {
    const cv = box.querySelector('canvas'), sv = box.querySelector('svg');
    if (cv) { cv.toBlob(b => download(b, name + '.png')); return; }
    if (!sv) return;
    const clone = sv.cloneNode(true), bg = css('--panel');
    clone.insertBefore(Object.assign(document.createElementNS(NS, 'rect'), {}), clone.firstChild).setAttribute('style', `fill:${bg}`);
    const vb = sv.viewBox.baseVal; clone.firstChild.setAttribute('width', vb.width); clone.firstChild.setAttribute('height', vb.height);
    const str = new XMLSerializer().serializeToString(clone);
    download(new Blob([str], { type: 'image/svg+xml' }), name + '.svg');
    const img = new Image(), sc = 2; img.onload = () => { const c = document.createElement('canvas'); c.width = vb.width * sc; c.height = vb.height * sc; const x = c.getContext('2d'); x.drawImage(img, 0, 0, c.width, c.height); c.toBlob(b => download(b, name + '.png')); };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(str);
  };
  C.exportTSV = (rows, cols, name) => {
    const q = v => v == null ? '' : String(v).replace(/[\t\n]/g, ' ');
    download(new Blob(['﻿' + cols.join('\t') + '\n' + rows.map(r => cols.map(c => q(r[c])).join('\t')).join('\n')], { type: 'text/tab-separated-values' }), name + '.tsv');
  };
  window.Charts = C;
})();
