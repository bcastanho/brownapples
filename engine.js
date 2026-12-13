/* fascistapples regression engine: weighted OLS with multi-way fixed effects
   (alternating projections), iid / HC1 / one-way cluster-robust SEs. */
(function (root) {
  'use strict';

  function lgamma(x) {
    const g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
      771.32342877765313, -176.61502916214059, 12.507343278686905,
      -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
    x -= 1;
    let a = c[0];
    const t = x + g + 0.5;
    for (let i = 1; i < g + 2; i++) a += c[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }

  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }

  function ibeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }

  // two-sided p-value of t with df degrees of freedom
  function pT(t, df) {
    if (!isFinite(t)) return 0;
    return ibeta(df / (df + t * t), df / 2, 0.5);
  }

  // inverse of two-sided p for critical value (bisection)
  function tCrit(df, alpha) {
    let lo = 0, hi = 60;
    for (let i = 0; i < 80; i++) {
      const mid = (lo + hi) / 2;
      if (pT(mid, df) > alpha) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  function invert(A) {
    const n = A.length, M = A.map((r, i) => r.concat(Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))));
    for (let c = 0; c < n; c++) {
      let p = c;
      for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      if (Math.abs(M[p][c]) < 1e-12) return null;
      [M[c], M[p]] = [M[p], M[c]];
      const piv = M[c][c];
      for (let j = 0; j < 2 * n; j++) M[c][j] /= piv;
      for (let r = 0; r < n; r++) {
        if (r === c) continue;
        const f = M[r][c];
        if (f !== 0) for (let j = 0; j < 2 * n; j++) M[r][j] -= f * M[c][j];
      }
    }
    return M.map(r => r.slice(n));
  }

  // integer-code a key array
  function codes(keys) {
    const m = new Map(), out = new Int32Array(keys.length);
    for (let i = 0; i < keys.length; i++) {
      let v = m.get(keys[i]);
      if (v === undefined) { v = m.size; m.set(keys[i], v); }
      out[i] = v;
    }
    return { c: out, L: m.size };
  }

  // is fe a nested in fe b (each level of b maps to exactly one level of a)?
  function nestedIn(a, b) {
    const map = new Int32Array(b.L).fill(-1);
    for (let i = 0; i < a.c.length; i++) {
      const bb = b.c[i], aa = a.c[i];
      if (map[bb] === -1) map[bb] = aa; else if (map[bb] !== aa) return false;
    }
    return true;
  }

  function components(a, b) {
    const parent = Array.from({ length: a.L + b.L }, (_, i) => i);
    const find = x => { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
    for (let i = 0; i < a.c.length; i++) {
      const x = find(a.c[i]), y = find(a.L + b.c[i]);
      if (x !== y) parent[x] = y;
    }
    const s = new Set();
    for (let i = 0; i < a.L + b.L; i++) s.add(find(i));
    return s.size;
  }

  // remove FE dimensions nested in another included one; return kept list and dof
  function prepFE(fes) {
    const kept = [];
    fes.forEach((f, i) => {
      const redundant = fes.some((g, j) => j !== i && (g.L > f.L || (g.L === f.L && j < i)) && nestedIn(f, g));
      if (!redundant) kept.push(f);
    });
    let dof = 0;
    if (kept.length === 1) dof = kept[0].L;
    else if (kept.length === 2) dof = kept[0].L + kept[1].L - components(kept[0], kept[1]);
    else if (kept.length > 2) dof = kept.reduce((s, f) => s + f.L, 0) - (kept.length - 1);
    return { kept, dof };
  }

  function demean(cols, fes, w) {
    const n = w.length;
    if (!fes.length) {
      // remove weighted intercept
      let sw = 0; for (let i = 0; i < n; i++) sw += w[i];
      return cols.map(col => {
        let m = 0; for (let i = 0; i < n; i++) m += w[i] * col[i];
        m /= sw;
        return Float64Array.from(col, v => v - m);
      });
    }
    const sws = fes.map(f => {
      const s = new Float64Array(f.L);
      for (let i = 0; i < n; i++) s[f.c[i]] += w[i];
      return s;
    });
    return cols.map(col => {
      const x = Float64Array.from(col);
      let scale = 0; for (let i = 0; i < n; i++) scale = Math.max(scale, Math.abs(x[i]));
      scale = scale || 1;
      for (let it = 0; it < 2000; it++) {
        let maxd = 0;
        fes.forEach((f, k) => {
          const s = new Float64Array(f.L);
          for (let i = 0; i < n; i++) s[f.c[i]] += w[i] * x[i];
          for (let l = 0; l < f.L; l++) { s[l] /= sws[k][l]; maxd = Math.max(maxd, Math.abs(s[l])); }
          for (let i = 0; i < n; i++) x[i] -= s[f.c[i]];
        });
        if (fes.length === 1 || maxd < 1e-10 * scale) break;
      }
      return x;
    });
  }

  /* fit({y, X:[cols], names, w, fes:[keys arrays], clusters:{name: keys}})
     returns coefficients and SEs for every SE type requested */
  // drop observations that are alone in a fixed-effect level (fixest default)
  function dropSingletons(o) {
    let keep = Array.from({ length: o.y.length }, (_, i) => i);
    for (let pass = 0; pass < 50; pass++) {
      let changed = false;
      (o.fes || []).forEach(f => {
        const cnt = new Map();
        keep.forEach(i => cnt.set(f[i], (cnt.get(f[i]) || 0) + 1));
        const nk = keep.filter(i => cnt.get(f[i]) > 1);
        if (nk.length < keep.length) { keep = nk; changed = true; }
      });
      if (!changed) break;
    }
    const removed = o.y.length - keep.length;
    if (!removed) return { o, removed: 0, keep };
    const sub = a => keep.map(i => a[i]);
    const clusters = {};
    Object.entries(o.clusters || {}).forEach(([k, v]) => { clusters[k] = sub(v); });
    return {
      o: Object.assign({}, o, { y: sub(o.y), X: o.X.map(sub), w: o.w ? Float64Array.from(sub(o.w)) : null, fes: o.fes.map(sub), clusters }),
      removed, keep
    };
  }

  function fit(o0) {
    const ds = (o0.fes && o0.fes.length) ? dropSingletons(o0) : { o: o0, removed: 0, keep: null };
    const o = ds.o;
    const n = o.y.length;
    const w = o.w || new Float64Array(n).fill(1);
    const feCodes = (o.fes || []).map(codes);
    const { kept, dof } = prepFE(feCodes);
    const all = demean([o.y].concat(o.X), kept, w);
    const yd = all[0];
    let Xd = all.slice(1), names = o.names.slice();
    const dropped = [];
    // drop columns absorbed by fixed effects
    const varOf = (v) => { let m = 0, s = 0; for (let i = 0; i < n; i++) m += v[i]; m /= n; for (let i = 0; i < n; i++) s += (v[i] - m) ** 2; return s / n; };
    const keepIdx = [];
    Xd.forEach((col, j) => {
      const v0 = varOf(o.X[j]), v1 = varOf(col);
      if (v0 === 0 || v1 < 1e-9 * v0) dropped.push(names[j]); else keepIdx.push(j);
    });
    Xd = keepIdx.map(j => Xd[j]); names = keepIdx.map(j => names[j]);
    let k = Xd.length;
    if (!k) return { error: 'All predictors are absorbed by the fixed effects.', dropped };
    const XtX = Array.from({ length: k }, () => new Array(k).fill(0)), Xty = new Array(k).fill(0);
    for (let i = 0; i < n; i++) {
      const wi = w[i];
      for (let a = 0; a < k; a++) {
        const xa = Xd[a][i] * wi;
        Xty[a] += xa * yd[i];
        for (let b = a; b < k; b++) XtX[a][b] += xa * Xd[b][i];
      }
    }
    for (let a = 0; a < k; a++) for (let b = 0; b < a; b++) XtX[a][b] = XtX[b][a];
    const Inv = invert(XtX);
    if (!Inv) return { error: 'Predictors are perfectly collinear.', dropped };
    const beta = Inv.map(r => r.reduce((s, v, j) => s + v * Xty[j], 0));
    const e = new Float64Array(n);
    let ssr = 0, sst = 0, sw = 0, ym = 0;
    for (let i = 0; i < n; i++) { sw += w[i]; ym += w[i] * yd[i]; }
    ym /= sw;
    for (let i = 0; i < n; i++) {
      let f = 0; for (let a = 0; a < k; a++) f += Xd[a][i] * beta[a];
      e[i] = yd[i] - f;
      ssr += w[i] * e[i] * e[i];
      sst += w[i] * (yd[i] - ym) ** 2;
    }
    const interceptDof = kept.length ? 0 : 1;
    const Ktot = k + dof + interceptDof;
    const dfres = n - Ktot;
    const res = { beta, names, dropped, singletons: ds.removed, keep: ds.keep, n, k, feDof: dof, dfres, r2within: 1 - ssr / sst, se: {}, df: {}, resid: e, Xd, yd };
    // iid
    const s2 = ssr / dfres;
    res.se.iid = Inv.map((r, a) => Math.sqrt(r[a] * s2)); res.df.iid = dfres;
    // HC1 sandwich
    const meat = (groups, G) => {
      const M = Array.from({ length: k }, () => new Array(k).fill(0));
      if (!groups) {
        for (let i = 0; i < n; i++) {
          const ue = w[i] * e[i];
          for (let a = 0; a < k; a++) { const xa = Xd[a][i] * ue; for (let b = a; b < k; b++) M[a][b] += xa * Xd[b][i] * ue; }
        }
      } else {
        const S = Array.from({ length: G }, () => new Float64Array(k));
        for (let i = 0; i < n; i++) { const ue = w[i] * e[i]; for (let a = 0; a < k; a++) S[groups[i]][a] += Xd[a][i] * ue; }
        for (let g = 0; g < G; g++) for (let a = 0; a < k; a++) for (let b = a; b < k; b++) M[a][b] += S[g][a] * S[g][b];
      }
      for (let a = 0; a < k; a++) for (let b = 0; b < a; b++) M[a][b] = M[b][a];
      return M;
    };
    const sand = (M, adj) => {
      const T = Inv.map(r => M.map((_, j) => r.reduce((s, v, l) => s + v * M[l][j], 0)));
      return Inv.map((_, a) => Math.sqrt(adj * T[a].reduce((s, v, l) => s + v * Inv[l][a], 0)));
    };
    res.se.hc1 = sand(meat(null), n / dfres); res.df.hc1 = dfres;
    res.G = {};
    Object.entries(o.clusters || {}).forEach(([nm, keys]) => {
      const cc = codes(keys);
      // fixed effects nested in the cluster do not count toward K (fixest default)
      let nonNested = 0;
      kept.forEach(f => { if (!nestedIn(cc, f)) nonNested += f.L; });
      const Kc = k + Math.min(nonNested, dof) + interceptDof;
      const G = cc.L;
      const adj = (G / (G - 1)) * ((n - 1) / (n - Kc));
      res.se['cl_' + nm] = sand(meat(cc.c, G), adj);
      res.df['cl_' + nm] = G - 1;
      res.G[nm] = G;
    });
    return res;
  }

  function mulberry32(a) {
    return function () {
      a |= 0; a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function gauss(r) { let u = 0, v = 0; while (u === 0) u = r(); v = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }

  root.FA = { fit, pT, tCrit, mulberry32, gauss, codes };
  if (typeof module !== 'undefined') module.exports = root.FA;
})(typeof window !== 'undefined' ? window : globalThis);
