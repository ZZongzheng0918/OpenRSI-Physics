"use strict";
// Independent PC-091295 polynomial check. Run with Node.js 18+.
// Only exponents, loop counters and array indices use Number. Arithmetic on
// values and polynomial coefficients is exact BigInt throughout.

function check(ok, message) {
  if (!ok) throw new Error(message);
}
function divide(a, b) {
  check(b !== 0n && a % b === 0n, "inexact division");
  return a / b;
}
function plus(a, b) { return a.map((x, j) => x + b[j]); }
function minus(a, b) { return a.map((x, j) => x - b[j]); }
function dot(a, b) { return a.reduce((s, x, j) => s + x * b[j], 0n); }
function cross(a, b) {
  return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]];
}
function det3(a, b, c) { return dot(a, cross(b, c)); }

// Rows 0,2,4 are free and rows 1,3 are solved from w*z = v*z = 0.
// The three columns of Z have free rows delta*I. For cyclic (k,i,j) of
// (0,2,4) the bivector tested at k is -Z_i wedge Z_j / delta, where Z_i
// denotes the column labelled by i. This follows on the three free rows.
// Therefore all three evaluations of p_ab form cross(Z[b], Z[a]) / delta.
function evaluate(point, test) {
  const lengths = [...point.map(x => BigInt(x + 1)), 1n];
  const t = [0n];
  for (const length of lengths) t.push(t.at(-1) + length);
  const vertices = [0, 1, 2, 3, 4], edges = [0, 1, 2, 3];
  const w = vertices.map(i => lengths[i] + lengths[i+1]);
  const v = vertices.map(i => w[i] * (t[i] + t[i+1] + t[i+2]));
  const d = edges.map(i => t[i+1] + t[i+2]);
  const minor = (i, j) => w[i]*v[j] - w[j]*v[i];
  const delta = minor(1, 3);
  check(delta > 0n, "bad pivot");
  const Z = vertices.map(i => [0, 2, 4].map(k => {
    if (i === 1) return -minor(k, 3);
    if (i === 3) return -minor(1, k);
    return i === k ? delta : 0n;
  }));
  const area = edges.map(i => cross(Z[i+1], Z[i]).map(x => divide(x, delta)));
  const B = area.reduce(plus);
  const C = area.map((r, i) => r.map(x => x*d[i])).reduce(plus);
  if (test === "first area") return det3(B, C, area[0]);
  if (test === "volume") {
    // Subtract row 0 of the four-by-four determinant from the other rows.
    // Expand the remaining three-by-three determinant along its time column.
    const sums = edges.map(i => plus(Z[i], Z[i+1]));
    const diff = [1, 2, 3].map(i => minus(sums[i], sums[0]));
    const D = [0, 1, 2].map(j =>
      cross(diff[(j+1)%3], diff[(j+2)%3]).map(x =>
        divide(-x*(d[j+1] - d[0]), delta))).reduce(plus);
    return det3(B, C, D);
  }
  check(test === "alternate cubic", "unknown polynomial");
  // The Hodge duals have free entries B, C. Recover full X, Y by Z.
  // Integrate 3 * integral X^2 dY including both edges from/to the origin.
  const X = [0n, ...Z.map(row => divide(dot(row, B), delta)), 0n];
  const Y = [0n, ...Z.map(row => divide(dot(row, C), delta)), 0n];
  let cubic = 0n;
  for (let i = 0; i < 6; ++i) {
    const a = X[i], b = X[i+1];
    cubic += (Y[i+1] - Y[i]) * (a*a + a*b + b*b);
  }
  return cubic;
}

// Since the six-variable polynomial is homogeneous of degree d, fix L5 = 1.
// For j < 5, L_j = 1 + n_j with nonnegative n_j summing to at most d.
// The grid is downward closed. Each coordinate line starts at zero.
// After forward differences in all five variables, entry n is the coefficient
// of product_j binomial(L_j-1,n_j). Only then convert to ordinary monomials.
function certify(test, degree, expected) {
  const grid = [];
  function visit(prefix, remaining) {
    if (prefix.length === 5) { grid.push(prefix); return; }
    for (let j = 0; j <= remaining; ++j) visit([...prefix, j], remaining - j);
  }
  visit([], degree);
  const values = grid.map(point => evaluate(point, test));
  const factorial = [1n], basis = [[1n]];
  for (let j = 1; j <= degree; ++j) {
    factorial.push(factorial.at(-1) * BigInt(j));
    // Ascending coefficients of (x-1)(x-2)...(x-j).
    const prev = basis.at(-1);
    basis.push(plus([0n, ...prev], [...prev.map(c => -BigInt(j)*c), 0n]));
  }
  const lines = [0, 1, 2, 3, 4].map(axis => {
    const groups = new Map();
    grid.forEach((p, index) => {
      const key = p.filter((_, j) => j !== axis).join(",");
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key)[p[axis]] = index;
    });
    return [...groups.values()];
  });
  for (const groups of lines) {
    for (const line of groups) {
      let samples = line.map(i => values[i]);
      for (let k = 0; k < line.length; ++k) {
        // Multiply by degree! per axis to clear the k! denominators.
        values[line[k]] = samples[0] * divide(factorial[degree], factorial[k]);
        samples = samples.slice(1).map((x, j) => x - samples[j]);
      }
    }
  }
  for (const groups of lines) {
    for (const line of groups) {
      const ordinary = line.map(() => 0n);
      line.forEach((index, k) => {
        basis[k].forEach((c, j) => { ordinary[j] += values[index]*c; });
      });
      line.forEach((index, j) => { values[index] = ordinary[j]; });
    }
  }
  // The omitted sixth exponent is degree minus the sum of the first five.
  const scale = factorial[degree] ** 5n;
  if (process.argv.includes("--rows")) {
    grid.forEach((powers,i) => {
      if (!values[i]) return;
      const last = degree - powers.reduce((x,y)=>x+y,0);
      console.log(JSON.stringify([test, [...powers,last], String(divide(values[i],scale))]));
    });
  }
  const coeff = values.filter(x => x !== 0n).map(x => divide(x, scale));
  const stats = [BigInt(grid.length), BigInt(coeff.length),
    coeff.reduce((a, b) => a < b ? a : b), coeff.reduce((a, b) => a > b ? a : b),
    coeff.reduce((a, b) => a + b, 0n)];
  check(stats.every((x, j) => x === expected[j]), test + " mismatch");
  console.log(test + " | " + degree + " | " + stats.join(" | "));
}
console.log("polynomial | degree | grid | nonzero | min | max | sum");
certify("volume", 11, [4368n, 1800n, 1n, 8664n, 1036800n]);
certify("first area", 10, [3003n, 1017n, 1n, 865n, 69120n]);
certify("alternate cubic", 10, [3003n, 1515n, -2252n, -1n, -207360n]);
