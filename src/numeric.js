// numeric.js - mathematics that gives the same bits on every computer.
//
// The JavaScript standard does not fix the last digits of Math.log and Math.exp, and browsers
// really do differ there. We only use + - * / and sqrt, which IEEE 754 fixes exactly.

const LN2 = 0.6931471805599453;

// Natural logarithm. x = m * 2^e with m in [0.7, 1.4], then ln(m) = 2 * atanh((m-1)/(m+1)).
function ln(x) {
  if (!(x > 0)) return x === 0 ? -Infinity : NaN;
  if (x === Infinity) return Infinity;
  let e = 0;
  while (x > 1.4142135623730951) { x /= 2; e++; }
  while (x < 0.7071067811865476) { x *= 2; e--; }
  const t = (x - 1) / (x + 1), t2 = t * t;
  let sum = 0;
  for (let n = 41; n >= 1; n -= 2) sum = sum * t2 + 1 / n;
  return 2 * t * sum + e * LN2;
}

// Exponential function: halve x until it is small, use the Taylor series, square the result back.
function exp(x) {
  if (x < -700) return 0;
  let halvings = 0;
  while (x > 0.5 || x < -0.5) { x /= 2; halvings++; }
  let term = 1, sum = 1;
  for (let n = 1; n <= 20; n++) { term = term * x / n; sum += term; }
  while (halvings-- > 0) sum *= sum;
  return sum;
}

const log10 = x => ln(x) / 2.302585092994046;
const power = (x, y) => (x === 0 ? 0 : exp(y * ln(x)));

function median(values) {
  if (!values.length) return 0;
  const v = Float64Array.from(values).sort(), m = v.length >> 1;
  return v.length % 2 ? v[m] : (v[m - 1] + v[m]) / 2;
}

// Pearson correlation of two equally long lists.
function pearson(x, y) {
  const n = x.length;
  let mx = 0, my = 0;
  for (let i = 0; i < n; i++) { mx += x[i]; my += y[i]; }
  mx /= n; my /= n;
  let sxy = 0, sxx = 0, syy = 0;
  for (let i = 0; i < n; i++) {
    const a = x[i] - mx, b = y[i] - my;
    sxy += a * b; sxx += a * a; syy += b * b;
  }
  return sxx > 0 && syy > 0 ? sxy / Math.sqrt(sxx * syy) : null;
}

// SHA-256 (FIPS 180-4). Used to prove that two sequences or two results are the same.
const SHA_K = (() => {               // first 32 bits of the fractional parts of cube roots of primes
  const k = [], primes = [], one = BigInt(1);
  for (let n = 2; primes.length < 64; n++) if (primes.every(p => n % p)) primes.push(n);
  for (const p of primes) {          // cube root by integer search: floor(cbrt(p) * 2^32) mod 2^32
    let lo = BigInt(0), hi = one << BigInt(36); const target = BigInt(p) << BigInt(96);
    while (hi - lo > one) { const mid = (lo + hi) >> one; if (mid * mid * mid <= target) lo = mid; else hi = mid; }
    k.push(Number(lo & BigInt(0xffffffff)) | 0);
  }
  return Int32Array.from(k);
})();

function sha256(bytes) {
  const h = Int32Array.of(0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19);
  const w = new Int32Array(64), n = bytes.length;
  const tail = new Uint8Array((n % 64 < 56 ? 64 : 128));
  tail.set(bytes.subarray(n - n % 64)); tail[n % 64] = 0x80;
  const view = new DataView(tail.buffer);
  view.setUint32(tail.length - 8, Math.floor(n / 536870912)); view.setUint32(tail.length - 4, (n * 8) >>> 0);
  const block = (data, p) => {
    for (let i = 0; i < 16; i++, p += 4) w[i] = data[p] << 24 | data[p + 1] << 16 | data[p + 2] << 8 | data[p + 3];
    for (let i = 16; i < 64; i++) {
      const x = w[i - 15], y = w[i - 2];
      w[i] = w[i - 16] + w[i - 7] + ((x >>> 7 | x << 25) ^ (x >>> 18 | x << 14) ^ x >>> 3)
                                  + ((y >>> 17 | y << 15) ^ (y >>> 19 | y << 13) ^ y >>> 10) | 0;
    }
    let [a, b, c, d, e, f, g, i0] = h;
    for (let i = 0; i < 64; i++) {
      const t1 = i0 + ((e >>> 6 | e << 26) ^ (e >>> 11 | e << 21) ^ (e >>> 25 | e << 7)) + (e & f ^ ~e & g) + SHA_K[i] + w[i] | 0;
      const t2 = ((a >>> 2 | a << 30) ^ (a >>> 13 | a << 19) ^ (a >>> 22 | a << 10)) + (a & b ^ a & c ^ b & c) | 0;
      i0 = g; g = f; f = e; e = d + t1 | 0; d = c; c = b; b = a; a = t1 + t2 | 0;
    }
    h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += i0;
  };
  for (let p = 0; p + 64 <= n; p += 64) block(bytes, p);
  for (let p = 0; p < tail.length; p += 64) block(tail, p);
  return Array.from(h, v => (v >>> 0).toString(16).padStart(8, '0')).join('');
}
