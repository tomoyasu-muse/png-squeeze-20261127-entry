// zopfli-lite: a pure-JS, dependency-free, deterministic DEFLATE encoder.
// Aims to beat Node zlib level 9 on filtered PNG scanline data.
//   deflateCustom(raw /* Uint8Array */) -> Uint8Array  (a complete zlib stream)
// Method: hash-chain LZ77 with cost-based lazy matching (two passes: first with
// fixed-Huffman costs, second with dynamic-Huffman costs from pass 1), dynamic
// Huffman per block (fixed blocks of raw bytes, dynamic-vs-fixed chosen by bit
// cost), length-limited Huffman via frequency smoothing + a complete-code fallback
// (any Huffman tree built from positive frequencies is a complete prefix code,
// so smoothing keeps the output valid while bounding depths).
// Deterministic: no clock, no randomness, no environment reads.

// ---- DEFLATE tables -------------------------------------------------------
const LEN_BASE = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
const LEN_EXT = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
const DIST_BASE = [1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577];
const DIST_EXT = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];

// length -> symbol / extra bits / extra value, for lengths 3..258
// (symbols run to 285, so this must NOT be a Uint8Array)
const LEN_SYM = new Uint16Array(259);
const LEN_EXTB = new Uint8Array(259);
const LEN_EXTV = new Uint16Array(259);
for (let s = 0; s < 29; s++) {
  const base = LEN_BASE[s];
  const top = s === 28 ? 258 : LEN_BASE[s + 1] - 1;
  for (let l = base; l <= top; l++) {
    LEN_SYM[l] = 257 + s;
    LEN_EXTB[l] = LEN_EXT[s];
    LEN_EXTV[l] = l - base;
  }
}
// distance -> symbol / extra bits / extra value, for distances 1..32768
const DIST_SYM = new Uint16Array(32769);
const DIST_EXTB = new Uint8Array(32769);
const DIST_EXTV = new Uint16Array(32769);
for (let s = 0; s < 30; s++) {
  const base = DIST_BASE[s];
  const top = s === 29 ? 32768 : DIST_BASE[s + 1] - 1;
  for (let d = base; d <= top; d++) {
    DIST_SYM[d] = s;
    DIST_EXTB[d] = DIST_EXT[s];
    DIST_EXTV[d] = d - base;
  }
}

// Fixed Huffman lengths.
const FIXED_LIT_LEN = new Uint8Array(288);
for (let i = 0; i < 144; i++) FIXED_LIT_LEN[i] = 8;
for (let i = 144; i < 256; i++) FIXED_LIT_LEN[i] = 9;
for (let i = 256; i < 280; i++) FIXED_LIT_LEN[i] = 7;
for (let i = 280; i < 288; i++) FIXED_LIT_LEN[i] = 8;
const FIXED_DIST_LEN = new Uint8Array(30).fill(5);

const CL_ORDER = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];

export function adler32(data) {
  let a = 1, b = 0;
  const MOD = 65521;
  for (let i = 0; i < data.length;) {
    const end = Math.min(data.length, i + 5552);
    for (; i < end; i++) { a += data[i]; b += a; }
    a %= MOD; b %= MOD;
  }
  return ((b << 16) | a) >>> 0;
}

// ---- Huffman lengths (unlimited, two-queue method) ------------------------
function huffmanLengthsUnlimited(freqs) {
  const nSym = freqs.length;
  const syms = [];
  for (let s = 0; s < nSym; s++) if (freqs[s] > 0) syms.push(s);
  const lengths = new Uint8Array(nSym);
  if (syms.length === 0) return lengths;
  if (syms.length === 1) { lengths[syms[0]] = 1; return lengths; }
  syms.sort((a, b) => (freqs[a] - freqs[b]) || (a - b));
  const n = syms.length;
  // Nodes: 0..n-1 are leaves (in sorted order), n.. are internal nodes.
  const nodeFreq = new Float64Array(2 * n);
  const parent = new Int32Array(2 * n).fill(-1);
  for (let i = 0; i < n; i++) nodeFreq[i] = freqs[syms[i]];
  let leafPtr = 0;              // next leaf in sorted order
  let intPtr = n;               // next internal node created
  let intHead = n;              // first unconsumed internal node
  let nextNode = n;
  const takeSmallest = () => {
    const leafAvail = leafPtr < n;
    const intAvail = intHead < nextNode;
    if (leafAvail && (!intAvail || nodeFreq[leafPtr] <= nodeFreq[intHead])) return leafPtr++;
    return intHead++;
  };
  for (let k = 0; k < n - 1; k++) {
    const a = takeSmallest();
    const b = takeSmallest();
    const ni = nextNode++;
    nodeFreq[ni] = nodeFreq[a] + nodeFreq[b];
    parent[a] = ni;
    parent[b] = ni;
  }
  for (let i = 0; i < n; i++) {
    let d = 0;
    for (let p = parent[i]; p !== -1; p = parent[p]) d++;
    lengths[syms[i]] = d;
  }
  return lengths;
}

// Length-limited Huffman lengths. Strategy: build an unlimited Huffman tree;
// if any length exceeds maxLen, raise the frequencies of rare symbols
// (frequency smoothing) and rebuild, which shortens deep leaves. Any Huffman
// tree from positive frequencies is a complete prefix code, so the result is
// always valid. Last-resort fallback: a complete flat code.
function huffmanLengths(freqs, maxLen) {
  const nSym = freqs.length;
  const used = [];
  let total = 0;
  for (let s = 0; s < nSym; s++) if (freqs[s] > 0) { used.push(s); total += freqs[s]; }
  const lengths = new Uint8Array(nSym);
  if (used.length === 0) return lengths;
  if (used.length === 1) { lengths[used[0]] = 1; return lengths; }
  let f = freqs;
  for (let attempt = 0; attempt < 12; attempt++) {
    const L = huffmanLengthsUnlimited(f);
    let mx = 0;
    for (const s of used) if (L[s] > mx) mx = L[s];
    if (mx <= maxLen) return L;
    // Raise the floor: symbols rarer than total / 2^(maxLen-1-attempt*?) get
    // boosted. Increase the floor each attempt.
    const shift = Math.max(1, maxLen - 1 - attempt);
    const floor = Math.max(1, Math.floor(total / (1 << shift)) || 1);
    const nf = new Float64Array(nSym);
    for (const s of used) nf[s] = Math.max(f[s], floor);
    f = nf;
  }
  // Fallback: complete flat code over `used` symbols.
  const n = used.length;
  const fl = Math.floor(Math.log2(n));
  const nLong = n - (1 << fl); // symbols with length fl+1
  used.sort((a, b) => (freqs[a] - freqs[b]) || (a - b)); // rarest get the longer codes
  for (let i = 0; i < n; i++) lengths[used[i]] = i < n - nLong ? fl : fl + 1;
  return lengths;
}

// Canonical codes from lengths. Returns {codes, lengths} where codes are
// bit-reversed (ready to write LSB-first into the DEFLATE bit stream).
function canonicalCodes(lengths) {
  const n = lengths.length;
  const codes = new Uint32Array(n);
  const blCount = new Uint32Array(16);
  for (let s = 0; s < n; s++) if (lengths[s] > 0) blCount[lengths[s]]++;
  let code = 0;
  const nextCode = new Uint32Array(16);
  for (let bits = 1; bits <= 15; bits++) {
    code = (code + blCount[bits - 1]) << 1;
    nextCode[bits] = code;
  }
  for (let s = 0; s < n; s++) {
    const len = lengths[s];
    if (len === 0) continue;
    const c = nextCode[len]++;
    // reverse `len` bits of c
    let rev = 0;
    for (let i = 0; i < len; i++) rev = (rev << 1) | ((c >>> i) & 1);
    codes[s] = rev;
  }
  return codes;
}

// ---- Bit writer -----------------------------------------------------------
class BitWriter {
  constructor(capacity) {
    this.buf = new Uint8Array(Math.max(1024, capacity | 0));
    this.pos = 0;
    this.bitbuf = 0;
    this.bitcnt = 0;
  }
  ensure(extra) {
    if (this.pos + extra + 8 > this.buf.length) {
      const nb = new Uint8Array(Math.max(this.buf.length * 2, this.pos + extra + 1024));
      nb.set(this.buf.subarray(0, this.pos));
      this.buf = nb;
    }
  }
  bits(value, count) {
    this.bitbuf |= (value << this.bitcnt) >>> 0;
    this.bitcnt += count;
    while (this.bitcnt >= 8) {
      this.ensure(1);
      this.buf[this.pos++] = this.bitbuf & 0xff;
      this.bitbuf >>>= 8;
      this.bitcnt -= 8;
    }
  }
  alignByte() {
    if (this.bitcnt > 0) {
      this.ensure(1);
      this.buf[this.pos++] = this.bitbuf & 0xff;
      this.bitbuf = 0;
      this.bitcnt = 0;
    }
  }
  bytes() {
    this.alignByte();
    return this.buf.subarray(0, this.pos);
  }
}

// ---- LZ77 parsing ---------------------------------------------------------
// Tokens: parallel arrays. tokLit[i] = literal byte (match: 0), tokLen[i],
// tokDist[i]. count = number of tokens.
function parseLZ77(raw, litCost, lenCost, distCost, chainCap, goodMode = 2, lazyMode = 0) {
  const n = raw.length;
  const HASH_BITS = 15;
  const HASH_SIZE = 1 << HASH_BITS;
  const HASH_MASK = HASH_SIZE - 1;
  const head = new Int32Array(HASH_SIZE).fill(-1);
  const prev = new Int32Array(n).fill(-1);
  const tokLit = new Uint8Array(n + 1);
  const tokLen = new Uint16Array(n + 1);
  const tokDist = new Uint16Array(n + 1);
  let count = 0;

  const hashAt = (p) => (((raw[p] << 10) ^ (raw[p + 1] << 5) ^ raw[p + 2]) & HASH_MASK);
  const insert = (p) => {
    const h = hashAt(p);
    const old = head[h];
    prev[p] = old;
    head[h] = p;
    return old;
  };
  // Longest match at position p, searching the chain from `cand`.
  // Returns [len, dist] with len 0 when no match of >= 3.
  const findMatch = (p, cand, maxChain) => {
    const maxLen = Math.min(258, n - p);
    if (maxLen < 3) return [0, 0];
    let bestLen = 2;
    let bestDist = 0;
    let steps = 0;
    const b0 = raw[p], b1 = raw[p + 1], b2 = raw[p + 2];
    while (cand >= 0 && p - cand <= 32768 && steps < maxChain) {
      steps++;
      // Quick reject on first bytes (hash collision guard + cheap filter).
      if (raw[cand] === b0 && raw[cand + 1] === b1 && raw[cand + 2] === b2) {
        let len = 3;
        while (len < maxLen && raw[cand + len] === raw[p + len]) len++;
        if (len > bestLen || (len === bestLen && p - cand < bestDist)) {
          bestLen = len;
          bestDist = p - cand;
          if (len >= maxLen) break;
          // good-length chain reduction (zlib-like): once a good match is
          // found, spend less effort looking for a longer one.
          if (len >= 32) maxChain = goodMode === 0 ? maxChain : goodMode === 2 ? (maxChain >> 2) : Math.min(maxChain, 32);
        }
      }
      cand = prev[cand];
    }
    if (bestLen < 3) return [0, 0];
    return [bestLen, bestDist];
  };

  let i = 0;
  while (i < n) {
    if (i + 3 > n) { // tail: literals only
      tokLit[count] = raw[i]; tokLen[count] = 0; tokDist[count] = 0; count++; i++;
      continue;
    }
    const cand = insert(i);
    const [len1, dist1] = findMatch(i, cand, chainCap);
    if (len1 < 3) {
      tokLit[count] = raw[i]; tokLen[count] = 0; tokDist[count] = 0; count++; i++;
      continue;
    }
    // Lazy: look at i+1.
    let defer = false;
    if (i + 1 + 3 <= n) {
      const cand2 = head[hashAt(i + 1)]; // chain head for i+1 (i already inserted)
      const [len2, dist2] = findMatch(i + 1, cand2, chainCap);
      if (lazyMode === 1) {
        defer = len2 > len1; // zlib-style: defer only for a strictly longer match
      } else {
        const cost1 = lenCost[len1] + distCost[dist1];
        const cost2 = litCost[raw[i]] + (len2 >= 3 ? lenCost[len2] + distCost[dist2] : litCost[raw[i + 1]]);
        if (cost2 < cost1) defer = true;
      }
    }
    if (defer) {
      tokLit[count] = raw[i]; tokLen[count] = 0; tokDist[count] = 0; count++; i++;
      continue;
    }
    tokLit[count] = 0; tokLen[count] = len1; tokDist[count] = dist1; count++;
    // Insert the positions inside the match so later matches can start there.
    const end = i + len1;
    for (let p = i + 1; p < end && p + 3 <= n; p++) insert(p);
    i = end;
  }
  return { tokLit, tokLen, tokDist, count };
}

// ---- Dynamic header cost --------------------------------------------------
// RLE-encode the litlen+dist code lengths; returns {items, clFreq}.
// items: array of [symbol, extraBits, extraValue].
function rleLengths(lengths, total) {
  const items = [];
  const clFreq = new Uint32Array(19);
  let i = 0;
  while (i < total) {
    const v = lengths[i];
    let run = 1;
    while (i + run < total && lengths[i + run] === v) run++;
    if (v === 0) {
      let r = run;
      while (r >= 11) {
        const take = Math.min(r, 138);
        items.push([18, 7, take - 11]); clFreq[18]++; r -= take;
      }
      if (r >= 3) { items.push([17, 3, r - 3]); clFreq[17]++; r = 0; }
      while (r > 0) { items.push([0, 0, 0]); clFreq[0]++; r--; }
    } else {
      items.push([v, 0, 0]); clFreq[v]++;
      let r = run - 1;
      while (r >= 3) {
        const take = Math.min(r, 6);
        items.push([16, 2, take - 3]); clFreq[16]++; r -= take;
      }
      while (r > 0) { items.push([v, 0, 0]); clFreq[v]++; r--; }
    }
    i += run;
  }
  return { items, clFreq };
}

// ---- Block encoding -------------------------------------------------------
// Cost (in bits) of encoding tokens [t0, t1) with given litlen/dist lengths.
function tokenBitCost(tok, t0, t1, litLen, distLen) {
  let bits = 0;
  for (let t = t0; t < t1; t++) {
    if (tok.tokLen[t] === 0) bits += litLen[tok.tokLit[t]];
    else {
      const l = tok.tokLen[t];
      bits += litLen[LEN_SYM[l]] + LEN_EXTB[l];
      const d = tok.tokDist[t];
      bits += distLen[DIST_SYM[d]] + DIST_EXTB[d];
    }
  }
  return bits;
}

// Build the dynamic header info for a block; returns null when a dynamic
// block is not usable. `allLengths` is a Uint8Array of hlit+hdist lengths.
function dynamicHeaderInfo(litLen, distLen) {
  let hlit = 286;
  while (hlit > 257 && litLen[hlit - 1] === 0) hlit--;
  let hdist = 30;
  while (hdist > 1 && distLen[hdist - 1] === 0) hdist--;
  const all = new Uint8Array(hlit + hdist);
  all.set(litLen.subarray(0, hlit));
  all.set(distLen.subarray(0, hdist), hlit);
  const { items, clFreq } = rleLengths(all, hlit + hdist);
  const clLen = huffmanLengths(clFreq, 7);
  // A code-length tree with a single symbol is invalid as-is; force two codes.
  let distinct = 0, onlySym = -1;
  for (let s = 0; s < 19; s++) if (clLen[s] > 0) { distinct++; onlySym = s; }
  if (distinct === 1) {
    clLen[onlySym] = 1;
    // add a second symbol (any unused one) with length 1
    for (let s = 0; s < 19; s++) if (clLen[s] === 0) { clLen[s] = 1; break; }
  }
  let hclen = 4;
  for (let j = 0; j < 19; j++) if (clLen[CL_ORDER[j]] > 0) hclen = j + 1;
  if (hclen < 4) hclen = 4;
  let headerBits = 3 + 5 + 5 + 4 + 3 * hclen;
  for (const [sym, eb] of items) headerBits += clLen[sym] + eb;
  return { hlit, hdist, hclen, items, clLen, headerBits };
}

// Cost (in bits) of encoding tokens [t0, t1) as one block, with the cheaper of
// dynamic / fixed Huffman. Also returns the lengths, for reuse by encodeBlock.
function blockCost(tok, t0, t1) {
  const litFreq = new Uint32Array(288);
  const distFreq = new Uint32Array(30);
  for (let t = t0; t < t1; t++) {
    if (tok.tokLen[t] === 0) litFreq[tok.tokLit[t]]++;
    else {
      litFreq[LEN_SYM[tok.tokLen[t]]]++;
      distFreq[DIST_SYM[tok.tokDist[t]]]++;
    }
  }
  litFreq[256]++; // end of block
  const litLen = huffmanLengths(litFreq, 15);
  let distLen = huffmanLengths(distFreq, 15);
  let distUsed = 0;
  for (let s = 0; s < 30; s++) if (distLen[s] > 0) distUsed++;
  if (distUsed === 0) { distLen[0] = 1; distLen[1] = 1; }
  else if (distUsed === 1) {
    for (let s = 0; s < 30; s++) if (distLen[s] > 0) { distLen[s] = 1; break; }
    for (let s = 0; s < 30; s++) if (distLen[s] === 0) { distLen[s] = 1; break; }
  }
  const dynInfo = dynamicHeaderInfo(litLen, distLen);
  const dynBits = dynInfo.headerBits + tokenBitCost(tok, t0, t1, litLen, distLen) + litLen[256];
  const fixedBits = 3 + tokenBitCost(tok, t0, t1, FIXED_LIT_LEN, FIXED_DIST_LEN) + FIXED_LIT_LEN[256];
  return { bits: Math.min(dynBits, fixedBits), fixed: fixedBits <= dynBits, litLen, distLen, dynInfo };
}

// Greedy adaptive block splitting: starting from the fixed raw-size blocks,
// recursively try splitting a block at its token midpoint (and quartiles);
// accept a split only when the two halves together cost less than the whole.
// Returns the list of [t0, t1) token ranges.
function splitBlocks(tok, ranges, maxDepth = 3, minTokens = 400, fracs = [0.5, 0.25, 0.75]) {
  const out = [];
  const rec = (t0, t1, depth) => {
    const whole = blockCost(tok, t0, t1).bits;
    if (depth >= maxDepth || t1 - t0 < minTokens * 2) { out.push([t0, t1]); return; }
    let best = null;
    for (const f of fracs) {
      const m = t0 + Math.floor((t1 - t0) * f);
      if (m <= t0 || m >= t1) continue;
      const c = blockCost(tok, t0, m).bits + blockCost(tok, m, t1).bits;
      if (best === null || c < best.cost) best = { m, cost: c };
    }
    if (best !== null && best.cost < whole) {
      rec(t0, best.m, depth + 1);
      rec(best.m, t1, depth + 1);
    } else out.push([t0, t1]);
  };
  for (const [t0, t1] of ranges) rec(t0, t1, 0);
  return out;
}

// Encode one block of tokens [t0, t1). `isFinal` sets BFINAL.
// `stats` (optional) receives {fixed, dynBits, fixedBits, ntokens, nmatch, nlit, matchedBytes, rawBytes}.
function encodeBlock(w, tok, t0, t1, isFinal, stats) {
  const { bits, fixed, litLen, distLen, dynInfo } = blockCost(tok, t0, t1);
  const dynBits = dynInfo.headerBits + tokenBitCost(tok, t0, t1, litLen, distLen) + litLen[256];
  const fixedBits = 3 + tokenBitCost(tok, t0, t1, FIXED_LIT_LEN, FIXED_DIST_LEN) + FIXED_LIT_LEN[256];
  if (stats) {
    let nmatch = 0, nlit = 0, matchedBytes = 0, rawBytes = 0;
    for (let t = t0; t < t1; t++) {
      if (tok.tokLen[t] === 0) { nlit++; rawBytes++; }
      else { nmatch++; matchedBytes += tok.tokLen[t]; rawBytes += tok.tokLen[t]; }
    }
    stats.blocks.push({ fixed: fixedBits <= dynBits, dynBits, fixedBits, ntokens: t1 - t0, nmatch, nlit, matchedBytes, rawBytes });
  }
  if (fixedBits <= dynBits) {
    // Fixed Huffman block.
    w.bits(isFinal ? 1 : 0, 1);
    w.bits(1, 2); // BTYPE = 01
    const litCodes = canonicalCodes(FIXED_LIT_LEN);
    const distCodes = canonicalCodes(FIXED_DIST_LEN);
    writeTokens(w, tok, t0, t1, litCodes, FIXED_LIT_LEN, distCodes, FIXED_DIST_LEN);
  } else {
    // Dynamic Huffman block.
    w.bits(isFinal ? 1 : 0, 1);
    w.bits(2, 2); // BTYPE = 10
    w.bits(dynInfo.hlit - 257, 5);
    w.bits(dynInfo.hdist - 1, 5);
    w.bits(dynInfo.hclen - 4, 4);
    for (let j = 0; j < dynInfo.hclen; j++) w.bits(dynInfo.clLen[CL_ORDER[j]], 3);
    const clCodes = canonicalCodes(dynInfo.clLen);
    for (const [sym, eb, ev] of dynInfo.items) {
      w.bits(clCodes[sym], dynInfo.clLen[sym]);
      if (eb > 0) w.bits(ev, eb);
    }
    const litCodes = canonicalCodes(litLen);
    const distCodes = canonicalCodes(distLen);
    writeTokens(w, tok, t0, t1, litCodes, litLen, distCodes, distLen);
  }
}

function writeTokens(w, tok, t0, t1, litCodes, litLen, distCodes, distLen) {
  for (let t = t0; t < t1; t++) {
    if (tok.tokLen[t] === 0) {
      const s = tok.tokLit[t];
      w.bits(litCodes[s], litLen[s]);
    } else {
      const l = tok.tokLen[t];
      const ls = LEN_SYM[l];
      w.bits(litCodes[ls], litLen[ls]);
      if (LEN_EXTB[l] > 0) w.bits(LEN_EXTV[l], LEN_EXTB[l]);
      const d = tok.tokDist[t];
      const ds = DIST_SYM[d];
      w.bits(distCodes[ds], distLen[ds]);
      if (DIST_EXTB[d] > 0) w.bits(DIST_EXTV[d], DIST_EXTB[d]);
    }
  }
  w.bits(litCodes[256], litLen[256]); // end of block
}

// ---- Main entry -----------------------------------------------------------
// Debug exports (used by the test harness only).
export { parseLZ77, parseTokens, huffmanLengths, huffmanLengthsUnlimited, tokenBitCost, LEN_SYM, DIST_SYM, LEN_EXTB, DIST_EXTB };

// Two-pass LZ77 parse: pass 1 with fixed-Huffman costs, pass 2 with the
// dynamic-Huffman costs derived from pass 1's tokens. Returns the tokens.
function parseTokens(raw, chainCap, goodMode = 2, lazyMode = 0) {
  // Cost tables for pass 1: fixed Huffman lengths.
  const litCost1 = new Float64Array(256);
  for (let s = 0; s < 256; s++) litCost1[s] = FIXED_LIT_LEN[s];
  const lenCost1 = new Float64Array(259);
  for (let l = 3; l <= 258; l++) lenCost1[l] = FIXED_LIT_LEN[LEN_SYM[l]] + LEN_EXTB[l];
  const distCost1 = new Float64Array(32769);
  for (let d = 1; d <= 32768; d++) distCost1[d] = FIXED_DIST_LEN[DIST_SYM[d]] + DIST_EXTB[d];

  // Pass 1: lazy matching with fixed costs.
  const tok1 = parseLZ77(raw, litCost1, lenCost1, distCost1, chainCap, goodMode, lazyMode);
  // Length-based lazy matching does not use costs, so pass 2 would repeat
  // pass 1 exactly; skip it.
  if (lazyMode === 1) return tok1;
  // Global dynamic Huffman from pass 1 tokens -> costs for pass 2.
  const litFreq = new Uint32Array(288);
  const distFreq = new Uint32Array(30);
  for (let t = 0; t < tok1.count; t++) {
    if (tok1.tokLen[t] === 0) litFreq[tok1.tokLit[t]]++;
    else {
      litFreq[LEN_SYM[tok1.tokLen[t]]]++;
      distFreq[DIST_SYM[tok1.tokDist[t]]]++;
    }
  }
  litFreq[256]++;
  const litLenG = huffmanLengths(litFreq, 15);
  let distLenG = huffmanLengths(distFreq, 15);
  let du = 0;
  for (let s = 0; s < 30; s++) if (distLenG[s] > 0) du++;
  if (du === 0) { distLenG[0] = 1; distLenG[1] = 1; }
  else if (du === 1) {
    for (let s = 0; s < 30; s++) if (distLenG[s] > 0) { distLenG[s] = 1; break; }
    for (let s = 0; s < 30; s++) if (distLenG[s] === 0) { distLenG[s] = 1; break; }
  }
  const litCost2 = new Float64Array(256);
  for (let s = 0; s < 256; s++) litCost2[s] = litLenG[s] || 15;
  const lenCost2 = new Float64Array(259);
  for (let l = 3; l <= 258; l++) lenCost2[l] = (litLenG[LEN_SYM[l]] || 15) + LEN_EXTB[l];
  const distCost2 = new Float64Array(32769);
  for (let d = 1; d <= 32768; d++) distCost2[d] = (distLenG[DIST_SYM[d]] || 15) + DIST_EXTB[d];

  // Pass 2: lazy matching with dynamic costs.
  return parseLZ77(raw, litCost2, lenCost2, distCost2, chainCap, goodMode, lazyMode);
}

export function deflateCustom(raw, opts = {}) {
  const chainCap = opts.chain ?? 4096;
  const blockRaw = opts.blockRaw ?? 262144;
  const n = raw.length;
  if (n === 0) {
    const w = new BitWriter(16);
    w.bits(1, 1); w.bits(1, 2); // final, fixed
    w.bits(canonicalCodes(FIXED_LIT_LEN)[256], FIXED_LIT_LEN[256]);
    const body = w.bytes();
    const out = new Uint8Array(2 + body.length + 4);
    out[0] = 0x78; out[1] = 0xda;
    out.set(body, 2);
    const a = adler32(raw);
    out[2 + body.length] = (a >>> 24) & 0xff;
    out[3 + body.length] = (a >>> 16) & 0xff;
    out[4 + body.length] = (a >>> 8) & 0xff;
    out[5 + body.length] = a & 0xff;
    return out;
  }

  const tok = parseTokens(raw, chainCap, opts.goodMode ?? 0, opts.lazyMode ?? 1);

  // Split tokens into blocks by raw byte count, then adaptively sub-split
  // blocks whose two halves compress better separately (zopfli-style).
  const dw = new BitWriter(n + 1024);
  const stats = opts.stats ?? null;
  if (stats) stats.blocks = [];
  let ranges = [];
  let t0 = 0;
  let acc = 0;
  for (let t = 0; t < tok.count; t++) {
    acc += tok.tokLen[t] === 0 ? 1 : tok.tokLen[t];
    if (acc >= blockRaw && t + 1 < tok.count) {
      ranges.push([t0, t + 1]);
      t0 = t + 1;
      acc = 0;
    }
  }
  ranges.push([t0, tok.count]);
  if (opts.split !== false) ranges = splitBlocks(tok, ranges, opts.splitDepth ?? 5, opts.splitMinTokens ?? 400, opts.splitFracs ?? [0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875]);
  for (let i = 0; i < ranges.length; i++) {
    encodeBlock(dw, tok, ranges[i][0], ranges[i][1], i === ranges.length - 1, stats);
  }
  const body = dw.bytes();
  const out = new Uint8Array(2 + body.length + 4);
  out[0] = 0x78; out[1] = 0xda;
  out.set(body, 2);
  const a = adler32(raw);
  out[2 + body.length] = (a >>> 24) & 0xff;
  out[3 + body.length] = (a >>> 16) & 0xff;
  out[4 + body.length] = (a >>> 8) & 0xff;
  out[5 + body.length] = a & 0xff;
  return out;
}
