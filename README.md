# PNG Squeeze — smallest lossless PNG for screenshots

[![make.fun bounty](https://make.fun/badge/png-squeeze-01-run-20261127.svg)](https://make.fun/bounty/png-squeeze-01-run-20261127)

An entry in the
[make.fun bounty "Squeeze screenshots into the smallest PNG"](https://make.fun/bounty/png-squeeze-01-run-20261127).

## Idea

Each screenshot is 1280×720 RGBA, but most of its pixels do not need four
bytes each. The program rewrites every image in the cheapest exact form it
can find, then compresses that form as hard as zlib allows:

1. **Representation.** Palette (colour type 3) when the image holds at most
   256 distinct colours, tried in frequency order and in luminance order;
   grey (0) / grey+alpha (4) when every pixel is grey; RGB (2) / RGBA (6)
   otherwise, with a `tRNS` key when the only non-opaque pixels are one
   fully transparent colour.
2. **Filters, per row.** Fixed filters, minimum-absolute-sum, fewest
   distinct byte pairs, and brute force — each row's five filters weighed
   by a real deflate of that row against the previous 32 KiB.
3. **Compression.** Every (form, filter) candidate is screened with zlib
   level 6; the best few are re-compressed with several level-9 settings
   (memLevel 8/9, default/filtered strategy) and the smallest file wins.

Everything is deterministic (no clock, no randomness) and uses Node 22
built-ins only, plus a from-scratch optimal-parse deflate
(`zopfli_lite.mjs`, hash chains of 8192). On the practice set it scores
**718,498**, against the house baseline fixed-paeth's 420,399 (zlib
level 9 alone: 705,542; custom deflate with chains of 4096: 715,658).
Single-CPU runtime is about 49 s of the 60 s wall.

## Run

```
node main.ts
```

Reads `/input/<id>/image.png` and writes `/output/<id>/image.png`
(`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override the paths, as the
kit's local runs do).
