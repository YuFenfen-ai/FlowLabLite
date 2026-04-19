#!/usr/bin/env bash
# build_wasm_3d.sh – Build the 3D Cavity WASM (cmd/main3d package).
#
# Usage:
#   bash build_wasm_3d.sh          # debug build
#   bash build_wasm_3d.sh release  # release / optimised build
#
# The cmd/main3d moon.pkg.json already declares all 18 exports in its
# "link" section, so moon build correctly exports them without re-linking.
# Output location (serve from project root via python -m http.server 8080):
#   debug:   ./_build/wasm-gc/debug/build/cmd/main3d/main3d.wasm
#   release: ./_build/wasm-gc/release/build/cmd/main3d/main3d.wasm
# The HTML loads both paths and picks whichever exists first.

set -euo pipefail

MODE="${1:-debug}"
if [[ "$MODE" == "release" ]]; then
  echo "[build_wasm_3d] Building RELEASE wasm-gc..."
  moon build --target wasm-gc --release 2>&1 | grep -v "^$"
  echo "[build_wasm_3d] Done: ./_build/wasm-gc/release/build/cmd/main3d/main3d.wasm"
else
  echo "[build_wasm_3d] Building DEBUG wasm-gc..."
  moon build --target wasm-gc 2>&1 | grep -v "^$"
  echo "[build_wasm_3d] Done: ./_build/wasm-gc/debug/build/cmd/main3d/main3d.wasm"
fi

echo "[build_wasm_3d] Verifying exports..."
node - << 'JSEOF'
const fs = require('fs');
const paths = [
  './_build/wasm-gc/release/build/cmd/main3d/main3d.wasm',
  './_build/wasm-gc/debug/build/cmd/main3d/main3d.wasm',
];
for (const p of paths) {
  if (!fs.existsSync(p)) continue;
  const buf = Buffer.from(fs.readFileSync(p));
  let off = 8;
  while (off < buf.length) {
    const sid = buf[off++];
    let sz = 0, sh = 0, b;
    do { b = buf[off++]; sz |= (b & 0x7f) << sh; sh += 7; } while (b & 0x80);
    if (sid === 7) {
      let p2 = off, cnt = 0, sh2 = 0, b2;
      do { b2 = buf[p2++]; cnt |= (b2 & 0x7f) << sh2; sh2 += 7; } while (b2 & 0x80);
      const exports = [];
      for (let i = 0; i < cnt; i++) {
        let nl = 0, sh3 = 0, b3;
        do { b3 = buf[p2++]; nl |= (b3 & 0x7f) << sh3; sh3 += 7; } while (b3 & 0x80);
        const name = buf.slice(p2, p2 + nl).toString('utf8');
        p2 += nl; p2++;
        let idx = 0, sh4 = 0, b4;
        do { b4 = buf[p2++]; idx |= (b4 & 0x7f) << sh4; sh4 += 7; } while (b4 & 0x80);
        exports.push(name);
      }
      console.log('[build_wasm_3d] Exports (' + exports.length + '):', exports.join(', '));
      break;
    }
    off += sz;
  }
  break;
}
JSEOF
