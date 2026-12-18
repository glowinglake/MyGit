#!/usr/bin/env bash
# Download the 113 MB E5 cross-encoder release asset into models/.
# Run from anywhere: bash scripts/fetch-model.sh
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MODEL_DIR="$ROOT/models/e5-cross-encoder-v2-192-epoch2"
URL="${XBF_MODEL_URL:-https://github.com/glowinglake/MyGit/releases/download/xbf-v0.6.0-model/xbf-e5-cross-encoder-v2-192-epoch2.tar.gz}"
SHA256="cc77b5e1de6c877b1424ff83c780c0af3493522de1808c339c71b440146fb0fc"

if [ -f "$MODEL_DIR/onnx/model_quantized.onnx" ]; then
  echo "Model already present: $MODEL_DIR/onnx/model_quantized.onnx"
  exit 0
fi

for tool in curl tar; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    echo "Missing $tool. Install it, or download this asset manually:" >&2
    echo "  $URL" >&2
    echo "Then extract it into: $MODEL_DIR" >&2
    exit 1
  fi
done

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
tarball="$tmp/e5-cross-encoder-v2-192-epoch2.tar.gz"

echo "Downloading E5 cross-encoder (about 80 MB compressed)…"
curl -fL --retry 3 --connect-timeout 20 -o "$tarball" "$URL"

if command -v shasum >/dev/null 2>&1; then
  got="$(shasum -a 256 "$tarball" | awk '{print $1}')"
else
  got="$(sha256sum "$tarball" | awk '{print $1}')"
fi
if [ "$got" != "$SHA256" ]; then
  echo "Checksum mismatch for $URL" >&2
  echo "expected $SHA256" >&2
  echo "got      $got" >&2
  exit 1
fi

mkdir -p "$MODEL_DIR"
tar -xzf "$tarball" -C "$MODEL_DIR"
echo "Installed model into $MODEL_DIR"
echo "Next: open chrome://extensions, enable Developer mode, and Load unpacked this folder:"
echo "  $ROOT"
