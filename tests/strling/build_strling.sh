#!/usr/bin/env bash
# Build STRling 0.6.0 from source into the active pixi environment ('strling').
# Bioconda only ships STRling for Linux; this build also runs on macOS (tested on arm64).
# Two changes are needed against current toolchains:
#  - --mm:refc: hts-nim's finalizers crash under Nim 2's default ORC memory manager.
#  - hts-nim's region query stops when sam_itr_next returns 0, which htslib 1.25 does for
#    CRAM records (htslib documents ">= 0 on success"), so it read nothing from CRAMs.
#    STRling built against htslib 1.21 or 1.22 (bioconda's pin) is not affected.
set -euo pipefail

VERSION=0.6.0
SHA256=112b6d5fa934bb56178985cae1731618a49cd9a3cbd71a30f4c7b300b109236a
PREFIX="${CONDA_PREFIX:?run inside the pixi 'strling' environment}"

if [[ -x "$PREFIX/libexec/strling" && -z "${FORCE:-}" ]]; then
  exit 0
fi

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"

curl -fsSL -o strling.tar.gz "https://github.com/quinlan-lab/STRling/archive/v$VERSION.tar.gz"
python - "$SHA256" <<'EOF'
import hashlib, sys
got = hashlib.sha256(open("strling.tar.gz", "rb").read()).hexdigest()
sys.exit(0 if got == sys.argv[1] else f"checksum mismatch: {got}")
EOF
tar xzf strling.tar.gz
cd "STRling-$VERSION"

export NIMBLE_DIR="$work/nimble"
nimble install -y --depsOnly > "$work/deps.log" 2>&1 || { cat "$work/deps.log"; exit 1; }
bam_nim="$(ls "$NIMBLE_DIR"/pkgs*/hts-*/hts/bam.nim)"
grep -q 'while slen > 0:' "$bam_nim"
sed -i.bak 's/while slen > 0:/while slen >= 0:/' "$bam_nim"
nimble build -y -d:release --mm:refc > "$work/build.log" 2>&1 || { tail -40 "$work/build.log"; exit 1; }

mkdir -p "$PREFIX/libexec"
install -m 755 strling "$PREFIX/libexec/strling"
# hts-nim dlopens a bare "libhts" name, so point the loader at this environment
cat > "$PREFIX/bin/strling" <<EOF
#!/usr/bin/env bash
export DYLD_LIBRARY_PATH="$PREFIX/lib\${DYLD_LIBRARY_PATH:+:\$DYLD_LIBRARY_PATH}"
export LD_LIBRARY_PATH="$PREFIX/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
exec "$PREFIX/libexec/strling" "\$@"
EOF
chmod 755 "$PREFIX/bin/strling"
echo "Installed STRling $VERSION in $PREFIX/bin/strling"
