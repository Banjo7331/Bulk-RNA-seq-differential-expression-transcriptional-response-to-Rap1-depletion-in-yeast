#!/usr/bin/env bash
# get_salmon.sh — download a static salmon binary into tools/ (Linux x86_64 only).
#
# On macOS this binary will NOT run — install salmon with Homebrew or conda:
#     brew install salmon
#     conda install -c bioconda salmon
# ...or run the whole pipeline through the provided Docker image.
set -euo pipefail
cd "$(dirname "$0")/.."

OS="$(uname -s)"
ARCH="$(uname -m)"
if [ "$OS" != "Linux" ] || [ "$ARCH" != "x86_64" ]; then
    echo "This helper only provides a Linux x86_64 salmon binary (you are on $OS/$ARCH)."
    echo "On macOS: 'brew install salmon' or 'conda install -c bioconda salmon', or use Docker."
    exit 1
fi

VERSION="${SALMON_VERSION:-1.10.0}"
URL="https://github.com/COMBINE-lab/salmon/releases/download/v${VERSION}/salmon-${VERSION}_linux_x86_64.tar.gz"
mkdir -p tools
echo "Downloading salmon ${VERSION}..."
curl -sL "$URL" | tar xz -C tools/
BIN="$PWD/tools/salmon-latest_linux_x86_64/bin"
echo "salmon installed at: $BIN/salmon"
"$BIN/salmon" --version
echo
echo "Add it to your PATH for this session:"
echo "  export PATH=\"$BIN:\$PATH\""
