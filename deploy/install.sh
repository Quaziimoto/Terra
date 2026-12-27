#!/usr/bin/env bash
# Install / upgrade TERRA on ankaa-2 (OpenRC). Run as root from the source tree
# after `cargo build --release`.
set -euo pipefail

SRC_DIR="${SRC_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
DATA_DIR="${DATA_DIR:-/srv/raid/planet-sim}"
BIN_DIR="/usr/local/bin"
OPT_DIR="/opt/terra"

id planet >/dev/null 2>&1 || useradd -r -M -d "$DATA_DIR" -s /sbin/nologin planet
mkdir -p "$DATA_DIR/logs" "$OPT_DIR" "$BIN_DIR"
chown -R planet:planet "$DATA_DIR"

install -m 0755 "$SRC_DIR/target/release/planetd" "$BIN_DIR/planetd"
install -m 0755 "$SRC_DIR/target/release/planetctl" "$BIN_DIR/planetctl"
install -m 0755 "$SRC_DIR/target/release/planet-tui" "$BIN_DIR/planet-tui"
install -m 0755 "$SRC_DIR/target/release/planet-ensemble" "$BIN_DIR/planet-ensemble"

# Keep source and helper scripts on the server for reproducibility.
rsync -a --delete --exclude target --exclude __pycache__ "$SRC_DIR/" "$OPT_DIR/"

install -m 0755 "$SRC_DIR/deploy/planetd.openrc" /etc/init.d/planetd
rc-update add planetd default >/dev/null 2>&1 || true
echo "installed binaries to $BIN_DIR and source to $OPT_DIR"
echo "next: rc-service planetd start   (or rc-service planetd restart)"
