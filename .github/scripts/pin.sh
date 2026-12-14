#!/usr/bin/env bash
# Written for solidcorex. Apache-2.0.
# Builds the pinned solidcore checkout the difftest crate links, at <parent>/sc-wt/scx-pin-22ba5d37ce.
# The pin is solidcraft commit 22ba5d37ce, whose solidcore/ directory is the public mirror
# tangency-labs/solidcore at MIRROR below (the same tree, 3775da4b28). The checkout is a fresh
# one-commit repository holding that tree under solidcore/, as the build script expects.
set -euo pipefail
MIRROR=a2ee948da1d62ec5f3951d0b504f889f3c308e35
TREE=3775da4b28a45cc9a47e76056beb82f5e1b0ec53
dest=${1:?usage: pin.sh <checkout dir>}
mkdir -p "$dest"
cd "$dest"
git init -q .
git fetch -q --depth 1 "${MIRROR_URL:-https://github.com/tangency-labs/solidcore.git}" "$MIRROR"
git read-tree --prefix=solidcore/ FETCH_HEAD
git checkout-index -a
git -c user.name=ci -c user.email=ci@invalid commit -q -m "pin: solidcore at the mirror tree"
test "$(git rev-parse HEAD:solidcore)" = "$TREE" || { echo "pin tree mismatch" >&2; exit 1; }
# Cargo fingerprints a path dependency by its files' mtimes, and a fresh checkout stamps them with
# the clock, so a cached build of the pin would be thrown away every run. A fixed stamp keeps it.
find solidcore -exec touch -h -d '2020-01-01 00:00:00 UTC' {} +
