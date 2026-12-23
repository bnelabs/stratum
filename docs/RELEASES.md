# stratum releases

stratum ships as a single `stratum` binary per platform. There are no CI
minutes, so the release matrix is built by hand on the build server and the Mac
(`just release` / `just ci`) and the binaries are uploaded with `gh`.

## Current state: v1.1.0-wip (WIP, not a full release)

The workspace version carries the `1.1.0-wip` pre-release suffix while the
sprint series lands; semver is bumped per change class (fixes = patch, new
behaviour = minor) and the suffix is dropped only when a full release is cut
with tags and the matrix below extended. Linux release binaries are built and
hashed on the build server (`just release`); the macOS leg still requires the
Mac (documented gap). No `v1.1.0` tag exists yet — the last tagged release is
v1.0.0.

## v1.0.0 release matrix

| target        | triple                       | built on                                  |
|---------------|------------------------------|-------------------------------------------|
| linux x86_64  | `x86_64-unknown-linux-gnu`   | build server (native)                     |
| linux aarch64 | `aarch64-unknown-linux-gnu`  | build server (cross, `aarch64-linux-gnu-gcc`) |
| macos aarch64 | `aarch64-apple-darwin`       | Apple M1 (native)                         |
| macos x86_64  | `x86_64-apple-darwin`        | **gap** — see below                       |

SHA-256 of each binary:

```
98d197bb3f7be520ee4f0d921ce1e6afea6ab2e8383b078ad91de73bfcd06170  stratum-linux-x86_64
5788b122bdf849d0b4ef2beede5916f122feb5659c844bd5d1779629d736fea9  stratum-linux-aarch64
6b202f96b1856e6bbe121cec8ea8d3646b9de83cff9934c371ec07deac608fc5  stratum-mac-aarch64
```

## The macos x86_64 gap

The Mac's Homebrew rust toolchain ships an aarch64-only standard library and
there is no rustup on that machine to add the `x86_64-apple-darwin` std; the
build server has no osxcross / macOS SDK to link a macOS binary. Producing a
macos-x86_64 binary therefore requires either rustup on the Mac
(`rustup target add x86_64-apple-darwin`) or an osxcross toolchain on the
server. Until one is set up this target is a documented gap rather than a
silent omission. (macos aarch64 users are unaffected; the binary is native
arm64.)

## Reproducing the matrix

```sh
# on the build server — linux x86_64 (native) and linux aarch64 (cross)
just release ARCH=x86_64-unknown-linux-gnu
CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER=aarch64-linux-gnu-gcc \
    cargo build --release -p stratum-cli --target aarch64-unknown-linux-gnu
cp target/aarch64-unknown-linux-gnu/release/stratum dist/stratum-linux-aarch64

# on the Mac — macos aarch64 (native)
just release ARCH=aarch64-apple-darwin

# hash everything
cd dist && shasum -a 256 stratum-* > SHA256SUMS.txt
```

`just ci` is the release gate (build + test + demo + `stratum verify`) and is
run by hand on both machines; see the justfile.