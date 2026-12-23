# stratum build rules. Tidy by default: no stale targets left behind.
set shell := ["bash", "-uc"]

# release-matrix suffix for `just release`; defaults to the host arch and can
# be overridden per invocation: just release ARCH=x86_64-apple-darwin
ARCH := env_var_or_default("ARCH", arch())

# fast inner loop
check:
    cargo check --workspace --all-targets

test:
    cargo test --workspace

# live-network tests (the S3 GLO-30 reference patch), kept out of `just test`
# so the offline gate stays green; run before every release
test-net:
    cargo test --release -p stratum-data -- --ignored

# release build into a task-scoped dir; CI-less releases are built here and uploaded with gh
build:
    CARGO_TARGET_DIR=target cargo build --release --workspace

# remove every build artifact (server discipline: never leave 5 GiB of target/)
tidy:
    rm -rf target out cache
    cargo clean 2>/dev/null || true

# run the end-to-end vertical slice and print artifact hashes
demo:
    CARGO_TARGET_DIR=target cargo run --release -p stratum-cli -- demo --out out/demo

# rebuild the wasm browser viewer glue into web/
web:
    cargo build -p stratum-web --release --target wasm32-unknown-unknown
    wasm-bindgen target/wasm32-unknown-unknown/release/stratum_web.wasm --out-dir web --target web

# native egui window over a bundle
gui:
    CARGO_TARGET_DIR=target cargo build --release -p stratum-gui

# headless orthographic globe png from a bundle
globe DIR:
    CARGO_TARGET_DIR=target cargo run --release -p stratum-cli -- globe {{DIR}} --out globe.png

# static server for the wasm viewer over a bundle
serve DIR:
    CARGO_TARGET_DIR=target cargo run --release -p stratum-cli -- serve {{DIR}} --web web

# no-CI pipeline. There are no CI minutes, so this is the release gate and it
# is run by hand on BOTH machines (the build server and the Mac): release build
# + full test suite + the end-to-end demo + receipt verification.
ci:
    CARGO_TARGET_DIR=target cargo build --release --workspace
    CARGO_TARGET_DIR=target cargo test --release --workspace
    CARGO_TARGET_DIR=target cargo run --release -p stratum-cli -- demo --out out/demo
    CARGO_TARGET_DIR=target cargo run --release -p stratum-cli -- verify out/demo

# build the release matrix on this machine and hash every binary into dist/.
# linux-aarch64 cross-compiles here (needs the aarch64-linux-gnu linker); the
# mac targets must be built on a Mac (Homebrew rust is host-arch only). The
# mac-x86_64 target is a documented gap (no rustup to add the x86_64 std).
release:
    mkdir -p dist
    cargo build --release -p stratum-cli
    cp target/release/stratum dist/stratum-{{ARCH}}
    shasum -a 256 dist/stratum-{{ARCH}} >> dist/SHA256SUMS.txt