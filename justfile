# stratum build rules. Tidy by default: no stale targets left behind.
set shell := ["bash", "-uc"]

# fast inner loop
check:
    cargo check --workspace --all-targets

test:
    cargo test --workspace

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