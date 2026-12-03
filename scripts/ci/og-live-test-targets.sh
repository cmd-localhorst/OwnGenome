#!/usr/bin/env bash
# Print the og-live test selectors for Guard's Rust and Chrome jobs.
set -euo pipefail
export LC_ALL=C

sort_targets() {
  local rows
  rows=$(cargo metadata --locked --no-deps --format-version 1 |
    jq -er '.packages[] | select(.name == "og-live") | .targets[]
      | select(.test or .doctest)
      | [.name, .kind[0], .test, .doctest, .src_path, (."required-features" // [] | length)] | @tsv')

  local -a chrome=() rust_args=() selector
  local rust_doctests=false
  local name kind test_enabled doctest src required output
  while IFS=$'\t' read -r name kind test_enabled doctest src required; do
    case "$kind" in
      test|bin|example|bench) selector=("--$kind" "$name");;
      lib|rlib|dylib|cdylib|staticlib|proc-macro) selector=(--lib);;
      *) echo "ERROR: cannot assign og-live target $name of kind $kind" >&2; return 1;;
    esac

    # Cargo resolves features for this invocation, including features of
    # dependencies. Probe gated targets only. Successful builds are reused
    # when the job runs the test. Any other Cargo failure stops the job.
    if [ "$required" -gt 0 ]; then
      if output=$(cargo test --locked --no-run -p og-live "${selector[@]}" 2>&1); then
        :
      elif [[ "$output" == "error: target \`$name\` in package \`og-live\` requires the features: "* ]]; then
        echo "Skipping og-live target $name. $output" >&2
        continue
      else
        printf '%s\n' "$output" >&2
        return 1
      fi
    fi

    if [ "$doctest" = true ]; then rust_doctests=true; fi
    if [ "$test_enabled" != true ]; then continue; fi
    if [ "$kind" = test ]; then
      [ -f "$src" ] || { echo "ERROR: no source $src for og-live target $name" >&2; return 1; }
      if grep -qF chrome_or_skip "$src"; then
        chrome+=("$name")
        continue
      fi
    fi
    rust_args+=("${selector[@]}")
  done <<< "$rows"

  if [ "${#chrome[@]}" -eq 0 ]; then
    echo 'ERROR: no og-live integration tests call chrome_or_skip' >&2
    return 1
  fi
  echo "Chrome job: ${chrome[*]}" >&2
  echo "Rust job: ${rust_args[*]} (doctests: $rust_doctests)" >&2
  printf '%s\n' \
    "OG_LIVE_CHROME_TARGETS=${chrome[*]}" \
    "OG_LIVE_RUST_ARGS=${rust_args[*]}" \
    "OG_LIVE_DOCTESTS=$rust_doctests"
}

self_test() (
  set -e
  local fixture toolchain
  toolchain=$(rustup show active-toolchain)
  export RUSTUP_TOOLCHAIN="${toolchain%% *}"
  fixture=$(mktemp -d "${TMPDIR:-/tmp}/og-live-targets.XXXXXX")
  trap 'rm -rf "$fixture"' EXIT
  cd "$fixture"
  mkdir -p src tests helper/src
  export CARGO_TARGET_DIR="$fixture/target"
  cat > Cargo.toml <<'TOML'
[package]
name = "og-live"
version = "0.1.0"
edition = "2024"

[dependencies]
helper = { path = "helper", features = ["extra"] }

[features]
default = ["enabled"]
enabled = ["also_enabled"]
also_enabled = []
disabled = []

[[test]]
name = "alias_enabled"
required-features = ["also_enabled"]

[[test]]
name = "dependency_feature"
required-features = ["helper/extra"]

[[test]]
name = "partly_enabled"
required-features = ["enabled", "disabled"]
TOML
  cat > helper/Cargo.toml <<'TOML'
[package]
name = "helper"
version = "0.1.0"
edition = "2024"

[features]
extra = []
TOML
  : > src/lib.rs
  printf '%s\n' '#[cfg(feature = "extra")] pub fn enabled() -> bool { true }' > helper/src/lib.rs
  printf '%s\n' '#[test] fn chrome_or_skip() {}' > tests/ungated.rs
  printf '%s\n' '#[test] fn runs() { assert!(cfg!(feature = "also_enabled")); }' > tests/alias_enabled.rs
  printf '%s\n' '#[test] fn runs() { assert!(helper::enabled()); }' > tests/dependency_feature.rs
  : > tests/partly_enabled.rs
  cargo generate-lockfile --offline

  local result args name
  result=$(sort_targets)
  grep -Fxq 'OG_LIVE_CHROME_TARGETS=ungated' <<< "$result"
  grep -Fxq 'OG_LIVE_DOCTESTS=true' <<< "$result"
  args=$(sed -n 's/^OG_LIVE_RUST_ARGS=//p' <<< "$result")
  for name in alias_enabled dependency_feature; do
    [[ " $args " == *" --test $name "* ]] || { echo "Missing fixture target $name: $args" >&2; exit 1; }
  done
  [[ " $args " != *" --test partly_enabled "* ]]
  cargo test --locked --offline -p og-live --test alias_enabled --test dependency_feature
)

case "${1:-}" in
  --self-test) self_test;;
  '') sort_targets;;
  *) echo "Usage: $0 [--self-test]" >&2; exit 2;;
esac
