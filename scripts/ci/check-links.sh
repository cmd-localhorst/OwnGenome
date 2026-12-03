#!/usr/bin/env bash
PGP_ROOT="${PGP_ROOT:-${BASH_SOURCE[0]%/*}/../..}" exec "${OG:-${BASH_SOURCE[0]%/*}/../../bin/og}" dev links "$@"
