#!/usr/bin/env bash
# The caller verifies the unpublished file before publishing it.
hg002_fetch() {
    local url=$1 partial=$2 tries=${FETCH_TRIES:-3} wait=${FETCH_WAIT:-} attempt
    if ! [[ "$tries" =~ ^[0-9]+$ ]] || (( 10#$tries < 1 )); then
        echo "ERROR: FETCH_TRIES must be a whole number above 0" >&2
        return 1
    fi
    if [[ -n "$wait" && ! "$wait" =~ ^[0-9]+$ ]]; then
        echo "ERROR: FETCH_WAIT must be a whole number of seconds" >&2
        return 1
    fi
    for ((attempt=1; attempt<=10#$tries; attempt++)); do
        if curl --fail --location --continue-at - --output "$partial" "$url"; then
            return 0
        fi
        if (( attempt < 10#$tries )); then
            sleep "${wait:-$((attempt * 5))}"
        fi
    done
    echo "ERROR: Download failed after $tries attempts: $url" >&2
    return 1
}
