#!/usr/bin/env bash
# check-release.sh: the checks a release must pass before it is published.
#
#   check-release.sh tag TAG
#       TAG (vMAJOR.MINOR.PATCH) must equal "v" + the manifest version that
#       nextflow.config declares at TAG, so `nextflow run -r TAG` reports the
#       version the release is named after. The release notes are the tag's
#       CHANGELOG.md entry; scripts/ci/release-notes.sh checks and writes them.
#       The tagged tree must hold no changelog fragment (changelog.d/*.md
#       other than README.md): scripts/ci/changelog-fragments.sh join puts them
#       in the entry before the tag, so none is left out of the notes.
#
#   check-release.sh tag-sha TAG
#       Resolve the fully qualified local tag to its commit.
#
#   check-release.sh remote-tag TAG SHA
#       Check that origin still advertises that tag and its peeled commit.
#
#   check-release.sh source SHA FILE
#       Check the build artifact's recorded source SHA.
#
#   check-release.sh checks-fetch SHA REPO
#       Require the fixed release jobs in each workflow's newest main push
#       on the tagged commit, using that run's latest attempt. Print the
#       approved workflow, run ID and attempt as JSON records.
#
#   check-release.sh workflow-contract
#       Check the required job names and main-push triggers in the checkout.
#       Requires Mike Farah's yq v4.
#
#   check-release.sh accuracy SHA RUNS.JSON TAG
#       RUNS.JSON lists runs of hg002-accuracy.yml from the repository's
#       Actions API. The latest dispatch on main or TAG at SHA must have succeeded.
#
#   check-release.sh accuracy-fetch SHA REPO TAG [--with-attempt]
#       Fetch every HG002 workflow run page before selecting a run. With
#       --with-attempt, print its run ID and attempt as a tab-separated row.
#
#   check-release.sh accuracy-source REF EVENT_SHA REF_PROTECTED
#       Verify a dispatch from main or an immutable release tag on main.
#
#   check-release.sh release-source EVENT REF EVENT_SHA TAG
#       Resolve a publishing event's tag and require that GitHub's attestation
#       will use the resolved commit as its source.
#
#   check-release.sh declared
#       The working tree: nextflow.config declares exactly one manifest
#       version, of the form MAJOR.MINOR.PATCH. Guard runs this through
#       tests/test_release.sh.
#
#   check-release.sh dist DIR
#       DIR is what a release uploads: the four og binaries,
#       THIRD-PARTY-LICENSES.txt (rust/og.sh build) and SHA256SUMS. Each file
#       must be there, not empty, listed once in SHA256SUMS and match its
#       line. The licence file must list its crates and carry the notices of
#       the Rust standard library, musl, htslib and htscodecs (hts-sys's
#       htslib/LICENSE and htslib/htscodecs/LICENSE.md). Prints each file
#       with its checksum.
#
# --repo DIR runs against another git work tree (the tests plant one); the
# default is the checkout this script is in.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
if [ "${1:-}" = --repo ]; then ROOT=${2:?--repo needs a directory}; shift 2; fi
MODE=${1:-}
shift || true

die() { echo "ERROR: $*" >&2; exit 1; }
semver='^v([0-9]+)\.([0-9]+)\.([0-9]+)$'

# manifest_version: the version = '...' line inside the manifest { } block of
# nextflow.config on stdin. Exactly one, or an error.
manifest_version() {
  local v
  v=$(awk '
    /^[[:space:]]*manifest[[:space:]]*\{/ {inside = 1; next}
    inside && /^[[:space:]]*\}/ {inside = 0}
    inside && /^[[:space:]]*version[[:space:]]*=/ {
      s = $0; sub(/^[^=]*=[[:space:]]*/, "", s); sub(/[[:space:]]*(\/\/.*)?$/, "", s)
      gsub(/^["\047]|["\047]$/, "", s); print s
    }')
  [ -n "$v" ] || die "nextflow.config declares no version in its manifest block"
  [ "$(printf '%s\n' "$v" | wc -l)" -eq 1 ] || die "nextflow.config declares more than one manifest version"
  printf '%s\n' "$v"
}

tag_sha() {
  [[ "$1" =~ $semver ]] || die "the tag is not of the form vMAJOR.MINOR.PATCH"
  git -C "$ROOT" rev-parse -q --verify "refs/tags/$1^{commit}" \
    || die "tag $1 does not exist or does not point to a commit"
}

select_accuracy_run() {
  local sha=$1 tag=$2 with_attempt=$3 run id attempt
  shift 3
  run=$(jq -c --arg sha "$sha" --arg tag "$tag" '
    ".github/workflows/hg002-accuracy.yml" as $path
    | .workflow_runs
    | map(select(.head_sha == $sha and .event == "workflow_dispatch" and (
          (.head_branch == "main" and (.path == $path or .path == ($path + "@main")
            or .path == ($path + "@refs/heads/main")))
          or (.head_branch == $tag and (.path == $path or .path == ($path + "@" + $tag)))
          or ((.head_branch == $tag or .head_branch == ("refs/tags/" + $tag) or .head_branch == null)
            and .path == ($path + "@refs/tags/" + $tag))
        )))
    | max_by(.run_number)
  ' "$@") || die "could not read HG002 Accuracy workflow runs"
  [ "$run" != null ] || die "no HG002 Accuracy run for the tagged commit $sha"
  id=$(jq -er '.id | select(type == "number" and . > 0)' <<< "$run") || die "invalid HG002 Accuracy run ID"
  jq -e '.status == "completed" and .conclusion == "success"' <<< "$run" >/dev/null \
    || die "HG002 Accuracy run $id did not succeed for the tagged commit $sha"
  if [ "$with_attempt" = --with-attempt ]; then
    attempt=$(jq -er '.run_attempt | select(type == "number" and . > 0 and floor == .)' <<< "$run") \
      || die "HG002 Accuracy run $id has an invalid latest attempt"
    printf '%s\t%s\n' "$id" "$attempt"
  else
    echo "$id"
  fi
}

release_api_entries() {
  local endpoint=$1 key=$2 pages
  pages=$(gh api --paginate --slurp "$endpoint") || die "could not fetch all pages for $endpoint"
  jq -ces --arg key "$key" '
    def natural: type == "number" and . >= 0 and floor == .;
    select(length == 1) | .[0]
    | select(type == "array" and length > 0)
    | .[0].total_count as $total
    | select(($total | natural) and all(.[]; .total_count == $total
        and (.[$key] | type == "array" and length <= 100)))
    | select(all(.[:-1][]; (.[$key] | length == 100)))
    | [.[].[$key][]]
    | select(length == $total and all(.[]; .id | natural and . > 0)
        and (unique_by(.id) | length) == $total)
  ' <<< "$pages" || die "incomplete or malformed API pages for $endpoint"
}

required_push_jobs() {
  cat <<'REQUIRED'
docs.yml|build (strict)
e2e.yml|e2e
guard.yml|ci-ok
lint.yml|actionlint|data-sources|gitleaks|markdown-links|promtool|shellcheck
nextflow.yml|nextflow (pinned)|nextflow (26.10)
personal-data.yml|personal-data
REQUIRED
}

check_workflow_contract() {
  local workflow required definition
  while IFS='|' read -r workflow required; do
    definition=$(yq -o=json '.' "$ROOT/.github/workflows/$workflow") \
      || die "could not read the definition of $workflow"
    # The required jobs use literal names or one literal matrix axis. A job
    # that depends on other jobs needs an explicit aggregate condition, since
    # GitHub otherwise skips it if a dependency fails or is skipped.
    jq -er --arg required "$required" '
      def main_push:
        .on | if type == "string" then . == "push"
        elif type == "array" then index("push") != null
        elif type == "object" and has("push") then
          .push | . == null or (type == "object" and
            (keys - ["branches", "tags", "tags-ignore"] | length == 0) and
            ((.branches == null and (has("tags") or has("tags-ignore") | not)) or
             (.branches | type == "array" and index("main") != null and all(.[]; startswith("!") | not))))
        else false end;
      def eligible:
        (.if // "" | gsub("[[:space:]]"; "") | sub("^[$][{][{]"; "") | sub("[}][}]$"; "")) as $condition
        | .["runs-on"] != null and (
          ($condition == "" and (.needs == null or .needs == []))
          or $condition == "always()" or $condition == "!cancelled()");
      def names:
        (.value.name // .key) as $name
        | (.value.strategy.matrix // null) as $matrix
        | if $matrix == null then $name
          elif ($matrix | type == "object" and length == 1) then
            ($matrix | to_entries[]) as $axis
            | select($axis.key != "include" and $axis.key != "exclude" and ($axis.value | type == "array"))
            | $axis.value[] as $v
            | $name | gsub("[$][{][{][[:space:]]*matrix[.]" + $axis.key + "[[:space:]]*[}][}]"; ($v | tostring))
          else empty end;
      if main_push | not then error("the workflow must run on every main push") else . end
      | [.jobs | to_entries[] | select(.value | eligible) | names] as $names
      | ($required | split("|"))[] as $name
      | if ($names | map(select(. == $name)) | length) == 1 then "OK: \($name)"
        else error("expected one main-push job named \($name)") end
    ' <<< "$definition" || die "$workflow does not match the release workflow contract"
  done < <(required_push_jobs)
}

check_push_jobs() {
  local sha=$1 repo=$2 workflow required runs run id attempt jobs name
  # These workflows run on every main push. E2E and Docs jobs aggregate
  # their path-scoped results inside the workflow.
  while IFS='|' read -r workflow required; do
    runs=$(release_api_entries \
      "repos/$repo/actions/workflows/$workflow/runs?branch=main&event=push&head_sha=$sha&per_page=100" workflow_runs) \
      || exit 1
    jq -e 'all(.[]; (.event | type == "string") and (.head_sha | type == "string" and test("^[0-9a-f]{40}$"))
      and (has("head_branch") and (.head_branch | type == "string" or type == "null")))' <<< "$runs" >/dev/null \
      || die "$workflow returned malformed workflow runs"
    run=$(jq -ce --arg sha "$sha" '
      map(select(.head_sha == $sha and .head_branch == "main" and .event == "push")) | max_by(.id)
    ' <<< "$runs") || die "$workflow has no main push run for the tagged commit $sha"
    id=$(jq -r '.id' <<< "$run")
    jq -e --arg path ".github/workflows/$workflow" '
      .path == $path or .path == ($path + "@main") or .path == ($path + "@refs/heads/main")
    ' <<< "$run" >/dev/null || die "$workflow run $id has an unexpected workflow path"
    attempt=$(jq -er '.run_attempt | select(type == "number" and . > 0 and floor == .)' <<< "$run") \
      || die "$workflow run $id has an invalid latest attempt"
    jq -e '.status == "completed" and .conclusion == "success"' <<< "$run" >/dev/null \
      || die "$workflow main push run $id attempt $attempt did not succeed for the tagged commit $sha"

    jobs=$(release_api_entries "repos/$repo/actions/runs/$id/attempts/$attempt/jobs?per_page=100" jobs) \
      || exit 1
    jq -e --argjson id "$id" --argjson attempt "$attempt" --arg sha "$sha" '
      all(.[]; .run_id == $id and .run_attempt == $attempt and .head_sha == $sha)
    ' <<< "$jobs" >/dev/null || die "$workflow run $id returned jobs from outside attempt $attempt or $sha"

    while IFS= read -r name; do
      jq -e --arg name "$name" '
        map(select(.name == $name)) | length == 1 and .[0].status == "completed" and .[0].conclusion == "success"
      ' <<< "$jobs" >/dev/null || die "$workflow run $id attempt $attempt requires exactly one successful job '$name'"
    done < <(printf '%s\n' "$required" | tr '|' '\n')
    echo "OK: $workflow main push run $id attempt $attempt passed its required jobs" >&2
    jq -nc --arg workflow "$workflow" --argjson id "$id" --argjson attempt "$attempt" \
  '{workflow: $workflow, id: $id, attempt: $attempt}'
  done < <(required_push_jobs)
}

case "$MODE" in
  tag)
    TAG=${1:?Usage: $0 tag TAG}
    [ $# -eq 1 ] || die "tag takes one argument, TAG; the release notes come from scripts/ci/release-notes.sh"
    src=$(tag_sha "$TAG")
    declared=$(git -C "$ROOT" show "${src}:nextflow.config" | manifest_version)
    [ "v${declared}" = "$TAG" ] \
      || die "tag ${TAG} does not match the version nextflow.config declares at that commit (${declared}): bump manifest.version in a pull request, then tag the merged commit"
    echo "OK: ${TAG} matches manifest.version"
    left=$(git -C "$ROOT" ls-tree --name-only "${TAG}" changelog.d/ | grep -vxF changelog.d/README.md || true)
    [ -z "$left" ] \
      || die "${TAG} still holds changelog fragments, so its notes would leave them out: run scripts/ci/changelog-fragments.sh join in the release pull request, then tag the merged commit (${left//$'\n'/ })"
    echo "OK: no changelog fragment is left out of the ${TAG} entry"
    ;;
  tag-sha)
    [ $# -eq 1 ] || die "tag-sha takes one argument, TAG"
    tag_sha "$1"
    ;;
  remote-tag)
    [ $# -eq 2 ] && [[ "$1" =~ $semver && "$2" =~ ^[0-9a-f]{40}$ ]] \
      || die "remote-tag needs a release tag and commit SHA"
    tag_ref="refs/tags/$1"
    refs=$(git -C "$ROOT" ls-remote --exit-code origin "$tag_ref" "$tag_ref^{}") \
      || die "could not read $tag_ref from origin"
    remote_sha=$(awk -v ref="$tag_ref" '$2 == ref {tag=$1} $2 == ref "^{}" {peeled=$1}
      END {print (peeled ? peeled : tag)}' <<< "$refs")
    [ "$remote_sha" = "$2" ] || die "$tag_ref no longer points to the built commit $2"
    ;;
  source)
    [ $# -eq 2 ] && [[ "$1" =~ ^[0-9a-f]{40}$ ]] || die "source needs a commit SHA and source file"
    if [ ! -f "$2" ] || ! cmp -s "$2" <(printf '%s\n' "$1"); then
      die "release artifact source revision does not match $1"
    fi
    ;;
  checks-fetch)
    [ "$#" -eq 2 ] && [[ "$1" =~ ^[0-9a-f]{40}$ && "$2" =~ ^[a-zA-Z0-9_.-]+/[a-zA-Z0-9_.-]+$ ]] \
      || die "expected a commit SHA and repository for the required main push jobs"
    check_push_jobs "$1" "$2"
    ;;
  workflow-contract)
    [ $# -eq 0 ] || die "workflow-contract takes no arguments"
    check_workflow_contract
    ;;
  accuracy)
    SHA=${1:?Usage: $0 accuracy SHA RUNS.JSON TAG}
    RUNS=${2:?Usage: $0 accuracy SHA RUNS.JSON TAG}
    [ $# -eq 3 ] && [[ "$SHA" =~ ^[0-9a-f]{40}$ && "$3" =~ $semver ]] \
      || die "expected a commit SHA, HG002 workflow runs and release tag"
    select_accuracy_run "$SHA" "$3" "" "$RUNS"
    ;;
  accuracy-fetch)
    if ! [[ "$#" -eq 3 || ("$#" -eq 4 && "$4" == --with-attempt) ]] ||
        ! [[ "$1" =~ ^[0-9a-f]{40}$ && "$2" =~ ^[a-zA-Z0-9_.-]+/[a-zA-Z0-9_.-]+$ && "$3" =~ $semver ]]; then
      die "expected a commit SHA, repository and release tag for HG002 workflow runs"
    fi
    SHA=$1
    if ! pages=$(gh api --paginate --slurp \
      "repos/$2/actions/workflows/hg002-accuracy.yml/runs?head_sha=$SHA&event=workflow_dispatch&per_page=100"); then
      die "could not fetch all HG002 Accuracy workflow run pages"
    fi
    runs=$(jq -ces '
      def natural: type == "number" and . >= 0 and floor == .;
      def positive: natural and . > 0;
      def valid_run:
        type == "object" and (.id | positive) and (.run_number | positive)
        and (.head_sha | type == "string" and test("^[0-9a-f]{40}$"))
        and (has("head_branch") and (.head_branch | type == "string" or type == "null"))
        and (.event | type == "string")
        and (.path | type == "string") and (.status | type == "string")
        and (has("conclusion") and (.conclusion | type == "string" or type == "null"));
      select(length == 1) | .[0]
      | select(type == "array" and length > 0)
      | .[0].total_count as $total
      | select(all(.[]; type == "object" and (.total_count | natural and . == $total)
                   and (.workflow_runs | type == "array" and length <= 100 and all(.[]; valid_run))))
      | select(all(.[:-1][]; (.workflow_runs | length == 100)))
      | select(length == 1 or (.[-1].workflow_runs | length > 0))
      | [.[].workflow_runs[]]
      | select(length == $total and (unique_by(.id) | length) == $total
               and (unique_by(.run_number) | length) == $total)
      | {workflow_runs: .}
    ' <<< "$pages") || die "HG002 Accuracy workflow run pages are incomplete or malformed"
    select_accuracy_run "$SHA" "$3" "${4:-}" <<< "$runs"
    ;;
  accuracy-source)
    [ $# -eq 3 ] && [[ "$2" =~ ^[0-9a-f]{40}$ ]] || die "expected an accuracy dispatch ref, commit SHA and protection status"
    [ "$(git -C "$ROOT" rev-parse HEAD)" = "$2" ] || die "accuracy checkout does not match the event SHA"
    case "$1" in
      refs/heads/main) ;;
      refs/tags/*)
        [ "$3" = true ] || die "accuracy dispatch requires a protected release tag"
      src=$(tag_sha "${1#refs/tags/}")
        [ "$src" = "$2" ] || die "accuracy dispatch must match the peeled tag commit"
        ;;
      *) die "dispatch HG002 Accuracy from main or the release tag" ;;
    esac
    git -C "$ROOT" merge-base --is-ancestor "$2" origin/main \
      || die "accuracy dispatch commit is not on main"
    ;;
  release-source)
    [ $# -eq 4 ] || die "expected an event, ref, GitHub event SHA and release tag"
    src=$(tag_sha "$4")
    case "$1:$2" in
      "push:refs/tags/$4"|"workflow_dispatch:refs/tags/$4"|workflow_dispatch:refs/heads/main) ;;
      *) die "dispatch the release workflow from refs/tags/$4" ;;
    esac
    [ "$src" = "$3" ] || die "GitHub event SHA does not match $4; dispatch the release workflow from refs/tags/$4"
    echo "$src"
    ;;
  declared)
    declared=$(manifest_version < "${ROOT}/nextflow.config")
    [[ "v${declared}" =~ $semver ]] || die "nextflow.config declares version '${declared}', which is not MAJOR.MINOR.PATCH"
    echo "OK: declared version ${declared}"
    ;;
  dist)
    DIST=${1:?Usage: $0 dist DIR}
    sums="${DIST}/SHA256SUMS"
    [ -s "$sums" ] || die "${DIST} has no SHA256SUMS"
    for f in og-linux-x86_64 og-linux-aarch64 og-darwin-arm64 og-darwin-x86_64 THIRD-PARTY-LICENSES.txt; do
      [ -s "${DIST}/${f}" ] || die "${DIST} has no ${f}, or it is empty"
      want=$(awk -v f="$f" '$2 == f || $2 == "*" f {print $1}' "$sums")
      [ "$(printf '%s\n' "$want" | grep -c .)" -eq 1 ] || die "SHA256SUMS must list ${f} once"
      if command -v sha256sum > /dev/null 2>&1; then got=$(sha256sum "${DIST}/${f}"); else got=$(shasum -a 256 "${DIST}/${f}"); fi
      [ "${got%% *}" = "$want" ] || die "${f} does not match its SHA256SUMS line"
      echo "${want}  ${f}"
    done
    lic="${DIST}/THIRD-PARTY-LICENSES.txt"
    grep -qE '^Crates \([1-9][0-9]*\)$' "$lic" || die "THIRD-PARTY-LICENSES.txt lists no crates"
    grep -qE '^For Rust standard library: ' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry the Rust standard library's notices"
    grep -qE '^For musl libc: COPYRIGHT$' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry musl's licence"
    grep -qE '^For hts-sys [^:]+: htslib/LICENSE$' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry htslib's licence (hts-sys htslib/LICENSE)"
    grep -qE '^For hts-sys [^:]+: htslib/htscodecs/LICENSE\.md$' "$lic" || die "THIRD-PARTY-LICENSES.txt does not carry htscodecs' licence (hts-sys htslib/htscodecs/LICENSE.md)"
    echo "OK: the og binaries and THIRD-PARTY-LICENSES.txt match SHA256SUMS, and the notices of the Rust standard library, musl, htslib and htscodecs are in it"
    ;;
  *)
    die "usage: $0 [--repo DIR] {tag TAG | tag-sha TAG | remote-tag TAG SHA | source SHA FILE | checks-fetch SHA REPO | workflow-contract | accuracy SHA RUNS.JSON TAG | accuracy-fetch SHA REPO TAG [--with-attempt] | accuracy-source REF EVENT_SHA REF_PROTECTED | release-source EVENT REF EVENT_SHA TAG | declared | dist DIR}"
    ;;
esac
