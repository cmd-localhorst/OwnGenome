#!/usr/bin/env bash
# Exercise the PRS config writer and the CI check on synthetic Docker commands.
# Requires neither Docker nor Nextflow.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
MODULE=${1:-${REPO}/modules/local/prs/main.nf}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# The block between the markers, as bash sees it: Groovy turns \\ into \ and
# \$ into $; any other escape in the block is refused, so it cannot be misread.
# shellcheck disable=SC2016  # the dollar signs are awk's and the block's
if ! awk '
  { text = text $0 "\n" }
  END {
    begin = "# >>> outer docker flags"; end = "# <<< outer docker flags"
    b = index(text, begin)
    if (!b) { print "no '\''" begin "'\'' ... '\''" end "'\'' block in " FILENAME > "/dev/stderr"; exit 1 }
    rest = substr(text, b + length(begin))
    e = index(rest, end)
    if (!e) { print "no '\''" begin "'\'' ... '\''" end "'\'' block in " FILENAME > "/dev/stderr"; exit 1 }
    block = substr(rest, 1, e - 1)
    nl = index(block, "\n")
    block = nl ? substr(block, nl + 1) : ""
    out = ""
    for (i = 1; i <= length(block); i++) {
      c = substr(block, i, 1)
      if (c == "\\") {
        nxt = substr(block, i + 1, 1)
        if (nxt != "\\" && nxt != "$") { print "unexpected Groovy escape \\" nxt " in the block" > "/dev/stderr"; exit 1 }
        out = out nxt; i++
      } else out = out c
    }
    print out
  }' "$MODULE" > "${WORK}/block.sh"
then
  echo "FAIL: the outer docker flags block of ${MODULE} could not be read"
  exit 1
fi

CHECK="$REPO/bin/docker_run_options"
CALLER="--user $(id -u):$(id -g)"
cd "$WORK"

run_block() {
  printf 'process {\n}\n' > images.config
  DOCKER_OPTIONS_CHECK="$CHECK" OUTER_DOCKER=$1 MOUNT=$2 \
    bash -euo pipefail "$WORK/block.sh" > block.out 2> block.err
}

check() {
  local name=$1
  shift
  if "$@"; then
    echo "ok:   $name"
  else
    echo "FAIL: $name"
    cat block.err >&2
    FAILS=$((FAILS + 1))
  fi
}

config_matches() {
  run_block "$1" "$2" &&
    grep -Fxq "docker.runOptions = '--network none$3 $CALLER'" images.config
}
block_refuses() {
  local status=0
  run_block "$1" '' || status=$?
  [ "$status" -eq 2 ] && [ ! -s block.out ] &&
    [ "$(wc -l < block.err)" -eq 1 ] && grep -Fq "$2" block.err &&
    ! grep -q '^docker\.runOptions' images.config
}

check "no inherited options sets the fixed network and caller" config_matches '' '' ''
check "grouped flags, CPU shares and the sex mount survive" config_matches \
  '-it --cpu-shares 256 -u 23:42' ' -v "/w/sex:/w/sex:ro"' \
  ' -v "/w/sex:/w/sex:ro" -it --cpu-shares 256 -u 23:42'
check "new Docker options pass through" config_matches \
  '--use-api-socket=false --future=x' '' ' --use-api-socket=false --future=x'
check "quoting and an ordinary backslash survive config escaping" config_matches \
  "--label 'x=y z' --env X=a\\b" "" " --label \\'x=y z\\' --env X=a\\\\b"
check "a continued option is encoded on one config line" config_matches \
  $'-it --cpu-\\\nshares 256' '' ' -it --cpu-\\\nshares 256'

# shellcheck disable=SC2016  # the inner Bash wrapper expands this later
quoted='--label "note=$(printf ok)" -u ${UID}:${GROUPS}'
check "the quoted label substitution and inherited user both survive" config_matches \
  "$quoted" '' " $quoted"
check "here-strings pass through unchanged" config_matches \
  '--label note=ok <<< "probe input"' '' ' --label note=ok <<< "probe input"'
check "network-like option prefixes pass through" config_matches \
  '--network-alias host --netstat yes' '' ' --network-alias host --netstat yes'
check "quoted network punctuation is not a network flag" config_matches \
  "--label '--network)' --env-file <(printf %s x)" "" \
  " --label \\'--network)\\' --env-file <(printf %s x)"
check "quoted semicolon punctuation is not a network flag" config_matches \
  "--label '--network;status' --env-file <(printf %s x)" "" \
  " --label \\'--network;status\\' --env-file <(printf %s x)"

network_message='Remove network settings from docker.runOptions'
for options in '--network host' '--net host' '--network=none' '--net=host' \
               '"--network=host"' '"--net"' "--label 'note=--network=inside'" \
               '--network' '--user 23:42 --network=host'; do
  check "refuses raw network text in $options" block_refuses "$options" "$network_message"
done
check "continued command substitution still refuses the network flag" block_refuses \
  $'--label note=$\\\n(printf %s x) --net=host -it' "$network_message"
check "continued input process substitution still refuses the network flag" block_refuses \
  $'--env-file <\\\n(printf %s x) --net=host -it' "$network_message"
check "continued output process substitution still refuses the network flag" block_refuses \
  $'--label log=>\\\n(cat) --net=host -it' "$network_message"

check "inline comment is refused before the caller flag can be swallowed" block_refuses \
  '--label note=ok # comment' 'Remove any #'
check "even quoted hash characters are refused by the raw check" block_refuses \
  '--label "note=#literal"' 'Remove any #'
check "an odd trailing backslash run is refused" block_refuses \
  "--label note=ok\\\\\\" 'Remove the trailing backslash'
check "an even trailing backslash run is preserved" config_matches \
  "--label note=ok\\\\" '' " --label note=ok\\\\\\\\"

unknown_subcommand_loud() {
  local status=0
  "$CHECK" filter '--network bridge' > block.out 2> block.err || status=$?
  [ "$status" -eq 2 ] && [ ! -s block.out ] &&
    grep -Fq "Unknown docker_run_options subcommand 'filter'" block.err
}
check "unknown subcommand fails loudly with a message" unknown_subcommand_loud

# Run the exact CI block against wrappers with ordinary and unsafe source.
awk '
  /^      - name: Check the stub containers/ {found=1; next}
  found && /^        run: \|/ {body=1; next}
  body && /^[[:space:]]*$/ {exit}
  body {print substr($0,11)}
' "$REPO/.github/workflows/nextflow.yml" > "$WORK/stub-check.sh"
test -s "$WORK/stub-check.sh"
export RUNNER_TEMP="$WORK/runner"
wrapper() {
  mkdir -p "$RUNNER_TEMP/test-work/$1"
  printf '### name: "WORKFLOW:%s (test)"\n  %s\n' "$1" "$2" \
    > "$RUNNER_TEMP/test-work/$1/.command.run"
}
# Model the create, inspect and remove calls without requiring a Docker daemon.
mkdir "$WORK/docker-bin"
export STUB_DOCKER_STATE="$WORK/docker-state"
cat > "$WORK/docker-bin/docker" <<'DOCKER'
#!/usr/bin/env bash
set -euo pipefail
case "$1" in
  create)
    [ "$2" = --pull=never ] && [ ! -e "$STUB_DOCKER_STATE" ] || exit 2
    shift 2
    user=
    while [ "$#" -gt 0 ]; do
      case "$1" in
        --user) user=$2; shift 2 ;;
        --network) [ "$2" = none ]; shift 2 ;;
        --label) [ "$2" = note=ok ]; shift 2 ;;
        *) break ;;
      esac
    done
    [ "$#" -eq 1 ] && [ "$1" = alpine ] || exit 2
    printf '%s\n' "$user" > "$STUB_DOCKER_STATE"
    echo stub-container
    ;;
  inspect)
    [ "$2" = -f ] && [ "$3" = '{{.Config.User}}' ] && [ "$4" = stub-container ] || exit 2
    cat "$STUB_DOCKER_STATE"
    ;;
  rm)
    [ "$2" = -v ] && [ "$3" = stub-container ] || exit 2
    rm "$STUB_DOCKER_STATE"
    ;;
  *) exit 2 ;;
esac
DOCKER
chmod +x "$WORK/docker-bin/docker"
stub_guard() {
  local status=0
  (cd "$REPO" && PATH="$WORK/docker-bin:$PATH" bash "$WORK/stub-check.sh") > "$WORK/stub.log" 2> "$WORK/stub.err" || status=$?
  [ ! -e "$STUB_DOCKER_STATE" ] || return 2
  return "$status"
}
stub_guard_quiet() {
  stub_guard && [ ! -s "$WORK/stub.err" ]
}
stub_refuses() {
  ! stub_guard && grep -Fq 'option errors: 1' "$WORK/stub.log"
}
# shellcheck disable=SC2016  # literal placeholders from Nextflow
wrapper MOSDEPTH 'docker run $(nxf_container_env) --label "note=$(printf ok)" --network none --user ${UID}:${GROUPS} alpine'
wrapper MITO_VARIANTS 'docker run --user 0:0 --network none alpine'
wrapper CNVPYTOR 'docker run --user 0:0 --network none alpine'
check "exact CI check accepts a quoted substitution and nxf_container_env cleanly" stub_guard_quiet
# shellcheck disable=SC2016
wrapper MOSDEPTH 'docker run --network none --user ${UID}:${GROUPS} alpine'"\\"
check "exact CI check refuses a trailing escape" stub_refuses
# shellcheck disable=SC2016
wrapper MOSDEPTH 'docker run --network none # --user ${UID}:${GROUPS} alpine'
check "exact CI check refuses an inline comment" stub_refuses

stub_user_refused() {
  stub_refuses && grep -Fq "effective user '$1', expected" "$WORK/stub.log"
}
wrapper MOSDEPTH 'docker run --network none --user 0:0 alpine'
check "exact CI check refuses root for MOSDEPTH" stub_user_refused 0:0
wrapper MOSDEPTH 'docker run --network none alpine'
check "exact CI check refuses a missing user for MOSDEPTH" stub_user_refused unset

echo "$FAILS failure(s)"
[ "$FAILS" -eq 0 ]
