#!/usr/bin/env bash
# Measure one hosted benchmark pass, including the benchmark's pull and score.
set -euo pipefail

report=${1:?Usage: hg002-runner-resources.sh REPORT_DIR COMMAND [ARG ...]}
shift
work_path=${RUNNER_TEMP:?RUNNER_TEMP must name the benchmark filesystem}
summary=${GITHUB_STEP_SUMMARY:?GITHUB_STEP_SUMMARY must name the step summary}
mkdir -p "$report"
sample="$report/resource-samples.tsv"
docker_root=$(docker info --format '{{.DockerRootDir}}')

sample_resources() {
    local mem work_free docker_free
    mem=$(awk '/^MemTotal:/ {total=$2} /^MemAvailable:/ {available=$2}
        END {printf "%d\t%d\n", total, total-available}' /proc/meminfo)
    work_free=$(df -Pk "$work_path" | awk 'NR==2 {print $4}')
    docker_free=$(sudo df -Pk "$docker_root" | awk 'NR==2 {print $4}')
    printf '%s\t%s\t%s\n' "$mem" "$work_free" "$docker_free"
}

sample_resources > "$sample"
started=$SECONDS
(while sleep 2; do sample_resources >> "$sample"; done) &
sampler=$!

finish_resources() {
    kill "$sampler" 2>/dev/null || true
    wait "$sampler" 2>/dev/null || true
    sample_resources >> "$sample"
    awk -v elapsed="$((SECONDS-started))" '
        NR == 1 {work_first=work_min=$3; docker_first=docker_min=$4}
        $2 > peak {peak=$2}
        $3 < work_min {work_min=$3}
        $4 < docker_min {docker_min=$4}
        END {
            print "metric\tvalue"
            print "benchmark_elapsed_seconds\t" elapsed
            print "runner_memory_total_kib\t" $1
            print "peak_sampled_runner_memory_used_kib\t" peak
            print "work_disk_initial_free_kib\t" work_first
            print "work_disk_minimum_free_kib\t" work_min
            print "work_disk_peak_additional_use_kib\t" work_first-work_min
            print "docker_disk_initial_free_kib\t" docker_first
            print "docker_disk_minimum_free_kib\t" docker_min
            print "docker_disk_peak_additional_use_kib\t" docker_first-docker_min
        }
    ' "$sample" > "$report/resources.tsv"
    cat "$report/resources.tsv" >> "$summary"
}
trap finish_resources EXIT

/usr/bin/time -v -o "$report/time.txt" "$@"
