#!/usr/bin/env bash
# Real Nextflow with small Docker tasks and a disposable output directory.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
work=$(mktemp -d)
trap 'rc=$?; if [ "$rc" -ne 0 ] && [ -f "${launch:-}/.nextflow.log" ]; then
    grep -E "TaskHandler|Session aborted|ERROR|Caused by:" "$launch/.nextflow.log" | tail -20 || true
fi; rm -rf "$work"' EXIT
checkout="$work/checkout"
mkdir -p "$checkout/scripts/lib" "$checkout/bin"
cp "$REPO"/scripts/run-all.sh "$REPO"/scripts/cyrius-constraints.txt "$checkout/scripts/"
cp "$REPO"/scripts/lib/* "$checkout/scripts/lib/"
cp "$REPO"/versions.env "$checkout/"
ln -s "$REPO/assets" "$checkout/assets"
printf 'echo "report called"\n' > "$checkout/scripts/24-html-report.sh"
# run-all.sh may publish the report run through scripts/publish-run.sh; like
# the report steps, publication is stubbed here.
printf 'exit 0\n' > "$checkout/scripts/publish-run.sh"
touch "$checkout/bin/write_manifest.sh" "$checkout/scripts/generate-report.sh" "$checkout/scripts/ownhealth-facts.sh"

# The task image is the runtime image from versions.env.
og_image=$(sed -n 's/^OG_IMAGE="\(.*\)".*/\1/p' "$REPO/versions.env")
[ -n "$og_image" ] || { echo 'versions.env has no OG_IMAGE.' >&2; exit 1; }
cat > "$checkout/nextflow.config" <<CONFIG
profiles {
    docker {
        docker.enabled = true
        process.container = '$og_image'
    }
}
process {
    withName: HOST_HOLD { container = null }
}
executor.dumpInterval = '1 sec'
process.errorStrategy = 'finish'
workflow.failOnIgnore = true
CONFIG
cat > "$checkout/main.nf" <<'PIPELINE'
params.mode = 'healthy'
params.outdir = '.'
params.publish_dir_mode = 'copy'
params.copy_bytes = 0
params.case_sample = 'sample'
params.max_time = '12 sec'

process HOLD_TASK {
    errorStrategy {
        if (params.mode == 'queued') return 'ignore'
        task.exitStatus in [143,137,104,134,139,247] ? 'retry' : 'finish'
    }
    maxRetries 1

    script:
    '''
    touch held-started
    sleep 60
    touch held-finished
    '''
}
process HOST_HOLD {
    script:
    '''
    touch host-started
    sleep 120
    touch host-finished
    '''
}
process QUEUED {
    input:
    val started

    script:
    '''
    touch queued-finished
    '''
}
process COPY_FILE {
    publishDir params.outdir + '/' + params.case_sample + '/published', mode: params.publish_dir_mode

    output:
    path 'result.txt'

    script:
    def bytes = params.copy_bytes.toString().toLong()
    if (bytes) {
        """
        fallocate -l ${bytes} result.txt
        printf 'synthetic tail\\n' | dd status=none of=result.txt bs=1 seek=${bytes - 64} conv=notrunc
        """
    }
    else {
        '''
        printf '%s\\n' first second > result.txt
        '''
    }
}
process LONG_TASK {
    script:
    '''
    sleep 22
    touch long-finished
    '''
}
process ADVANCE {
    maxForks 1
    tag "$n"

    input:
    val n

    script:
    '''
    sleep 5
    '''
}
workflow {
    log.debug "OwnGenome max_time milliseconds: ${nextflow.util.Duration.of(params.max_time.toString()).toMillis()}"
    if (params.mode == 'held') {
        HOLD_TASK()
        COPY_FILE()
    }
    else if (params.mode == 'queued') {
        HOLD_TASK()
        QUEUED(channel.of(true).map { Thread.sleep(3000); true })
    }
    else if (params.mode == 'stalled-driver') {
        Thread.sleep(120000)
    }
    else if (params.mode == 'idle-ticks') {
        // Simulate the periodic CPU usage of an idle real JVM within a short test.
        groovy.util.Eval.me('destination', params.outdir, '''
            def ticks = new File(destination, 'cpu-ticks')
            def clock = java.lang.management.ManagementFactory.threadMXBean
            32.times {
                Thread.sleep(2000)
                long until = clock.currentThreadCpuTime + 1100000000L
                while (clock.currentThreadCpuTime < until) { }
                ticks << 'tick' << System.lineSeparator()
            }
            Thread.sleep(120000)
        ''')
    }
    else if (params.mode == 'held-host') {
        HOST_HOLD()
    }
    else if (params.mode == 'extended-limit') {
        LONG_TASK()
    }
    else if (params.mode == 'publish') {
        COPY_FILE()
    }
    else {
        ADVANCE(channel.of(1, 2, 3))
    }
    def run = workflow
    def status = file("${workflow.launchDir}/process_status.tsv")
    run.onComplete {
        status.text = 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\n' +
            run.stats.processes.collect { p ->
                "${p.name}\t${p.succeeded}\t${p.cached + p.stored}\t${p.failed - p.ignored - p.retries}\t${p.ignored}\t${p.pending + p.submitted + p.running + p.aborted}\n"
            }.join('')
    }
}
PIPELINE

export INPUT=vcf SKIP_VALIDATION=true TOOLS=roh
export EH_CATALOG="$work/no-catalog" NXF_ANSI_LOG=false
unset NXF_LOG_FILE NXF_WORK OWNGENOME_LIVE_URL
test "$#" -gt 0 || set -- held healthy queued stalled-driver held-host idle-ticks extended-limit sibling-sample original-input late-kill

assert_blocked() {
    local sample=$1 report
    if ! grep -Fq 'without -resume' "$GENOME_DIR/$sample/.owngenome-incomplete"; then
        echo "The interrupted sample $sample has no incomplete-output marker." >&2
        return 1
    fi
    test ! -f "$GENOME_DIR/$sample/logs/24-html-report.log"
    for report in 24-html-report.sh generate-report.sh ownhealth-facts.sh; do
        if "$REPO/scripts/$report" "$sample" > "$work/$report.log" 2>&1 ||
            ! grep -Fq 'without -resume' "$work/$report.log"; then
            echo "$report did not refuse the incomplete sample" >&2
            exit 1
        fi
    done
}
sha_file() { sha256sum < "$1" | cut -d ' ' -f 1; }
for mode in "$@"; do
    export GENOME_DIR="$work/genome-$mode"
    sample="$mode"
    [ "$mode" != sibling-sample ] || sample=s2
    launch="$GENOME_DIR/$sample/nextflow"
    taskwork="$work/work-$mode"
    mkdir -p "$GENOME_DIR/$sample/vcf" "$launch"
    touch "$GENOME_DIR/$sample/vcf/$sample.vcf.gz"{,.tbi}
    printf 'Jan-01 00:00:00.000 [Task submitter] INFO nextflow.Session - [12/345678] Submitted process > OLD_TASK\n' > "$launch/.nextflow.log"
    args=(--publish_dir_mode copy --case_sample "$sample" -w "$taskwork")
    published="$GENOME_DIR/$sample/published/result.txt"
    pipeline_mode="$mode"
    input_mode=vcf
    # These overrides shorten real task time limits without asking the watchdog
    # to stop any task before the time requested in --max_time.
    export OWNGENOME_STALL_GRACE_SECONDS=3
    case "$mode" in
        queued)
            printf 'executor.cpus = 1\n' > "$work/queue.config"
            args+=(-c "$work/queue.config") ;;
        large|late-kill|interrupt-publish)
            pipeline_mode=publish
            [ "$mode" != large ] || pipeline_mode=held
            args+=(--copy_bytes 3221225472 --max_time '180 sec') ;;
        stalled-driver)
            mkdir -p "${published%/*}"
            printf 'first\n' > "$published" ;;
        extended-limit)
            printf '{"max_time":"35 seconds"}\n' > "$work/long-params.json"
            args+=(-params-file "$work/long-params.json") ;;
        original-input)
            pipeline_mode=publish
            input_mode=auto
            # The last run used the original VCF. Plant an indexed BAM that
            # could otherwise outrank it after Nextflow records task success.
            mkdir -p "$GENOME_DIR/$sample/aligned"
            touch "$GENOME_DIR/$sample/aligned/${sample}_sorted.bam"{,.bai}
            printf 'sample,fastq_1,fastq_2,bam,bam_index,vcf,vcf_index,sex\n%s,,,,,%s,%s,female\n' \
                "$sample" "$GENOME_DIR/$sample/vcf/$sample.vcf.gz" "$GENOME_DIR/$sample/vcf/$sample.vcf.gz.tbi" > "$launch/samplesheet.csv"
            printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\n' > "$launch/process_status.tsv"
            # A child shell keeps the library's top-level settings out of this test.
            bash -euo pipefail -c '. "$1/scripts/lib/common.sh"; mark_incomplete_pipeline_outputs "$2" "$3" interrupted' \
                _ "$checkout" "$GENOME_DIR" "$sample" ;;
        sibling-sample)
            pipeline_mode=publish
            # A child shell keeps the library's top-level settings out of this test.
            bash -euo pipefail -c '. "$1/scripts/lib/common.sh"; mark_incomplete_pipeline_outputs "$2" "$3" interrupted' \
                _ "$checkout" "$GENOME_DIR" s1 ;;
    esac
    case "$mode" in
        held|queued|healthy) args+=(--max_time '9 sec');;
    esac
    rc=0
    if [[ "$mode" = large || "$mode" = late-kill || "$mode" = interrupt-publish ]]; then
        # Intervene when a native copy is in flight. Other cases exercise the timer.
        "$checkout/scripts/run-all.sh" "$sample" female --mode "$pipeline_mode" "${args[@]}" > "$work/$mode.log" 2>&1 &
        launcher=$!
        deadline=$((SECONDS + 45))
        partial=0 threshold=0
        [ "$mode" != late-kill ] || threshold=1073741824
        while kill -0 "$launcher" 2>/dev/null && (( SECONDS < deadline )); do
            partial=$(stat -c %s "$published" 2>/dev/null || printf 0)
            (( partial > threshold && partial < 3221225472 )) && break
            sleep 0.01
        done
        if (( partial > threshold && partial < 3221225472 )); then
            printf 'Observed %s of 3221225472 bytes before %s.\n' "$partial" "$mode"
            if [ "$mode" = late-kill ]; then
                driver=$(ps -o pid=,comm= --ppid "$launcher" | awk '$2 == "java" { print $1 }')
                [[ "$driver" =~ ^[0-9]+$ ]] && kill -KILL "$driver"
            elif [ "$mode" = interrupt-publish ]; then
                kill -TERM "$launcher"
            else
                runtime=$(find "$launch" -maxdepth 1 -type d -name '.watchdog.*' -print -quit)
                hash=$(awk '/Submitted process > HOLD_TASK$/ {sub(/^.*\[/, ""); sub(/\].*$/, ""); hash=$0} END {print hash}' "$launch/.nextflow.log")
                # shellcheck source=scripts/lib/nextflow-watchdog.sh
                . "$checkout/scripts/lib/nextflow-watchdog.sh"
                if [ -z "$runtime" ] || [ -z "$hash" ] || ! nextflow_task_container "${runtime##*.}-$launcher" "$runtime" "$hash" >> "$work/$mode.log" 2>&1; then
                    wait "$launcher" || true
                    echo 'The task cancellation did not reach the held container.' >&2
                    exit 1
                fi
            fi
        else
            wait "$launcher" || true
            echo 'No partial native copy was observed.' >&2
            exit 1
        fi
        wait "$launcher" || rc=$?
    else
        INPUT="$input_mode" timeout --preserve-status -k 8 65 "$checkout/scripts/run-all.sh" "$sample" female \
            --mode "$pipeline_mode" "${args[@]}" > "$work/$mode.log" 2>&1 || rc=$?
    fi
    tail -24 "$work/$mode.log"
    printf '%s launcher exit %s\n' "$mode" "$rc"
    case "$mode" in
        held|queued|large)
            if [ "$mode" != large ]; then grep -Eq 'ERROR: Nextflow made no task progress .*HOLD_TASK' "$work/$mode.log"; fi
            if grep -q 'Session aborted -- Cause: SIGTERM' "$launch/.nextflow.log" ||
                ! grep -Eq 'HOLD_TASK.*(terminated with an error|failed)' "$work/$mode.log"; then
                echo "$mode regression: the task did not fail through the engine with the driver alive" >&2
                exit 1
            fi
            test "$rc" -eq 124
            if grep -q 'Execution is retried' "$work/$mode.log" ||
                ! grep -Fq 'Nextflow exited with status 1 after task cancellation.' "$work/$mode.log"; then
                grep -F "Execution is retried" "$work/$mode.log" || true
                echo "$mode regression: Nextflow did not apply its normal policy for a task timeout" >&2
                exit 1
            fi
            test -n "$(find "$taskwork" -name held-started -print -quit)"
            test -z "$(find "$taskwork" -name held-finished -print -quit)"
            test ! -e "$GENOME_DIR/$sample/.owngenome-incomplete"
            grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
            if [ "$mode" = queued ]; then
                grep -Fq 'tasks in the submission queue: 1' "$launch/.nextflow.log"
                diagnostic=$(grep -m1 'Unfinished tasks:' "$work/$mode.log")
                [[ "$diagnostic" == *HOLD_TASK* && "$diagnostic" == *QUEUED* ]]
                test -n "$(find "$taskwork" -name queued-finished -print -quit)"
            else
                original=$(find "$taskwork" -type f -name result.txt -print -quit)
                if [ "$mode" = large ]; then
                    test "$(wc -c < "$original")" -eq 3221225472
                    test "$(wc -c < "$published")" -eq 3221225472
                fi
                expected=$(sha256sum < "$original" | cut -d ' ' -f 1)
                actual=$(sha256sum < "$published" | cut -d ' ' -f 1)
                test "$expected" = "$actual"
                printf '%s output bytes %s SHA-256 %s\n' "$mode" "$(wc -c < "$original")" "$actual"
            fi
            echo "$mode control passed (launcher exit $rc)." ;;
        stalled-driver|idle-ticks|held-host)
            if [ "$mode" = idle-ticks ] && [ -f "$GENOME_DIR/cpu-ticks" ]; then
                ticks=$(wc -l < "$GENOME_DIR/cpu-ticks")
                (( ticks >= 2 ))
                printf 'Idle workflow reached %s CPU ticks without a task event.\n' "$ticks"
            fi
            test "$rc" -eq 124
            assert_blocked "$sample"
            if [ "$mode" = held-host ]; then
                grep -Fq 'Unfinished tasks: HOST_HOLD' "$work/$mode.log"
                test -n "$(find "$taskwork" -name host-started -print -quit)"
                test -z "$(find "$taskwork" -name host-finished -print -quit)"
            elif [ "$mode" = idle-ticks ]; then
                grep -Fq 'Unfinished tasks: none recorded' "$work/$mode.log"
            else
                "$checkout/scripts/run-all.sh" "$sample" female --mode publish "${args[@]}" --max_time '1 hour' > "$work/recovery.log" 2>&1
                test "$(cat "$published")" = $'first\nsecond'
                test ! -e "$GENOME_DIR/$sample/.owngenome-incomplete"
                if grep -E 'nextflow run .* -resume([[:space:]]|$)' "$launch/.nextflow.log"; then echo "$mode regression: the recovery run used -resume" >&2; exit 1; fi
                grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
            fi
            echo "$mode fallback control passed (launcher exit $rc)." ;;
        late-kill|interrupt-publish)
            if [ "$mode" = late-kill ]; then test "$rc" -eq 137; else test "$rc" -eq 143; fi
            before=$(stat -c %s "$published")
            original=$(find "$taskwork" -type f -name result.txt -print -quit)
            (( before >= threshold && before < 3221225472 ))
            test "$(sha_file "$published")" != "$(sha_file "$original")"
            printf '%s left %s of 3221225472 bytes before recovery.\n' "$mode" "$before"
            assert_blocked "$sample"
            "$checkout/scripts/run-all.sh" "$sample" female --mode publish "${args[@]}" > "$work/recovery.log" 2>&1
            test ! -e "$GENOME_DIR/$sample/.owngenome-incomplete"
            if grep -E 'nextflow run .* -resume([[:space:]]|$)' "$launch/.nextflow.log"; then echo "$mode regression: the recovery run used -resume" >&2; exit 1; fi
            test "$(stat -c %s "$published")" -eq 3221225472
            test "$(sha_file "$published")" = "$(sha_file "$original")"
            grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
            echo "$mode fenced $before bytes and restored SHA-256 $(sha_file "$original") on a fresh run." ;;
        extended-limit)
            test "$rc" -eq 0
            test -n "$(find "$taskwork" -name long-finished -print -quit)"
            if grep -Fq 'ERROR: Nextflow made no task progress' "$work/$mode.log"; then echo "$mode regression: the watchdog reported a stall" >&2; exit 1; fi
            echo 'The resolved 35-second task limit protected a healthy 22-second task.' ;;
        sibling-sample)
            test "$rc" -eq 0
            assert_blocked s1
            grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log"
            echo 's1 remained fenced while s2 ran and produced its report.' ;;
        publish)
            test "$rc" -eq 0
            sha256sum < "$published"
            grep -Fxq 'report called' "$GENOME_DIR/$sample/logs/24-html-report.log" ;;
        original-input)
            test "$rc" -eq 0
            grep -Fq 'Starting from the existing VCF: reusing variant calls' "$work/$mode.log"
            test ! -e "$GENOME_DIR/$sample/.owngenome-incomplete"
            echo 'Fresh recovery kept the original input and ignored a newly published candidate.' ;;
        healthy)
            test "$rc" -eq 0
            if grep -Fq 'ERROR: Nextflow made no task progress' "$work/$mode.log"; then echo "$mode regression: the watchdog reported a stall" >&2; exit 1; fi
            test "$(grep -F 'Task completed > TaskHandler' "$launch/.nextflow.log" | grep -c 'name: ADVANCE')" -eq 3
            echo 'Healthy control passed at the 12-second limit.' ;;
    esac
    rm -rf "$GENOME_DIR" "$taskwork"
done
