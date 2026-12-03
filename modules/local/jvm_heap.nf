/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    jvmXmx: the Java heap for a JVM in a task's container
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The rule of scripts/lib/jvm-heap.sh (read it for the why): at most 75%
    of the task's memory, less 256 MiB for what the JVM needs outside its
    heap; the rest holds native memory, child processes and the page cache,
    which the container's limit also counts. jvmXmx(task.memory) gives the
    -Xmx flag (-Xmx<N>m: 1280m at 2 GB, 5888m at 8 GB, 24320m at 32 GB) plus
    -XX:+ExitOnOutOfMemoryError so a Java heap OOM exits 3 and Nextflow
    retries the task with double memory.
    Under 1 GB the task stops with an error naming its memory: no Java tool
    here runs in a heap that small. tests/test_jvm_heap.sh renders every
    module that calls this with the pinned Nextflow and checks its heap
    against the Bash rule at caps from 512 MB to 64 GB.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def jvmXmx(mem) {
    if (mem == null) {
        error "a Java tool needs a memory limit for its task: set memory for the process"
    }
    def mib = mem.toMega()
    if (mib < 1024) {
        error "a ${mib} MiB task is too small for a Java tool: it needs at least 1024 MiB (a 512 MiB heap). Give the step more memory."
    }
    return "-Xmx${(mib * 75).intdiv(100) - 256}m -XX:+ExitOnOutOfMemoryError"
}
