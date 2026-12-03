# shellcheck shell=bash

launch_nextflow() {
  local runtime=$1 run_id=$2 docker_bin=$3
  shift 3
  if [ -n "$docker_bin" ]; then
    export OWNGENOME_NEXTFLOW_RUN=$run_id OWNGENOME_DOCKER_BIN=$docker_bin OWNGENOME_DOCKER_RUN_DIR=$runtime
    export PATH="$runtime:$PATH"
  fi
  exec nextflow "$@"
}
