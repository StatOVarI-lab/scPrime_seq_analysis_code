# Functions used by run_analysis.sh to run the tasks of one step, either on this
# machine or as job arrays on a cluster (Slurm, LSF, SGE, PBS Pro/OpenPBS, Torque).
# This file is sourced; it contains no analysis. A task is one command line. The
# same command lines run on every system, so only the place where they run differs.
#
# Settings: SCPRIME_EXECUTOR, SCPRIME_JOBS, SCPRIME_SUBMIT_ARGS,
# SCPRIME_SUBMIT_ARGS_DE, SCPRIME_MAX_ARRAY_SIZE, SCPRIME_POLL, SCPRIME_RESUME
# (described in run_analysis.sh).

ACTIVE_JOBS=""     # IDs of cluster jobs that may still be running

detect_executor() {
  if command -v sbatch >/dev/null 2>&1; then echo slurm
  elif command -v bsub >/dev/null 2>&1; then echo lsf
  elif command -v qsub >/dev/null 2>&1; then
    if command -v qconf >/dev/null 2>&1; then echo sge
    elif qsub --version 2>&1 | grep -qi pbs_version; then echo pbs
    else echo torque; fi
  else echo local; fi
}

# submit_job <name> <n> <script> <log_dir> <extra arguments>: prints the job ID.
# n = 1 gives a plain job, because some schedulers refuse arrays of size 1.
submit_job() {
  local name=$1 n=$2 script=$3 logs=$4 limit="" out args
  eval "args=($5)"     # allows quotes in the arguments, e.g. -R "rusage[mem=8000]"
  [ -z "${SCPRIME_JOBS:-}" ] || limit="%$SCPRIME_JOBS"
  case $EXECUTOR in
    slurm)
      [ "$n" -eq 1 ] || args=(--array="1-$n$limit" ${args[@]+"${args[@]}"})
      out=$(sbatch --parsable --export=ALL --ntasks=1 --cpus-per-task=1 -J "$name" \
        -o "$logs/%j.out" ${args[@]+"${args[@]}"} "$script") || return 1
      out=${out%%;*} ;;
    lsf)
      [ "$n" -eq 1 ] || name="${name}[1-$n]$limit"
      out=$(bsub -J "$name" -o "$logs/%J_%I.out" ${args[@]+"${args[@]}"} \
        /bin/bash "$script") || return 1
      out=$(printf '%s\n' "$out" | sed -n 's/^Job <\([0-9]*\)>.*/\1/p') ;;
    sge)
      if [ "$n" -gt 1 ]; then
        [ -z "$limit" ] || args=(-tc "$SCPRIME_JOBS" ${args[@]+"${args[@]}"})
        args=(-t "1-$n" ${args[@]+"${args[@]}"})
      fi
      out=$(qsub -terse -V -S /bin/bash -N "$name" -j y -o "$logs" \
        ${args[@]+"${args[@]}"} "$script") || return 1
      out=${out%%.*} ;;
    pbs|torque)
      if [ "$n" -gt 1 ]; then
        if [ "$EXECUTOR" = pbs ]; then args=(-J "1-$n$limit" ${args[@]+"${args[@]}"})
        else args=(-t "1-$n$limit" ${args[@]+"${args[@]}"}); fi
      fi
      out=$(qsub -V -S /bin/bash -N "$name" -j oe -o "$logs/" \
        ${args[@]+"${args[@]}"} "$script") || return 1 ;;
  esac
  [ -n "$out" ] || return 1
  printf '%s\n' "$out"
}

# job_active <id>: false only if the scheduler answers and no longer has the job.
# If the scheduler cannot be reached, the job counts as active.
job_active() {
  local out
  case $EXECUTOR in
    slurm)
      out=$(squeue -h -u "$(id -un)" -o %F \
        -t PENDING,RUNNING,SUSPENDED,COMPLETING,CONFIGURING 2>/dev/null) || return 0
      printf '%s\n' "$out" | awk -v id="$1" '$1 == id {f = 1} END {exit !f}' ;;
    lsf)
      out=$(bjobs -w 2>&1) || case $out in *"No unfinished job"*) return 1 ;; *) return 0 ;; esac
      printf '%s\n' "$out" | awk -v id="$1" '$1 == id {f = 1} END {exit !f}' ;;
    sge)       # jobs in an error state (E) stay in the queue but never run
      out=$(qstat -u "$(id -un)" 2>/dev/null) || return 0
      printf '%s\n' "$out" | awk -v id="$1" '$1 == id && $5 !~ /E/ {f = 1} END {exit !f}' ;;
    pbs|torque)
      if out=$(qstat "$1" 2>&1); then   # C and F: finished, but still listed
        printf '%s\n' "$out" | awk 'END {exit ($5 == "C" || $5 == "F")}'
      else
        case $out in *[Uu]nknown\ [Jj]ob*|*"has finished"*) return 1 ;; *) return 0 ;; esac
      fi ;;
  esac
}

cancel_jobs() {
  local id
  for id in $ACTIVE_JOBS; do
    case $EXECUTOR in
      slurm) scancel "$id" ;;
      lsf) bkill "$id" ;;
      *) qdel "$id" ;;
    esac >/dev/null 2>&1 || true
  done
  ACTIVE_JOBS=""
}

# Number of tasks in $dir/todo.txt that have finished, successfully or not
count_done() { ls "$1/status" | grep -c '^[0-9]*$' || true; }

run_on_cluster() {
  local name=$1 dir=$2 extra=$3 n_todo=$4 before=$5
  local size="${SCPRIME_MAX_ARRAY_SIZE:-1000}" offset=0 gone=0 last=-1 n script id v index still done_now
  mkdir -p "$dir/scheduler_logs"
  while :; do
    # Submit the next array. If the scheduler refuses because of a limit on the
    # number of jobs, try again while earlier arrays are still running.
    while [ "$offset" -lt "$n_todo" ]; do
      # The scheduler applies SCPRIME_JOBS to each array, so run one array at a time
      if [ -n "${SCPRIME_JOBS:-}" ] && [ -n "$ACTIVE_JOBS" ]; then break; fi
      n=$((n_todo - offset)); [ "$n" -le "$size" ] || n=$size
      script="$dir/job_$offset.sh"
      index=1
      if [ "$n" -gt 1 ]; then
        case $EXECUTOR in
          slurm) index='$SLURM_ARRAY_TASK_ID' ;;
          lsf) index='$LSB_JOBINDEX' ;;
          sge) index='$SGE_TASK_ID' ;;
          pbs) index='$PBS_ARRAY_INDEX' ;;
          torque) index='$PBS_ARRAYID' ;;
        esac
      fi
      {
        echo '#!/bin/bash'
        # Same R installation and settings as here, also where the scheduler
        # does not pass on the complete environment
        for v in PATH LD_LIBRARY_PATH R_HOME R_LIBS R_LIBS_USER R_LIBS_SITE MC_CORES \
                 SCPRIME_SIMULATED_PATHWAY_SCORES; do
          [ -z "${!v:-}" ] || printf 'export %s=%q\n' "$v" "${!v}"
        done
        printf 'dir=%q\n' "$dir"
        echo "k=\$(sed -n \"\$(($offset + $index))p\" \"\$dir/todo.txt\")"
        echo 'exec /bin/bash "$dir/task.sh" "$k" > "$dir/logs/$k.log" 2>&1'
      } > "$script"
      if id=$(submit_job "scprime_$name" "$n" "$script" "$dir/scheduler_logs" "$extra"); then
        ACTIVE_JOBS="$ACTIVE_JOBS $id"
        offset=$((offset + n)); gone=0
        echo "Submitted $EXECUTOR job $id ($n task(s))"
      elif [ -n "$ACTIVE_JOBS" ]; then
        break
      else
        echo "$EXECUTOR refused the job. Check SCPRIME_SUBMIT_ARGS, and SCPRIME_MAX_ARRAY_SIZE (now $size)." >&2
        return 1
      fi
    done

    sleep "${SCPRIME_POLL:-20}"
    done_now=$(($(count_done "$dir") - before))
    if [ "$done_now" -ne "$last" ]; then echo "  $done_now of $n_todo task(s) finished"; last=$done_now; fi
    if [ "$done_now" -ge "$n_todo" ]; then ACTIVE_JOBS=""; return 0; fi
    if [ "$done_now" -ge "$offset" ]; then ACTIVE_JOBS=""; continue; fi

    still=""
    for id in $ACTIVE_JOBS; do if job_active "$id"; then still="$still $id"; fi; done
    if [ -n "$still" ]; then gone=0; else gone=$((gone + 1)); fi
    # No job left but tasks without exit status: allow for slow file systems, then stop
    if [ "$gone" -ge 3 ]; then
      cancel_jobs
      [ "$offset" -lt "$n_todo" ] || return 0
    fi
  done
}

# run_tasks <name> [<submit arguments>]: runs the tasks in the file $TASKS
# (one command per line) and returns when all have finished. Fails if any failed.
run_tasks() {
  local name=$1 extra="${2:-${SCPRIME_SUBMIT_ARGS:-}}" dir="$OUT/jobs/$1"
  local k cmd n_todo n_failed=0 before
  mkdir -p "$dir/status" "$dir/logs"
  cp "$TASKS" "$dir/tasks.txt"

  # Runs task k and records its exit status together with the command
  cat > "$dir/task.sh" <<TASK
#!/bin/bash
cd $(printf %q "$PWD") || exit 1
dir=$(printf %q "$dir")
cmd=\$(sed -n "\${1}p" "\$dir/tasks.txt")
/bin/bash -c "\$cmd"
rc=\$?
printf '%s %s\n' "\$rc" "\$cmd" > "\$dir/status/tmp.\$1" && mv "\$dir/status/tmp.\$1" "\$dir/status/\$1"
exit \$rc
TASK

  # Tasks to run: all, or with SCPRIME_RESUME=1 those without a recorded success
  k=0
  while IFS= read -r cmd; do
    k=$((k + 1))
    if [ "${RESUME:-0}" = 1 ] && [ "$(cat "$dir/status/$k" 2>/dev/null)" = "0 $cmd" ]; then continue; fi
    rm -f "$dir/status/$k"
    echo "$k"
  done < "$dir/tasks.txt" > "$dir/todo.txt"
  n_todo=$(grep -c . "$dir/todo.txt" || true)
  if [ "$n_todo" -eq 0 ]; then echo "Already done."; return 0; fi
  RESUME=0     # later steps depend on this one, so they run completely

  # Remove leftovers of an earlier run with more tasks
  for cmd in $(ls "$dir/status"); do
    case $cmd in tmp.*) rm -f "$dir/status/$cmd" ;;
      *) [ "$cmd" -le "$k" ] || rm -f "$dir/status/$cmd" ;; esac
  done
  before=$(count_done "$dir")

  if [ "$EXECUTOR" = local ]; then
    xargs -P "${SCPRIME_JOBS:-1}" -n 1 /bin/bash "$dir/task.sh" < "$dir/todo.txt" || true
  else
    run_on_cluster "$name" "$dir" "$extra" "$n_todo" "$before" || return 1
  fi

  while IFS= read -r k; do
    cmd=$(cat "$dir/status/$k" 2>/dev/null || true)
    case $cmd in "0 "*) continue ;; esac
    n_failed=$((n_failed + 1))
    [ "$n_failed" -le 10 ] || continue
    if [ -z "$cmd" ]; then
      echo "Task $k was stopped before it finished (time or memory limit?)" >&2
    else
      echo "Task $k failed with exit status ${cmd%% *}" >&2
    fi
    echo "  $(sed -n "${k}p" "$dir/tasks.txt")" >&2
  done < "$dir/todo.txt"
  if [ "$n_failed" -gt 0 ]; then
    echo "$name: $n_failed of $n_todo task(s) failed." >&2
    [ "$EXECUTOR" = local ] || echo "Logs: $dir/logs and $dir/scheduler_logs" >&2
    echo "After fixing the cause, set SCPRIME_RESUME=1 to run only what is missing." >&2
    return 1
  fi
}
