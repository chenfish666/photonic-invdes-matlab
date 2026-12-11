#!/bin/bash
# run_supervised.sh - supervisor for one run directory of the 3D optimisation loop.
#
# Usage
#   examples/grating_coupler/optimize/run_supervised.sh <runDir>
#   nohup setsid examples/grating_coupler/optimize/run_supervised.sh <runDir> > /dev/null 2>&1 &
#   <runDir> (relative or absolute) must exist (created by startRun, with RUN_NOTES.md added) and
#   be initialised with fd3_optMainResume('init', runDir, cfg) (see examples/grating_coupler/README.md).
#   The script changes to the repository root, derived from $0 without resolving symbolic links.
#   Running it again resumes the run.
#
# Loop
#   Before each launch: ALERT.txt exists -> exit 2; else DONE exists -> exit 0; else source
#   supervisor.conf (MAX_RESTARTS=3, BACKOFF="60 300 900"; re-read each time) and run
#     ${FD3_MATLAB:-matlab} -batch "setupPaths; fd3_optMainResume('<absolute runDir>')"
#   After exit: ALERT.txt -> exit 2; DONE -> exit 0; anything else (including exit code 0 with
#   neither file) is a failure. Failures are consecutive while the mtime of ckpt/latest.mat does
#   not advance. After MAX_RESTARTS consecutive restarts the next failure writes ALERT.txt
#   (code: restarts_exhausted) and exits 3; otherwise the script sleeps the n-th BACKOFF value
#   (the last one if there are fewer), waits for the old PID to vanish and relaunches.
#   RESTART is logged only in run_supervised.log.
#
# Exit codes
#   0  DONE exists (MATLAB is not launched while DONE is present; retune leaves DONE and STOP in place)
#   1  usage or configuration error (runDir or supervisor.conf missing or invalid)
#   2  ALERT.txt exists; MATLAB is not launched while it is present
#   3  restarts exhausted (ALERT.txt written)
#   4  another instance holds the lock, or a MATLAB from a previous instance is still alive
#      (logged only; no ALERT.txt)
#
# Files in <runDir>
#   run_supervised.log   UTC-stamped events (START, EXIT, RESTART, WAIT, ...)
#   run_supervised.out   MATLAB stdout and stderr (appended)
#   matlab.pid           PID of the current or last MATLAB
#   run_supervised.lock  single-instance lock (flock -n, fd 9). fd 9 is closed for MATLAB and for
#                        sleeps.
#
# Stopping
#   STOP file  <runDir>/STOP stops the run after the checkpoint of the current iteration; the CE
#              of the binarized design is evaluated and DONE is written (exit 0).
#   SIGTERM    to the PID in <runDir>/matlab.pid while <runDir>/ALERT.txt exists: the supervisor
#              exits 2; without ALERT.txt the kill counts as a failure and triggers a restart.
#   The script sends no signal other than kill -0 probes.
#
# MATLAB launch
#   The environment is passed to MATLAB unchanged. FD3_MATLAB, if set, replaces the matlab
#   command. Retuned options take effect at the next MATLAB launch.

if [ $# -ne 1 ] || [ -z "$1" ]; then
  echo "usage: $0 <runDir>" >&2
  exit 1
fi

# ---- make runDir absolute (before cd), then cd to the repository root
RUN=$(CDPATH= cd -- "$1" 2>/dev/null && pwd)
if [ -z "$RUN" ] || [ ! -d "$RUN" ]; then
  echo "run_supervised.sh: runDir not found: $1(cd failed)" >&2
  exit 1
fi
cd -- "$(dirname -- "$0")/../../.." || { echo "run_supervised.sh: cannot cd to the repository root" >&2; exit 1; }

LOG="$RUN/run_supervised.log"
OUT="$RUN/run_supervised.out"
PIDF="$RUN/matlab.pid"
LATEST="$RUN/ckpt/latest.mat"

utc() { date -u +%Y-%m-%dT%H:%M:%SZ; }
log() { printf '%s\t%s\n' "$(utc)" "$*" >> "$LOG"; }

# modification time of ckpt/latest.mat in ns; empty if missing
latest_mtime() { [ -e "$LATEST" ] && date -r "$LATEST" +%s%N 2>/dev/null; }

# highest ckpt_####.mat number in ckpt/, or none
max_ckpt() {
  local f b v best=""
  for f in "$RUN"/ckpt/ckpt_*.mat; do
    [ -e "$f" ] || continue
    b=${f##*/ckpt_}; b=${b%.mat}
    [[ $b =~ ^[0-9]+$ ]] || continue
    v=$((10#$b))
    if [ -z "$best" ] || [ "$v" -gt "$best" ]; then best=$v; fi
  done
  if [ -z "$best" ]; then echo none; else echo "$best"; fi
}

# last ERR line of events.log after the last START or RESUME (tabs -> two spaces); empty if none
last_err_line() {
  local ev="$RUN/events.log"
  [ -f "$ev" ] || return 0
  awk -F '\t' '$2 == "START" || $2 == "RESUME" { last = "" } $2 == "ERR" { last = $0 } END { if (last != "") { gsub(/\t/, "  ", last); print last } }' "$ev" 2>/dev/null
}

# ALERT.txt in the format of fd3_optLog('alert') (time, code, k, --- info, resume); temp file + mv
write_alert_exhausted() {
  local rc=$1 nrest=$2 tmp="$RUN/ALERT.txt.tmp$$" last_err
  last_err=$(last_err_line)
  {
    echo "time: $(utc)"
    echo "code: restarts_exhausted"
    echo "k: $(max_ckpt)"
    echo "--- info"
    echo "restarts: failed again after $nrest consecutive restarts (MAX_RESTARTS=$MAX_RESTARTS); ckpt/latest.mat did not advance"
    echo "lastExitCode: $rc"
    if [ -n "$last_err" ]; then
      printf 'lastErr: %s\n' "$last_err"
    else
      echo "lastErr: (no ERR line during these failures)"
    fi
    echo "errorOutput: run_supervised.out; ERR lines of events.log"
    echo "last lines of run_supervised.log:"
    tail -n 12 "$LOG" 2>/dev/null | sed 's/^/  /'
    echo "resume: run_supervised.sh exits 2 while this file (ALERT.txt) exists; restart command: examples/grating_coupler/optimize/run_supervised.sh $RUN"
  } > "$tmp" && mv -f "$tmp" "$RUN/ALERT.txt"
}

# ---- single instance
exec 9>"$RUN/run_supervised.lock" || { echo "run_supervised.sh: cannot open $RUN/run_supervised.lock" >&2; exit 1; }
if ! flock -n 9; then
  log "already running (run_supervised.lock held by another instance) -> exit 4"
  exit 4
fi

RUN_M=${RUN//\'/\'\'}          # for a MATLAB single-quoted string: ' -> ''

# MATLAB left alive by a killed supervisor: PID in matlab.pid runs fd3_optMainResume for this runDir
oldpid=$(cat "$PIDF" 2>/dev/null)
if [[ $oldpid =~ ^[0-9]+$ ]] && [ -r "/proc/$oldpid/cmdline" ] \
    && tr '\0' ' ' < "/proc/$oldpid/cmdline" 2>/dev/null | grep -qF -- "fd3_optMainResume('$RUN_M')"; then
  log "already running (PID $oldpid in matlab.pid is a MATLAB left by a previous run_supervised.sh and is still alive) -> exit 4"
  exit 4
fi
nrest=0                        # consecutive restarts so far
ref_mtime=$(latest_mtime)      # latest.mat mtime at script start or at the last failure
launch=0

while :; do
  # ALERT.txt and DONE are checked before every launch
  if [ -e "$RUN/ALERT.txt" ]; then
    log "ALERT exists -> MATLAB not launched, exit 2"
    exit 2
  fi
  if [ -e "$RUN/DONE" ]; then
    log "DONE exists -> MATLAB not launched, exit 0"
    exit 0
  fi

  # supervisor.conf is re-read every time
  if [ ! -f "$RUN/supervisor.conf" ]; then
    log "supervisor.conf missing -> exit 1"
    echo "run_supervised.sh: $RUN/supervisor.conf not found" >&2
    exit 1
  fi
  MAX_RESTARTS=""; BACKOFF=""
  # shellcheck disable=SC1090,SC1091
  source "$RUN/supervisor.conf"
  if ! [[ $MAX_RESTARTS =~ ^[0-9]+$ ]] || ! [[ $BACKOFF =~ ^[0-9.]+([[:space:]]+[0-9.]+)*$ ]]; then
    log "supervisor.conf invalid (MAX_RESTARTS='$MAX_RESTARTS' BACKOFF='$BACKOFF')-> exit 1"
    echo "run_supervised.sh: $RUN/supervisor.conf must set MAX_RESTARTS=<non-negative integer> and BACKOFF=\"<s> <s> ...\"" >&2
    exit 1
  fi

  launch=$((launch + 1))
  # shellcheck disable=SC2086
  ${FD3_MATLAB:-matlab} -batch "setupPaths; fd3_optMainResume('$RUN_M')" >> "$OUT" 2>&1 < /dev/null 9>&- &
  pid=$!
  echo "$pid" > "$PIDF"
  log "START launch=$launch pid=$pid cmd=${FD3_MATLAB:-matlab} MAX_RESTARTS=$MAX_RESTARTS BACKOFF=\"$BACKOFF\""
  wait "$pid"
  rc=$?
  log "EXIT pid=$pid rc=$rc"

  if [ -e "$RUN/ALERT.txt" ]; then
    log "ALERT exists (after MATLAB exit) -> exit 2"
    exit 2
  fi
  if [ -e "$RUN/DONE" ]; then
    log "DONE exists (after MATLAB exit) -> exit 0"
    exit 0
  fi

  # ---- failure
  if [ "$rc" -eq 0 ]; then
    log "exit0_without_done (exit code 0 but neither DONE nor ALERT.txt; treated as failure)"
  fi
  cur_mtime=$(latest_mtime)
  if [ -n "$cur_mtime" ] && { [ -z "$ref_mtime" ] || [ "$cur_mtime" -gt "$ref_mtime" ]; }; then
    if [ "$nrest" -gt 0 ]; then log "ckpt/latest.mat advanced -> consecutive restart count reset (was $nrest)"; fi
    nrest=0
  fi
  ref_mtime=$cur_mtime

  if [ "$nrest" -ge "$MAX_RESTARTS" ]; then
    log "restarts_exhausted ($nrest consecutive restarts, MAX_RESTARTS=$MAX_RESTARTS; last exit code $rc) -> write ALERT.txt, exit 3"
    write_alert_exhausted "$rc" "$nrest"
    exit 3
  fi

  nrest=$((nrest + 1))
  # shellcheck disable=SC2086
  set -- $BACKOFF
  if [ "$nrest" -le $# ]; then nap=${!nrest}; else nap=${!#}; fi
  log "RESTART $nrest (consecutive; MAX_RESTARTS=$MAX_RESTARTS)rc=$rc; sleeping $nap s"
  sleep "$nap" 9>&-

  # wait up to 120 s for the old PID to vanish
  oldpid=$(cat "$PIDF" 2>/dev/null)
  if [[ $oldpid =~ ^[0-9]+$ ]]; then
    w=0
    while kill -0 "$oldpid" 2>/dev/null && [ "$w" -lt 120 ]; do
      if [ "$w" -eq 0 ]; then log "WAIT old PID $oldpid still alive, waiting"; fi
      sleep 1 9>&-; w=$((w + 1))
    done
    if kill -0 "$oldpid" 2>/dev/null; then
      log "WAIT old PID $oldpid still alive after ${w} s, continuing"
    fi
  fi
done
