#!/bin/bash
# run_coarse_screen.sh: prepare, freeze and optionally launch one coarse-grid (A44) screening run.
#
# Steps:
#   (0) Print nvidia-smi memory and processes, FD3_GPU_COEXIST of running GPU processes and the GPU
#       lock state.
#   (1) Choose the run directory: --rundir <dir> (must contain RUN_NOTES.md), or --new-run (startRun
#       creates a time-stamped directory and a one-line RUN_NOTES.md). A directory that is already
#       initialized is refused.
#   (2) Require <runDir>/RUN_NOTES.md and print its sha256.
#   (3) Map nvidia-smi GPU numbers (0-based) to MATLAB gpuDeviceTable indices (1-based) by UUID,
#       write COMMAND.txt, PARAMS.txt, params.mat, GIT.txt and ENV.txt if missing, then call
#       gcConfigCoarseScreen (from2d_* variants: xi0.mat is created from the 2D input file if
#       missing) and fd3_optMainResume('init', runDir, cfg).
#   (4) With --go, start run_supervised.sh in the background (FD3_GPU_COEXIST defaults to 1);
#       otherwise print the command.
#
# Environment: FD3_CTX_CACHE, optional shared Ctx cache directory (passed as ctxCacheDir).
#
# Usage (from any directory):
#   examples/grating_coupler/optimize/run_coarse_screen.sh uniform --new-run --gpu 0             prepare and freeze on GPU 0
#   examples/grating_coupler/optimize/run_coarse_screen.sh uniform --new-run --gpu 1 --go        also launch in the background
#   examples/grating_coupler/optimize/run_coarse_screen.sh fullDomain --new-run --gpu 0,1 --go   two GPUs
#   FD3_CTX_CACHE=/path/to/ctxcache examples/grating_coupler/optimize/run_coarse_screen.sh nominalOnly --new-run --gpu 0 [--go]
set -euo pipefail

usage() {
  cat >&2 <<'EOF'
Usage: examples/grating_coupler/optimize/run_coarse_screen.sh <uniform|from2d_a0|from2d_a5|nominalOnly|fullDomain|from2d_a0_wide> [--gpu <0|1|0,1>] (--rundir <dir> | --new-run) [--go]
  --gpu <list>     nvidia-smi GPU numbers, 0-based, comma-separated (e.g. 0, 1, 0,1; default 0,1)
  --rundir <dir>   use an existing directory that contains RUN_NOTES.md and is not yet initialized
  --new-run        create a time-stamped directory with startRun and a RUN_NOTES.md
  --go             after init, start examples/grating_coupler/optimize/run_supervised.sh in the background with FD3_GPU_COEXIST=${FD3_GPU_COEXIST:-1}
EOF
  exit 2
}

[ $# -ge 1 ] || usage
VARIANT="$1"
shift
case "$VARIANT" in
  uniform|from2d_a0|from2d_a5|nominalOnly|fullDomain|from2d_a0_wide) ;;
  *) echo "Error: variant must be one of uniform, from2d_a0, from2d_a5, nominalOnly, fullDomain, from2d_a0_wide; got '$VARIANT'" >&2; usage ;;
esac

SMI_GPUS="0,1"
CUSTOM_RUNDIR=""
NEW_RUN=0
GO=0
while [ $# -gt 0 ]; do
  case "$1" in
    --gpu)
      [ $# -ge 2 ] || usage
      SMI_GPUS="$2"
      shift 2
      ;;
    --rundir)
      [ $# -ge 2 ] || usage
      CUSTOM_RUNDIR="$2"
      shift 2
      ;;
    --new-run)
      NEW_RUN=1
      shift
      ;;
    --go)
      GO=1
      shift
      ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage
      ;;
  esac
done

if [ -n "$CUSTOM_RUNDIR" ] && [ "$NEW_RUN" -eq 1 ]; then
  echo "Error: --rundir and --new-run are mutually exclusive" >&2
  exit 2
fi
if ! [[ "$SMI_GPUS" =~ ^[0-9]+(,[0-9]+)*$ ]]; then
  echo "Error: bad --gpu value ('$SMI_GPUS'); expected 0-based nvidia-smi numbers, e.g. 0, 1 or 0,1" >&2
  exit 2
fi

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)" || { echo "Error: repository root above $HERE not found" >&2; exit 1; }
cd "$ROOT" || exit 1

CTX_CACHE="${FD3_CTX_CACHE:-}"
COEXIST_EFF="${FD3_GPU_COEXIST:-1}"

echo "$(date -u +%FT%TZ) run_coarse_screen.sh:repo=$ROOT;variant=$VARIANT;smi_gpus=$SMI_GPUS;--go=$GO;FD3_CTX_CACHE=${CTX_CACHE:-(unset)};FD3_GPU_COEXIST=${FD3_GPU_COEXIST:-(unset, launch default 1)}"

[ -f setupPaths.m ] && [ -f examples/grating_coupler/optimize/gcConfigCoarseScreen.m ] || {
  echo "Error: $ROOT is not the repository root or lacks examples/grating_coupler/optimize/gcConfigCoarseScreen.m" >&2
  exit 1
}

# ---- (0) GPU and lock status
echo "$(date -u +%FT%TZ) (0) nvidia-smi and GPU lock status:"
if command -v nvidia-smi >/dev/null 2>&1; then
  nvidia-smi --query-gpu=index,name,uuid,memory.used,memory.total,utilization.gpu --format=csv || echo "Warning: nvidia-smi --query-gpu failed"
  APPS="$(nvidia-smi --query-compute-apps=gpu_uuid,pid,process_name,used_memory --format=csv,noheader 2>/dev/null || true)"
  if [ -n "$APPS" ]; then
    printf '%s\n' "$APPS"
    while IFS=',' read -r guuid apid aname amem; do
      apid="$(echo "$apid" | tr -d ' ')"
      if [[ "$apid" =~ ^[0-9]+$ ]] && [ -r "/proc/$apid/environ" ]; then
        coex="$(tr '\0' '\n' < "/proc/$apid/environ" 2>/dev/null | grep '^FD3_GPU_COEXIST=' || echo 'FD3_GPU_COEXIST=(unset)')"
        echo "  PID $apid ($guuid,$aname,$amem): $coex"
      fi
    done <<< "$APPS"
  else
    echo "  (no GPU compute processes)"
  fi
else
  echo "Warning: nvidia-smi not found"
fi
LOCKDIR="$HOME/.fd3_gpulocks"
if [ -d "$LOCKDIR" ]; then
  for gidx in 0 1; do
    lf="$LOCKDIR/gpu${gidx}.lock"
    if [ -e "$lf" ]; then
      if flock -n "$lf" true 2>/dev/null; then
        echo "  lock $lf: FREE"
      else
        echo "  lock $lf: HELD"
      fi
    else
      echo "  lock $lf: FREE (not yet created)"
    fi
  done
fi

# ---- (1) Choose the run directory
RUNNAME="coarse44-${VARIANT}"
DESC="Coarse-grid A44 screening (${VARIANT}, smi_gpu=${SMI_GPUS})"
if [ "$NEW_RUN" -eq 1 ]; then
  RC=0
  OUT1="$(matlab -batch "setupPaths; maxNumCompThreads(8); runDir = startRun('${RUNNAME}', '${DESC}'); disp(runDir); diary off" 2>&1)" || RC=$?
  printf '%s\n' "$OUT1"
  [ "$RC" -eq 0 ] || { echo "Error: (1) startRun MATLAB exit status $RC" >&2; exit 1; }
  RUNDIR="$(printf '%s\n' "$OUT1" | grep -E "^/.*/runs/[0-9]{8}-[0-9]{6}-${RUNNAME}\$" | tail -n 1)" || true
  [ -n "$RUNDIR" ] && [ -d "$RUNDIR" ] || { echo "Error: (1) run directory not found in startRun output" >&2; exit 1; }
  printf '%s\n' "Coarse-grid screening run, variant ${VARIANT}." > "$RUNDIR/RUN_NOTES.md"
else
  if [ -n "$CUSTOM_RUNDIR" ]; then
    RUNDIR="$(CDPATH= cd -- "$CUSTOM_RUNDIR" 2>/dev/null && pwd)" || { echo "Error: --rundir does not exist: $CUSTOM_RUNDIR" >&2; exit 1; }
  else
    echo "Error: one of --rundir <dir> or --new-run is required" >&2; exit 2
  fi
  [ -d "$RUNDIR" ] || { echo "Error: run directory does not exist: $RUNDIR(from --rundir)" >&2; exit 1; }
  if [ -f "$RUNDIR/run_config.sha256" ]; then
    echo "Error: $RUNDIR already has run_config.sha256 (already initialized); init refused for $RUNDIR, exit 1" >&2
    exit 1
  fi
fi
echo "$(date -u +%FT%TZ) (1) run directory: $RUNDIR"

# ---- (2) Check RUN_NOTES.md
[ -f "$RUNDIR/RUN_NOTES.md" ] || { echo "Error: (2) $RUNDIR/RUN_NOTES.md does not exist" >&2; exit 1; }
NOTES_SHA="$(sha256sum "$RUNDIR/RUN_NOTES.md" | cut -d' ' -f1)"
echo "$(date -u +%FT%TZ) (2) RUN_NOTES.md sha256 $NOTES_SHA"

# ---- (3) Map nvidia-smi numbers -> MATLAB gpuList, write run records if missing, init
RUNDIR_M="${RUNDIR//\'/\'\'}"
CTX_M="${CTX_CACHE//\'/\'\'}"
DESC_M="${DESC//\'/\'\'}"
CMD3="setupPaths; maxNumCompThreads(8); "
CMD3+="rd='${RUNDIR_M}'; smiVec=[${SMI_GPUS}]; "
CMD3+="T=gpuDeviceTable([\"Index\" \"Name\" \"UUID\"]); "
CMD3+="[stS,smiOut]=system('nvidia-smi --query-gpu=index,uuid --format=csv,noheader'); "
CMD3+="assert(stS==0,'nvidia-smi query failed: %s',strtrim(smiOut)); "
CMD3+="smiIdx=[]; smiUUID={}; ql=splitlines(smiOut); "
CMD3+="for k=1:numel(ql), ln=strtrim(ql{k}); if isempty(ln), continue; end; "
CMD3+="pq=strsplit(ln,','); if numel(pq)==2, id=str2double(strtrim(pq{1})); uu=strtrim(pq{2}); "
CMD3+="if isreal(id)&&isfinite(id)&&id==round(id)&&id>=0&&~isempty(uu), smiIdx(end+1)=id; smiUUID{end+1}=uu; end; end; end; "
CMD3+="gpuList=zeros(1,numel(smiVec)); "
CMD3+="for q=1:numel(smiVec), ps=find(smiIdx==smiVec(q),1); "
CMD3+="assert(~isempty(ps),'nvidia-smi has no GPU number %d (numbers are 0-based)',smiVec(q)); "
CMD3+="u=smiUUID{ps}; r=find(strcmpi(strtrim(T.UUID),u),1); "
CMD3+="assert(~isempty(r),'UUID %s not found in gpuDeviceTable',u); gpuList(q)=double(T.Index(r)); end; "
CMD3+="fprintf('mapped smi_gpu=%s -> MATLAB gpuList=%s\\n',mat2str(smiVec),mat2str(gpuList)); "
CMD3+="if ~isfile(fullfile(rd,'COMMAND.txt')), fid=fopen(fullfile(rd,'COMMAND.txt'),'w'); fprintf(fid,'%s\\nUTC %s\\n','${DESC_M}',fd3_optLog('utc')); fclose(fid); "
CMD3+="P=gcParams(); save(fullfile(rd,'params.mat'),'P'); fid=fopen(fullfile(rd,'PARAMS.txt'),'w'); fprintf(fid,'%s',evalc('printParams')); fclose(fid); "
CMD3+="gCmd=sprintf('GIT_PAGER=cat PAGER=cat git --no-pager -C \"%s\"',pwd); [~,hd]=system([gCmd ' rev-parse HEAD']); [~,gs]=system([gCmd ' status --porcelain']); "
CMD3+="fid=fopen(fullfile(rd,'GIT.txt'),'w'); fprintf(fid,'HEAD %s\\n--- status\\n%s',strtrim(hd),gs); fclose(fid); "
CMD3+="fid=fopen(fullfile(rd,'ENV.txt'),'w'); fprintf(fid,'%s\\n--- gpuDeviceTable\\n%s',evalc('ver'),evalc('disp(T)')); fclose(fid); end; "
CMD3+="optCfg=struct('ctxCacheDir','${CTX_M}','gpuList',gpuList,'writeXi0',true); "
CMD3+="cfg=gcConfigCoarseScreen(rd,'${VARIANT}',optCfg); fd3_optMainResume('init',rd,cfg); diary off"

RC=0
matlab -batch "$CMD3" || RC=$?
if [ "$RC" -ne 0 ]; then
  echo "Error: (3) init MATLAB exit status $RC; init failed" >&2
  exit 1
fi
echo "$(date -u +%FT%TZ) (3) init done: $(ls "$RUNDIR/run_config.sha256" 2>&1)"

# ---- (4) Launch, or print the launch command
NEXT="FD3_GPU_COEXIST=${COEXIST_EFF} nohup setsid examples/grating_coupler/optimize/run_supervised.sh $RUNDIR > /dev/null 2>&1 &"
if [ "$GO" -eq 1 ]; then
  [ -x examples/grating_coupler/optimize/run_supervised.sh ] || { echo "Error: examples/grating_coupler/optimize/run_supervised.sh missing or not executable; not started" >&2; exit 1; }
  FD3_GPU_COEXIST="$COEXIST_EFF" nohup setsid examples/grating_coupler/optimize/run_supervised.sh "$RUNDIR" > /dev/null 2>&1 &
  SUP_PID=$!
  echo "$(date -u +%FT%TZ) (4) started (--go): $NEXT"
  echo "  supervisor PID $SUP_PID(FD3_GPU_COEXIST=$COEXIST_EFF); progress in $RUNDIR/run_supervised.log, run_supervised.out, events.log, iter_log.tsv"
else
  echo "$(date -u +%FT%TZ) (4) not started (no --go). Launch command, with $ROOT as working directory:"
  echo "  $NEXT"
fi
echo "Stop file: $RUNDIR/STOP (the run finishes the current iteration, runs the final hard-threshold evaluation and writes DONE); the exit state is recorded in $RUNDIR/DONE or ALERT.txt."
exit 0
