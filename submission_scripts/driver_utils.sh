#!/bin/bash
# Shared helpers of the local drivers (run_new_init.sh, run_additional_diagnostics.sh, run_validation.sh, run_impact_model.sh).
# Source after setting L (log folder): . submission_scripts/driver_utils.sh
#   step <text>                          print a time-stamped line
#   run <cmd...>                         run a local command, log to $L/<args>.log, count failures in FAILED (does not stop)
#   run_or_stop <cmd...>                 the same, but stop the driver on failure (for steps later steps depend on)
#   sub <name> <time> <cpus> <dep|-> <script> <args...>    sbatch on the HPC from a clean shell, prints the job id
#   py  <name> <time> <cpus> <dep|-> <script.py> <args...> sub with submission_scripts/run_py_part.sh (climate env)
#   wait_ok "<job ids>"                  wait until the HPC jobs have left the queue; stop the driver unless all COMPLETED
#   fetch <remote path(s)> <local dir>   scp from the HPC (stop on failure)
#   push_hpc <local files...> <remote dir>   scp to the HPC (stop on failure)
cd ~/Documents/projects/Coracle_forecast
SPEC=${SPEC:-v2_mixed}
PY=${PY:-/home/mkotz/anaconda3/envs/FAIR/bin/python}
FA=/esarchive/Coracle/forecast_attr                     #coracle_utils.OUT_DIR on the HPC
HPC_REPO=Coracle_forecast                               #~/Coracle_forecast on the HPC (git remote hpc)
FAILED=0
mkdir -p "$L"
step(){ echo "$(date '+%a %H:%M') $*"; }
logname(){ echo "$L/$(echo "${*:2}" | tr ' /=' '___' | cut -c1-150).log"; }
run(){ step "$*"; "$@" > "$(logname "$@")" 2>&1 || { step "FAILED: $*"; FAILED=$((FAILED+1)); }; }
run_or_stop(){ step "$*"; "$@" > "$(logname "$@")" 2>&1 || { step "FAILED: $* (stopping)"; exit 1; }; }
sub(){
	local dep=""; [ "$4" != "-" ] && dep="--dependency=afterok:$4"
	ssh -o BatchMode=yes nord4 "env -i HOME=\$HOME bash -lc 'cd ~/$HPC_REPO && mkdir -p temp && sbatch --parsable -A bsc32 -q bsc_es -J $1 -t $2 -c $3 $dep ${*:5}'" | tail -1
}
py(){ local n=$1 t=$2 c=$3 d=$4; shift 4; sub $n $t $c $d submission_scripts/run_py_part.sh "$@"; }
wait_ok(){
	local ids="$1" pat out st
	pat=$(echo $ids | tr ' ' '|')
	step "waiting for HPC jobs $ids"
	while true; do
		if out=$(ssh -o BatchMode=yes nord4 'squeue -u $USER -h -o %i'); then
			echo "$out" | grep -qE "^($pat)$" || break
		fi
		sleep 60
	done
	sleep 30
	st=$(ssh -o BatchMode=yes nord4 "sacct -n -X -P -j $(echo $ids | tr ' ' ',') -o JobID,JobName,State,Elapsed")
	echo "$st"
	if echo "$st" | grep -v COMPLETED | grep -q .; then step "HPC job(s) not completed: stopping"; exit 1; fi
}
fetch(){ local dst="${@: -1}"; mkdir -p "$dst"; for f in "${@:1:$#-1}"; do scp -q "nord4:$f" "$dst/" || { step "FAILED: fetch $f (stopping)"; exit 1; }; done; }
push_hpc(){ local dst="${@: -1}"; scp -q "${@:1:$#-1}" "nord4:$dst/" || { step "FAILED: push to $dst (stopping)"; exit 1; }; }
