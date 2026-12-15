#!/bin/bash
# Watch the queue of this (shared) account and cancel our baseline jobs (name il5.2) as soon as any other job of the
# account needs the GPU: the account may use one GPU at a time in total (GrpTRES gres/gpu=1), so a running job of
# ours would block it (reason AssocGrpGRES). Checks every 30 s; exits when none of our jobs is left.
#   nohup ./yield_to_mentor.sh > yield_to_mentor.log 2>&1 &
ME=$(whoami)
while true; do
    q=$(squeue -u "$ME" -h -o "%i|%j|%T|%r" 2>/dev/null) || { sleep 30; continue; }
    ours=$(echo "$q" | awk -F"|" '$2 == "il5.2" {print $1}' | tr '\n' ' ')
    [ -n "${ours// }" ] || { echo "$(date '+%d %b %H:%M:%S') none of our jobs left, exiting"; exit 0; }
    need=$(echo "$q" | awk -F"|" '$2 != "il5.2" && ($3 == "RUNNING" || $4 == "AssocGrpGRES")')
    if [ -n "$need" ]; then
        echo "$(date '+%d %b %H:%M:%S') other job needs the GPU: $need"
        echo "$(date '+%d %b %H:%M:%S') cancelling ours: $ours"
        scancel $ours
        exit 0
    fi
    sleep 30
done
