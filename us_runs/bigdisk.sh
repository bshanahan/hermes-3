#!/bin/bash
# Move run directories to the 8 TB disk and leave a symlink in their place, so that every path used by the
# scripts keeps working. A run directory is one that directly holds BOUT.dmp.0.nc. (14 Dec 2026: the WSL disk
# file lives on C:, which filled up; simulation output belongs on the big disk from now on.)
#   usage (from anywhere): bash bigdisk.sh <series dir under us_runs> [...]
# Each directory is copied, checked (number of files and bytes), and only then removed and linked.
# Relative symlinks inside a run directory are made absolute first, so that they survive the move.
BIG=/mnt/transfer-disk/hermes-3-unstructured/us_runs
HERE=/home/shanahan/hermes-3-unstructured/us_runs
cd "$HERE" || exit 1
[ -d /mnt/transfer-disk ] && mkdir -p "$BIG" || { echo "big disk not mounted"; exit 1; }
LOG=$HERE/bigdisk_moved.log
count() { find "$1" -type f -printf '%s\n' | awk '{s += $1; n++} END {printf "%d %d", n, s}'; }
for s in "$@"; do
  s=${s%/}
  find "$s" -type f -name "BOUT.dmp.0.nc" -printf '%h\n' | sort | while read -r d; do
    case "$(realpath "$d")" in "$HERE"/*) ;; *) continue ;; esac     # already on the big disk (or inside a moved parent)
    [ -L "$d" ] && continue
    find "$d" -type l | while read -r l; do                          # relative links -> absolute
      t=$(readlink "$l"); case "$t" in /*) continue ;; esac
      a=$(realpath -m -s "$(dirname "$l")/$t")
      ln -sfn "$a" "$l"
    done
    dest="$BIG/$d"
    mkdir -p "$dest"
    if ! rsync -rlt "$d/" "$dest/"; then echo "$(date '+%F %T') COPY FAILED $d" | tee -a "$LOG"; continue; fi
    a=$(count "$d"); b=$(count "$dest")
    if [ "$a" != "$b" ]; then echo "$(date '+%F %T') MISMATCH $d: here [$a] there [$b], left in place" | tee -a "$LOG"; continue; fi
    rm -rf "$d" && ln -s "$dest" "$d" && echo "$(date '+%F %T') moved $d ($a files bytes)" >> "$LOG"
  done
done
