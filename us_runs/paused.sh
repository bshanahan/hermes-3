#!/bin/bash
# Run one short single-core command while one of my own running jobs is paused, so that everything of mine
# stays at eight cores or fewer. Pauses only the ranks of my runs whose data directory matches <pattern>
# (as in 'hermes-3 -d <pattern>'), and resumes them when the command ends.
#   usage: bash paused.sh <pattern> <command> [args...]
pat=$1; shift
pids=$(pgrep -u "$USER" -f "hermes-3 -d $pat" | tr '\n' ' ')
resume() { [ -n "$pids" ] && kill -CONT $pids 2>/dev/null; }
trap resume EXIT
[ -n "$pids" ] && kill -STOP $pids
"$@"
