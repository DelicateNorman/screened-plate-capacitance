#!/bin/sh
set -eu
for n in verify second compare controls
do
    echo "$n.py"
    python3 -B "$n.py"
done
