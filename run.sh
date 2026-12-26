#!/bin/sh
set -eu
cd "$(dirname "$0")"
for f in identities check shoot angle
do
    python3 -B "$f.py"
done
