#!/bin/sh

# A script can only tell that a program did not run from its exit code.

. "$(dirname "$0")/lib.sh"

announce "exit codes"

SPHERE="203.2 25.4 12.7 1 0.97"

works() {
    "$@" >/dev/null 2>&1 || fail "should succeed: $*"
}

stops() {
    if "$@" >/dev/null 2>&1; then
        fail "should fail: $*"
    fi
}

works "$IAD_EXECUTABLE" -h
works "$IAD_EXECUTABLE" -v
works "$IAD_EXECUTABLE" -V 0 -M 0 -r 0.3
stops "$IAD_EXECUTABLE" -Z
stops "$IAD_EXECUTABLE" -r
stops "$IAD_EXECUTABLE" -r 0.3 -c 2
stops "$IAD_EXECUTABLE" -r 0.3 -C 2
stops "$IAD_EXECUTABLE" -r 0.3 -f 2
stops "$IAD_EXECUTABLE" -r 0.3 -i 30 -q 8
works "$IAD_EXECUTABLE" -z -a 0.5 -b 1 -i 89
stops "$IAD_EXECUTABLE" -z -a 0.5 -b 1 -i 90
stops "$IAD_EXECUTABLE" -z -a 0.5 -b 1 -i -5
stops "$IAD_EXECUTABLE" -r 0.3 -X -S 2 -1 "$SPHERE" -2 "$SPHERE"
stops "$IAD_EXECUTABLE" -r 0.3 -X -S 1 -1 "203.2 0 12.7 1 0.97" -2 "$SPHERE"
stops "$IAD_EXECUTABLE" -r 0.3 -X -S 1 -f 0.1 -1 "$SPHERE" -2 "$SPHERE"

if [ -x "$AD_EXECUTABLE" ]; then
    works "$AD_EXECUTABLE" -h
    works "$AD_EXECUTABLE" -v
    works "$AD_EXECUTABLE" -a 0.5 -b 1
    stops "$AD_EXECUTABLE" -Z
    stops "$AD_EXECUTABLE" -a
    works "$AD_EXECUTABLE" -a 0.5 -b 1 -i 89
    stops "$AD_EXECUTABLE" -a 0.5 -b 1 -i 90
    stops "$AD_EXECUTABLE" -a 0.5 -b 1 -i 91
fi

MC_LOST_EXECUTABLE=${MC_LOST_EXECUTABLE:-"$ROOT_DIR/mc_lost"}
if [ -x "$MC_LOST_EXECUTABLE" ]; then
    works "$MC_LOST_EXECUTABLE" -a 0.5 -b 1 -p 100 -i 89
    stops "$MC_LOST_EXECUTABLE" -a 0.5 -b 1 -p 100 -i 90
fi
