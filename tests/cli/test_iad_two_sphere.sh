#!/bin/sh

# Samples with known properties that lose light out the sides.  M_R and M_T come from the
# sphere equations in iadpython with lost light from six million mc_lost photons, and not
# from the search in iad.  See check_lost_light in lib.sh.

. "$(dirname "$0")/lib.sh"

announce "iad two-sphere lost light"

check_lost_light 0.1250 0.4750 -S 2 -r 0.15436 -t 0.34338 -g 0.8 -n 1.4 -d 2 -B 5 \
    -1 "200 13 13 2 0.95" -2 "200 13 0 2 0.95"
check_lost_light 0.0200 0.3960 -S 2 -r 0.29081 -t 0.39145 -g 0.8 -n 1.4 -d 4 -B 4 \
    -1 "150 20 10 5 0.97" -2 "150 20 0 5 0.97"
