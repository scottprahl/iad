#!/bin/sh

. "$(dirname "$0")/lib.sh"

announce "iad option parsing and behavior"
ACTUAL_FILE=$(numeric_actual_file iad_options)
: > "$ACTUAL_FILE"

help="$TEST_TMP/iad_help.out"
"$IAD_EXECUTABLE" -h > "$help" 2>&1
assert_contains "$help" "Usage:  iad"
assert_contains "$help" "-1 '# # # # #'"
assert_contains "$help" "-z"

version="$TEST_TMP/iad_version.out"
"$IAD_EXECUTABLE" -v > "$version" 2>&1
assert_matches "$version" "^iad [0-9]+-[0-9]+-[0-9]+ "

run_iad_numeric options_refs -V 0 -r 0.2 -t 0.01 -M 0 -S 1 \
    -1 "100 15 13 2 0.95" -2 "100 15 13 2 0.95" -T 0.5 -R 0.5
run_iad_numeric options_fractions -V 0 -r 0.4 -t 0.1 -u 0.002 -M 0 -c 0.2 -C 0.3 -f 0.5
run_iad_numeric options_constraints -V 0 -r 0.3 -t 0.1 -M 0 -A 0.6 -g 0.6 -F "P 500 2.0 -1.0" -L 500 -d 1 -D 0 -B 10
# -w and -W override the wall reflectance that an .rxt file already gave, so
# they are only meaningful with a file.  Combined with -1 or -2 they have
# nothing to override and must be refused.
cp "$ROOT_DIR/tests/rxt/1_sphere/vio_A.rxt" "$TEST_TMP/wall.rxt"
wall_musp() {
    "$IAD_EXECUTABLE" -M 0 -l '650 660' "$@" -o "$TEST_TMP/wall.txt" \
        "$TEST_TMP/wall.rxt" >/dev/null 2>&1 || fail "iad failed for -w test: $*"
    grep -v '^#' "$TEST_TMP/wall.txt" | head -1 | awk '{print $7}'
}
wall_default=$(wall_musp)
wall_low=$(wall_musp -w 0.80)
wall_high=$(wall_musp -w 0.99)
[ "$wall_default" != "$wall_low" ] && [ "$wall_low" != "$wall_high" ] || \
    fail "-w did not override the wall reflectance in the file: $wall_default $wall_low $wall_high"

assert_fails "$IAD_EXECUTABLE" -r 0.2 -t 0.01 -S 1 -1 "100 15 13 2 0.95" -w 0.95
assert_fails "$IAD_EXECUTABLE" -r 0.2 -t 0.01 -S 2 -1 "100 15 13 2 0.95" -2 "100 15 0 2 0.95" -W 0.95
assert_fails "$IAD_EXECUTABLE" -r 0.2 -t 0.01 -S 2 -1 "100 15 13 2 0.95" -2 "100 15 0 2 0.95" -w 0.95
run_iad_numeric options_search_debug -V 0 -r 0.2 -t 0.01 -M 0 -S 1 -s 2 -H 3 -x 0 \
    -1 "100 15 13 2 0.95" -2 "100 15 13 2 0.95"

# A sample with very little absorption.  The search used to get stuck at a=1 and
# report 'x', or '*' with no absorption when the poor fit was within the tolerance.
# All of these measurements can be matched exactly, so M_R and M_T must be too.
low_mu_a() {
    "$IAD_EXECUTABLE" -M 0 -r "$1" -t 0.26 -n 1.365 -N 1.5875 -d 2 -D 1.075 -B 6.5 -S 1 \
        -1 '203.2 44.45 6.5 1 0.97' -2 '203.2 44.45 0 1 0.97' > "$TEST_TMP/low_mu_a.out" 2>&1
    assert_matches "$TEST_TMP/low_mu_a.out" "$2.*\*"
}
low_mu_a 0.70 "0\.7000.0\.7000.0\.2600.0\.2600.0\.0049"
low_mu_a 0.74 "0\.7400.0\.7400.0\.2600.0\.2600.0\.0007"

agrid_bag="$TEST_TMP/agrid_bag.out"
"$IAD_EXECUTABLE" -V 0 -x 2 -r 0.4 -t 0.1 -F 30 > "$agrid_bag" 2>&1
assert_contains "$agrid_bag" "AGRID: Filling BaG grid"

agrid_bsg="$TEST_TMP/agrid_bsg.out"
"$IAD_EXECUTABLE" -V 0 -x 2 -r 0.3 -t 0.1 -A 0.6 > "$agrid_bsg" 2>&1
assert_contains "$agrid_bsg" "AGRID: Filling BsG grid"

cp "$ROOT_DIR/tests/rxt/1_sphere/vio_A.rxt" "$TEST_TMP/vio_A.rxt"
(
    cd "$TEST_TMP"
    "$IAD_EXECUTABLE" -M 0 -q 4 -J -l "650 700" vio_A.rxt > grid.out 2>&1
)
assert_exists "$TEST_TMP/vio_A.txt"

# M_R + M_T > 1 violates energy conservation when no spheres are used, so the
# row is flagged '!' rather than silently reporting a bogus fit.
too_much="$TEST_TMP/iad_too_much_light.out"
"$IAD_EXECUTABLE" -r 0.4 -t 0.7 > "$too_much" 2>&1
assert_matches "$too_much" "0\.4000.*0\.7000.*!"
# a single command-line measurement names its one error rather than
# printing the whole legend
assert_contains "$too_much" "Failed Search, M_R + M_T exceeds 1"

# a sum of exactly 1 is the lossless limit and must still invert
lossless="$TEST_TMP/iad_lossless.out"
"$IAD_EXECUTABLE" -r 0.4 -t 0.6 > "$lossless" 2>&1
assert_matches "$lossless" "0\.4000.*0\.6000.*\*"

# a search that stops early is 'x', not the old misleading "too many iterations"
stalled="$TEST_TMP/iad_stalled.out"
# (even a sample without absorption cannot give an M_R this large with this M_T)
"$IAD_EXECUTABLE" -M 0 -r 0.80 -t 0.26 -n 1.365 -N 1.5875 -d 2 -D 1.075 -B 6.5 -S 1 \
    -1 '203.2 44.45 6.5 1 0.97' -2 '203.2 44.45 0 1 0.97' > "$stalled" 2>&1
assert_matches "$stalled" "0\.8000.*0\.2600.*x"

# this one used to stall although it can be matched exactly
strong="$TEST_TMP/iad_strong.out"
"$IAD_EXECUTABLE" -r 0.9 -t 0.05 -n 1.5 > "$strong" 2>&1
assert_matches "$strong" "0\.9000.0\.9000.0\.0500.0\.0500.*\*"
assert_contains "$stalled" "stopped early without matching the measurements"

# When the lost-light estimate leaves the measurements beyond anything the
# model can produce, the row is 'L' rather than the vaguer 'm'.  This geometry
# is combo_0's -- a 44.45 mm sample port with a 6.5 mm beam through a 6.5 mm
# entrance port -- and the measurements are already at the no-absorption edge
# without any correction at all, so subtracting lost light puts them past it.
unreachable="$TEST_TMP/iad_unreachable.out"
"$IAD_EXECUTABLE" -r 0.752 -t 0.26 -n 1.365 -N 1.5875 -d 2 -D 1.075 -B 6.5 -S 1 \
    -1 '203.2 44.45 6.5 1 0.97' -2 '203.2 44.45 0 1 0.97' > "$unreachable" 2>&1
assert_matches "$unreachable" "0\.7520.*0\.2600.*L"
assert_contains "$unreachable" "lost light puts the data out of reach"

# the shortfall is reported so it can be collected across many files
unreachable_x8="$TEST_TMP/iad_unreachable_x8.out"
"$IAD_EXECUTABLE" -r 0.752 -t 0.26 -n 1.365 -N 1.5875 -d 2 -D 1.075 -B 6.5 -S 1 \
    -1 '203.2 44.45 6.5 1 0.97' -2 '203.2 44.45 0 1 0.97' -x 8 > "$unreachable_x8" 2>&1
assert_contains "$unreachable_x8" "short by"

# The same measurements invert without complaint when the correction is off,
# which is the whole point: 'L' says the data and the correction disagree, not
# that the data is bad.
no_mc="$TEST_TMP/iad_unreachable_nomc.out"
"$IAD_EXECUTABLE" -M 0 -r 0.752 -t 0.26 -n 1.365 -N 1.5875 -d 2 -D 1.075 -B 6.5 -S 1 \
    -1 '203.2 44.45 6.5 1 0.97' -2 '203.2 44.45 0 1 0.97' > "$no_mc" 2>&1
assert_matches "$no_mc" "0\.7520.*0\.2600.*\*"

# A failed row keeps the last fit that worked rather than reporting zeros.
# The lost-light loop gives up on its first pass here, so the optical
# properties left behind must be exactly the ones the uncorrected inversion
# produced.
failed_row=$(grep -E '^[[:space:]]*[0-9]' "$unreachable" | tail -1 | awk '{$NF=""; print}')
nomc_row=$(grep -E '^[[:space:]]*[0-9]' "$no_mc" | tail -1 | awk '{$NF=""; print}')
failed_props=$(echo "$failed_row" | awk '{print $6, $7, $8}')
nomc_props=$(echo "$nomc_row" | awk '{print $6, $7, $8}')
if [ "$failed_props" != "$nomc_props" ]; then
    fail "a failed row did not keep the last working fit
  failed: $failed_row
  -M 0  : $nomc_row"
fi

# Its fitted M_R and M_T, though, include the lost light the loop gave up on,
# so they must not repeat the uncorrected fit -- that would show a failed row
# matching the measurements as well as a converged one.
failed_fit=$(echo "$failed_row" | awk '{print $3, $5}')
nomc_fit=$(echo "$nomc_row" | awk '{print $3, $5}')
if [ "$failed_fit" = "$nomc_fit" ]; then
    fail "a failed row reported the fit without its lost light
  failed: $failed_row
  -M 0  : $nomc_row"
fi

# and in particular it is not a row of zeros
case "$failed_row" in
    *0.0000?0.0000?0.0000?0.0000*) fail "a failed row reported zeros: $failed_row" ;;
esac

# -Y drops the diffuse half of the lost-light correction.  It exists to test
# whether that half is what makes weakly absorbing samples unreachable, and it
# is meant to be removed once that is settled -- but an experiment switch that
# silently does nothing is worse than none, so check it still bites.
diffuse_on="$TEST_TMP/iad_diffuse_on.out"
diffuse_off="$TEST_TMP/iad_diffuse_off.out"
"$IAD_EXECUTABLE" -r 0.4 -t 0.18 -S 1 -d 5 -n 1.4 \
    -1 '203.2 16 6 1 0.97' -2 '203.2 16 0 1 0.97' > "$diffuse_on" 2>&1
"$IAD_EXECUTABLE" -Y -r 0.4 -t 0.18 -S 1 -d 5 -n 1.4 \
    -1 '203.2 16 6 1 0.97' -2 '203.2 16 0 1 0.97' > "$diffuse_off" 2>&1
on_row=$(grep -E '^[[:space:]]*[0-9]' "$diffuse_on" | tail -1)
off_row=$(grep -E '^[[:space:]]*[0-9]' "$diffuse_off" | tail -1)
[ -n "$on_row" ] || fail "no data row with the diffuse correction on"
[ -n "$off_row" ] || fail "no data row with -Y"
[ "$on_row" != "$off_row" ] || \
    fail "-Y did not change anything
  with diffuse: $on_row
  with -Y     : $off_row"

# A measurement the model can reproduce must never be called unreachable.
# These come from -z, so they are consistent with the corrected model by
# construction and have to come back '*' with the properties recovered.
reachable="$TEST_TMP/iad_reachable.out"
"$IAD_EXECUTABLE" -r 0.1489 -t 0.5751 -n 1.3382 -N 1.5 -d 2.735 -D 2 -B 2 -S 1 \
    -1 '76.2 25.4 12.7 1 0.98' -2 '76.2 25.4 0 1 0.98' -R 0.98 > "$reachable" 2>&1
assert_matches "$reachable" "0\.1489.*0\.5751.*\*"

# A slide removed by -G must not keep the absorption set by -E.  These are
# relationships between runs rather than frozen numbers, so they stay valid
# if the underlying values ever shift.
slab_opts="-a 0.9 -b 1 -g 0 -n 1.4 -N 1.5 -d 1 -D 1 -q 32"
t_total() {
    "$IAD_EXECUTABLE" $slab_opts "$@" -z 2>/dev/null | grep 'T total' | awk '{print $NF}'
}

no_slide_e0=$(t_total -G 0 -E 0)
no_slide_e5=$(t_total -G 0 -E 0.5)
[ "$no_slide_e0" = "$no_slide_e5" ] || \
    fail "-G 0 says no slides, but -E 0.5 still absorbed: $no_slide_e0 vs $no_slide_e5"

one_slide_e5=$(t_total -G t -E 0.5)
two_slide_e5=$(t_total -G 2 -E 0.5)
[ "$one_slide_e5" != "$two_slide_e5" ] || \
    fail "-G t -E 0.5 matches -G 2 -E 0.5; absorption applied to an absent slide"

# ...but an index-matched absorbing slide is legitimate and must survive
matched=$(t_total -E 0.5)
[ "$matched" = "$two_slide_e5" ] || \
    fail "default two-slide absorption changed: $matched vs $two_slide_e5"

# The beam has to fit through the ports it passes through.
beam_status() {
    "$IAD_EXECUTABLE" -r 0.3 -t 0.1 -S 1 "$@" 2>/dev/null |
        grep -v '^#' | tail -1 | awk '{print $NF}'
}
[ "$(beam_status -1 '203.2 44.45 6.3 1 0.97' -B 6.5)" = "P" ] || \
    fail "beam wider than the entrance port was not rejected"
[ "$(beam_status -1 '203.2 5 12.7 1 0.97' -B 6.5)" = "P" ] || \
    fail "beam wider than the sample port was not rejected"
[ "$(beam_status -1 '203.2 44.45 12.7 1 0.97' -B 6.5)" = "*" ] || \
    fail "a beam that fits through both ports was rejected"

# With two spheres the sample sits in one hole, so both blocks must give it
# the same diameter.  The port areas are fractions of their own sphere, so
# this has to compare diameters -- the second case below has area fractions
# differing by a factor of four yet describes the same physical port.
ports_status() {
    "$IAD_EXECUTABLE" -r 0.4 -t 0.18 -S 2 "$@" 2>/dev/null |
        grep -v '^#' | tail -1 | awk '{print $NF}'
}
ports_status_n() {
    n=$1
    shift
    "$IAD_EXECUTABLE" -r 0.4 -t 0.18 -S "$n" "$@" 2>/dev/null |
        grep -v '^#' | tail -1 | awk '{print $NF}'
}
mismatch="$TEST_TMP/ports_mismatch.out"
"$IAD_EXECUTABLE" -r 0.4 -t 0.18 -S 2 \
    -1 '203.2 31.75 6.35 3.18 0.975' -2 '203.2 15.9 6.35 3.18 0.975' \
    > "$mismatch" 2>&1
assert_contains "$mismatch" "the two spheres disagree about the sample port"

[ "$(ports_status -1 '203.2 31.75 6.35 3.18 0.975' -2 '203.2 15.9 6.35 3.18 0.975')" = "P" ] || \
    fail "two spheres with different sample ports were accepted"
[ "$(ports_status -1 '203.2 31.75 6.35 3.18 0.975' -2 '101.6 31.75 6.35 3.18 0.975')" = "*" ] || \
    fail "same sample port in differently sized spheres was rejected"

# "One sphere" means one sphere at a time, not one sphere in the experiment:
# the reflectance may be measured on one sphere and the transmittance on
# another of a different size with a different sample port.  That must be
# allowed.  The very same geometry has to be refused when both spheres are
# declared present at once, because then the sample faces both through a
# single hole.
[ "$(ports_status_n 1 -1 '203.2 25.4 12.7 1 0.97' -2 '101.6 12.7 0 1 0.97')" = "*" ] || \
    fail "one sphere at a time: different spheres for R and T were rejected"
[ "$(ports_status_n 2 -1 '203.2 25.4 12.7 1 0.97' -2 '101.6 12.7 0 1 0.97')" = "P" ] || \
    fail "two spheres at once: mismatched sample ports were accepted"

# The largest possible M_T includes scattered light, all of which is collected
# whatever -C is.  These are the values that iad -z gives for a=1, b=4, g=0.9,
# n=1.4: 0.7522 of the light is scattered and 0.0173 is not.
mt_status() {
    "$IAD_EXECUTABLE" -M 0 "$@" 2>/dev/null | grep -v '^#' | grep '[0-9]' | tail -1 | awk '{print $NF}'
}
[ "$(mt_status -n 1.4 -g 0.9 -r 0.2305 -t 0.7522 -C 0)" = "*" ] || \
    fail "-C 0 rejected scattered transmission"
[ "$(mt_status -n 1.4 -g 0.9 -r 0.2305 -t 0.7608 -C 0.5)" = "*" ] || \
    fail "-C 0.5 rejected scattered transmission"
[ "$(mt_status -n 1.4 -g 0.9 -r 0.2305 -t 0.7695 -C 1)" = "*" ] || \
    fail "-C 1 rejected a valid transmission"
# a clear slab with n=1.4 transmits 0.9459, so nothing can transmit more
for fraction in 0 0.5 1; do
    [ "$(mt_status -n 1.4 -r 0.03 -t 0.96 -C $fraction)" = "T" ] || \
        fail "-C $fraction accepted more light than a clear slab transmits"
done

# The transmission sphere's exit port may be any size including none.  Closed
# over, the direct beam lands on the sphere wall.  When the port holds the
# standard and is narrower than the beam there is only a warning.  When it is
# open (-C 0) the measurement cannot be right, since some light would not leave.
exit_status() {
    port=$1
    fraction=${2:-1}
    "$IAD_EXECUTABLE" -r 0.3 -t 0.1 -S 1 -1 '203.2 25.4 12.7 1 0.97' \
        -2 "203.2 25.4 $port 1 0.97" -B 6.5 -C "$fraction" 2>/dev/null |
        grep -v '^#' | tail -1 | awk '{print $NF}'
}
[ "$(exit_status 0)" = "*" ] || \
    fail "a closed exit port was rejected; zero must mean the beam hits the wall"
[ "$(exit_status 3)" = "*" ] || \
    fail "an exit port with the standard was rejected because it is narrower than the beam"
[ "$(exit_status 3 0)" = "P" ] || \
    fail "an open exit port narrower than the beam was accepted"
[ "$(exit_status 12.7)" = "*" ] || \
    fail "an exit port wider than the beam was rejected"

narrow_exit="$TEST_TMP/exit_narrow.out"
"$IAD_EXECUTABLE" -r 0.3 -t 0.1 -S 1 -1 '203.2 25.4 12.7 1 0.97' \
    -2 '203.2 25.4 3 1 0.97' -B 6.5 -C 0 > "$narrow_exit" 2>&1
assert_contains "$narrow_exit" "beam is wider than the exit port"

# the wall reflectance of either sphere must be a fraction, even in a column
for column in w W; do
    wall="$TEST_TMP/wall_$column"
    {
        sed '/^ *L[[:space:]]/,$d' "$ROOT_DIR/tests/rxt/1_sphere/510nm_phantom.rxt"
        printf 'L r t %s\n890 0.2354 0.3414 1.2\n' "$column"
    } > "$wall.rxt"
    "$IAD_EXECUTABLE" -M 0 -o "$wall.txt" "$wall.rxt" > /dev/null 2>&1 || true
    [ "$(tail -1 "$wall.txt" | awk '{print $NF}')" = "?" ] || \
        fail "a wall reflectance of 1.2 was accepted in column $column"
done

assert_fails "$IAD_EXECUTABLE" -a 2 -r 0.2
assert_fails "$IAD_EXECUTABLE" -q 5 -r 0.2
assert_fails "$IAD_EXECUTABLE" -S 3 -r 0.2
assert_fails "$IAD_EXECUTABLE" "$TEST_TMP/missing.rxt"
