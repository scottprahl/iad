#!/bin/sh

# Every slide configuration (-G) at several angles of incidence (-i).
#
# The sample has a=0.8, b=1, g=0.5 and is 1 mm thick, so mu_a=0.2 and
# mu_s'=0.4.  Each slide has an index of 1.6 and absorbs (-E 0.3), so the
# side that light enters matters.  The sample is turned over to measure
# transmission for -G n and -G f, and not for -G t and -G b.

. "$(dirname "$0")/lib.sh"

announce "iad slides, flipped samples, and oblique incidence"

sample="-n 1.4 -N 1.6 -d 1 -D 1 -E 0.3"
known="-z -a 0.8 -b 1 -g 0.5"
out="$TEST_TMP/slides.out"

value() {
    awk -F= -v name="$1" 'index($1, name) { print $2 + 0 }' "$out"
}

# usage: check_monte_carlo angle slides R T
check_monte_carlo() {
    # shellcheck disable=SC2086
    "$IAD_EXECUTABLE" $known $sample -S 0 -q 24 -i "$1" -G "$2" > "$out" 2>/dev/null
    awk -v r="$(value "R total")" -v t="$(value "T total")" -v want_r="$3" -v want_t="$4" '
        function off(x, y) { return x > y ? x - y : y - x }
        BEGIN { exit (r == "" || t == "" || off(r, want_r) > 0.0008 || off(t, want_t) > 0.0008) }' ||
        fail "-i $1 -G $2: expected R=$3 T=$4 but got R=$(value "R total") T=$(value "T total")"
}

# angle, slides, and total R and T from MC_RT() in mc_lost.w with 2 million photons
while read -r angle slides r t; do
    check_monte_carlo "$angle" "$slides" "$r" "$t"
done <<END
0 0 0.1039 0.5528
0 2 0.0818 0.2706
0 t 0.0881 0.3875
0 b 0.0866 0.3823
0 n 0.0881 0.3823
0 f 0.0866 0.3875
20 0 0.1065 0.5401
20 2 0.0825 0.2604
20 t 0.0890 0.3753
20 b 0.0883 0.3709
20 n 0.0890 0.3709
20 f 0.0883 0.3753
40 0 0.1186 0.5009
40 2 0.0900 0.2304
40 t 0.0973 0.3384
40 b 0.0978 0.3370
40 n 0.0973 0.3370
40 f 0.0978 0.3384
60 0 0.1680 0.4260
60 2 0.1369 0.1809
60 t 0.1455 0.2739
60 b 0.1432 0.2770
60 n 0.1455 0.2770
60 f 0.1432 0.2739
75 0 0.3267 0.3029
75 2 0.2981 0.1189
75 t 0.3079 0.1851
75 b 0.2987 0.1904
75 n 0.3079 0.1904
75 f 0.2987 0.1851
END

# usage: check_recovered label iad-options...
check_recovered() {
    label=$1
    shift
    # shellcheck disable=SC2086
    "$IAD_EXECUTABLE" -V 1 $sample -q 12 -M 0 "$@" 2>/dev/null </dev/null |
        grep -v '^#' | awk 'NF > 5' > "$TEST_TMP/slides.row"
    awk 'function off(x, y) { return x > y ? x - y : y - x }
        { rows++; if (off($6, 0.2) > 0.002 || off($7, 0.4) > 0.004 || off($8, 0.5) > 0.004 || $NF != "*") bad = 1 }
        END { exit (bad || rows != 1) }' "$TEST_TMP/slides.row" ||
        fail "$label: expected 0.2, 0.4, and 0.5 but got $(cat "$TEST_TMP/slides.row")"
}

# measurements from a forward calculation must give back the optical properties
spheres="200 25 13 2 0.96"
for count in 0 1 2; do
    for angle in 0 20 40 60 75; do
        for slides in 0 2 t b n f; do
            set -- -S "$count" -i "$angle" -G "$slides"
            r_name="R total"
            t_name="T total"
            if [ "$count" != 0 ]; then
                set -- "$@" -B 5 -R 0.98 -1 "$spheres" -2 "$spheres"
                r_name="M_R"
                t_name="M_T"
            fi
            # shellcheck disable=SC2086
            "$IAD_EXECUTABLE" $known $sample -q 12 -M 0 "$@" > "$out" 2>/dev/null
            r=$(value "$r_name")
            t=$(value "$t_name")
            u=$(value "T unscattered")
            label="-S $count -i $angle -G $slides"
            check_recovered "$label with g known" -r "$r" -t "$t" -g 0.5 "$@"
            check_recovered "$label with M_U" -r "$r" -t "$t" -u "$u" "$@"
        done
    done
done

# light lost by a flipped sample is the light lost with the slides exchanged
MC_LOST_EXECUTABLE=${MC_LOST_EXECUTABLE:-"$ROOT_DIR/mc_lost"}
if [ ! -x "$MC_LOST_EXECUTABLE" ]; then
    echo "   (lost light skipped: build it with 'make mc_lost')"
    exit 0
fi

top="-N 1.6 -T 1 -E 0.3 -j 1 -k 0 -F 0"
bottom="-N 1 -T 0 -E 0 -j 1.6 -k 1 -F 0.3"

lost() {
    "$MC_LOST_EXECUTABLE" -L -a 0.8 -b 1 -g 0.5 -n 1.4 -t 1 -B 5 -P 12 -p 100000 "$@"
}

for angle in 0 40 75; do
    # shellcheck disable=SC2086
    {
        top_lost=$(lost -i "$angle" $top)
        bottom_lost=$(lost -i "$angle" $bottom)
        near_lost=$(lost -i "$angle" -f $top)
        far_lost=$(lost -i "$angle" -f $bottom)
    }
    # reflection from one side and transmission from the other
    echo "$top_lost $bottom_lost $near_lost $far_lost" | awk '
        NF != 20 { exit 1 }
        { exit !($11 == $1 && $13 == $3 && $12 == $7 && $14 == $9 &&
                 $16 == $6 && $18 == $8 && $17 == $2 && $19 == $4 && $2 != $7) }' ||
        fail "lost light for a flipped sample at $angle degrees: $top_lost / $bottom_lost / $near_lost / $far_lost"
done
