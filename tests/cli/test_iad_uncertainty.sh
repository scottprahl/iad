#!/bin/sh

# -U adds the errors in mu_a, mu_s', and g.  They must agree with those from repeating the
# search with changed measurements.

. "$(dirname "$0")/lib.sh"

announce "iad errors in the optical properties"

iad() {
    "$IAD_EXECUTABLE" -V 0 "$@" </dev/null 2>/dev/null
}

add() {
    awk -v a="$1" -v b="$2" 'BEGIN { printf "%.6f", a + b }'
}

# label m_r m_t options...
check() {
    label=$1
    r=$2
    t=$3
    shift 3
    size=0.0002
    {
        iad -U $size -r "$r" -t "$t" "$@"
        iad -r "$(add "$r" $size)" -t "$t" "$@"
        iad -r "$(add "$r" -$size)" -t "$t" "$@"
        iad -r "$r" -t "$(add "$t" $size)" "$@"
        iad -r "$r" -t "$(add "$t" -$size)" "$@"
    } | awk '
        $9 != "*" { bad = 1 }
        { for (k = 0; k < 3; k++) value[NR, k] = $(6 + k) }
        NR == 1 { for (k = 0; k < 3; k++) error[k] = $(10 + k) }
        END {
            for (k = 0; k < 3; k++) {
                expected = sqrt((value[2, k] - value[3, k])^2 + (value[4, k] - value[5, k])^2) / 2
                difference = error[k] - expected
                if (difference < 0) difference = -difference
                if (difference > 0.05 * expected + 0.0001) {
                    print k, error[k], expected
                    bad = 1
                }
            }
            exit bad || NR != 5
        }' || fail "$label: the errors do not match those from new searches"
}

sample="-n 1.4 -S 0 -e 1e-12"
# shellcheck disable=SC2086
{
    check "a and b" 0.11018 0.32195 $sample -g 0.5
    check "a and g" 0.11018 0.32195 $sample -b 2
    check "b and g" 0.11018 0.32195 $sample -a 0.8
    check "mu_a and g" 0.11018 0.32195 $sample -F 1.6
    check "mu_s and g" 0.11018 0.32195 $sample -A 0.4
    check "mu_a and g with mu_s'" 0.11018 0.32195 $sample -j 0.8
}

# values that were given have no error
[ "$(iad -U 0.01 -r 0.3 -t 0.3 | cut -f 10-)" = "$(printf '0.01834\t0.06236\t0.00000')" ] || \
    fail "the errors changed for M_R=M_T=0.3"

# only the ends of the lines change
[ "$(iad -U 0.01 -r 0.3 -t 0.3 | cut -f 1-8)" = "$(iad -r 0.3 -t 0.3 | cut -f 1-8)" ] || \
    fail "-U changed the results"

# a measurement smaller than its error, and one that cannot be matched
for values in "-r 0.3 -t 0.005" "-r 0.9 -t 0.9"; do
    # shellcheck disable=SC2086
    case "$(iad -U 0.01 $values)" in
        *nan*nan*nan) ;;
        *) fail "iad -U 0.01 $values should not have errors" ;;
    esac
done

for bad in "-U 0" "-U 1" "-U -0.1" "-U x" "-z -U 0.01"; do
    # shellcheck disable=SC2086
    if iad -r 0.3 $bad >/dev/null; then
        fail "iad $bad should fail"
    fi
done
