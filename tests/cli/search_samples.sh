# Functions for test_iad_one_parameter.sh and test_iad_two_parameter.sh.
#
# Each line of $SAMPLES has a setup, the columns of known values and measurements that
# it is for (or "all"), and then a, b, g, M_R, M_T, and perhaps M_U.

BACKWARD=yes
D=5
failures=0

# usage: header SPHERES N_SLIDE
header() {
    printf 'IAD1\n1.4\n%s\n%s\n1\n1\n0.98\n%s\n' "$2" "$D" "$1"
    printf '100\n20\n12\n5\n0.97\n100\n20\n0\n5\n0.97\n'
}

# usage: check SETUP KNOWN MEASURED ROWS
# KNOWN and MEASURED are the letters of the columns, for example "bg" and "rt".
# If BACKWARD=no, then an answer must not scatter backward more than the sample does.
check() {
    setup=$1
    known=$2
    measured=$3
    rows=$4
    case $setup in
        no_slides)   spheres=0 slide=1.0 options="" ;;
        slides)      spheres=0 slide=1.5 options="" ;;
        top_slide)   spheres=0 slide=1.5 options="-G t" ;;
        tilted)      spheres=0 slide=1.5 options="-i 50 -q 12" ;;
        one_sphere)  spheres=1 slide=1.5 options="" ;;
        no_baffle)   spheres=1 slide=1.0 options="-H 0" ;;
        two_spheres) spheres=2 slide=1.5 options="" ;;
        *) fail "unknown setup $setup" ;;
    esac
    file="$TEST_TMP/$setup-$known-$measured"

    # Nothing useful is left of M_T for very thick samples.  When nothing is absorbed, rounding can
    # make M_R + M_T larger than one, and iad refuses that without a sphere.
    grep "^$setup  *$rows " "$SAMPLES" |
        awk -v m="$measured" -v spheres="$spheres" '
            m != "r" && $8 < 1e-6 { next }
            m == "rtu" && $9 < 1e-6 { next }
            m ~ /rt/ && spheres == 0 && $7 + $8 > 1 { next }
            { print }' > "$file.rows"
    [ -s "$file.rows" ] || fail "no samples for $setup $known $measured"

    header "$spheres" "$slide" > "$file.rxt"
    awk -v letters="$measured$known" -v d="$D" '
        BEGIN { n = split(letters, c, ""); for (i = 1; i <= n; i++) printf "%s ", c[i]; print "" }
        {
            v["u"] = $9; v["a"] = $4; v["b"] = $5; v["g"] = $6; v["r"] = $7; v["t"] = $8
            v["A"] = $5 * (1 - $4) / d; v["F"] = $5 * $4 / d; v["j"] = v["F"] * (1 - $6)
            for (i = 1; i <= n; i++) printf "%.12g ", v[c[i]]
            print ""
        }' "$file.rows" >> "$file.rxt"

    # shellcheck disable=SC2086
    "$IAD_EXECUTABLE" -M 0 -V 0 $options "$file.rxt" > "$file.log" 2>&1 ||
        fail "iad failed for $setup $known $measured: $(tail -3 "$file.log")"
    grep -v '^#' "$file.txt" | grep '[0-9]' > "$file.found" || true

    # Only one sample fits some of the measurements, and then it must be the right one.
    unique=0
    case "$known $measured" in
        "g rt" | "bg r" | "bg t" | "ag t" | "Ag t" | "Fg r" | "Fg t" | "jg r" | "jg t") unique=1 ;;
    esac

    awk -v d="$D" -v unique="$unique" -v backward="$BACKWARD" -v label="$setup, known $known, measured $measured" '
        function off(x, y) { return (x > y ? x - y : y - x) > 0.03 * y + 0.0005 }
        NR == FNR { row[++n] = $0; next }
        {
            found++
            split(row[found], s)
            mu_a = s[5] * (1 - s[4]) / d
            mu_sp = s[5] * s[4] * (1 - s[6]) / d
            g = (s[6] < 0) ? s[6] : 0
            if ($NF != "*" || (unique && (off($6, mu_a) || off($7, mu_sp))) ||
                (backward == "no" && !unique && s[4] > 0 && $8 < g - 0.02)) {
                printf "%s, a=%s b=%s g=%s: found mu_a=%s mu_s'\''=%s g=%s %s\n", \
                       label, s[4], s[5], s[6], $6, $7, $8, $NF
                bad = 1
            }
        }
        END { if (found != n) { print label ": " found + 0 " rows and not " n; bad = 1 } exit bad }
    ' "$file.rows" "$file.found" >&2 || failures=$((failures + 1))
}
