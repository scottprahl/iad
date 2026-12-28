#!/bin/sh

# Compare M_R and M_T from iad with values from tests/ray_trace/ray_trace.c.  The ray tracer
# follows light through the sample and around the spheres without using lost light or
# sphere equations.  The values below used four million photons and are good to about 0.1%.
# Leaving out the diffuse lost light changes them by 1 to 25%.

. "$(dirname "$0")/lib.sh"

announce "iad lost light against a ray tracer"

# compare the last output with M_R and M_T
matches() {
    awk -v m_r="$1" -v m_t="$2" '
        function off(x, y) { return x > y ? x / y - 1 : 1 - x / y }
        /M_R \(sphere\)/ { rows++; if (off($NF, m_r) > 0.01) bad = 1 }
        /M_T \(sphere\)/ { rows++; if (off($NF, m_t) > 0.01) bad = 1 }
        END { exit (bad || rows != 2) }' "$TEST_TMP/ray_trace.out"
}

# spheres slides b_slide a b g thickness d_sphere d_sample d_entrance M_R M_T
while read -r spheres slides b_slide a b g d d_sphere d_sample d_entrance m_r m_t; do
    "$IAD_EXECUTABLE" -z -a "$a" -b "$b" -g "$g" -n 1.4 -d "$d" -N 1.5 -D 2 -G "$slides" -E "$b_slide" \
        -S "$spheres" -H 0 -R 0.99 -T 0.99 -c 0 -C 1 -q 16 -B 5 \
        -1 "$d_sphere $d_sample $d_entrance 0 0.97" -2 "$d_sphere $d_sample 0 0 0.97" \
        2>/dev/null </dev/null > "$TEST_TMP/ray_trace.out"
    matches "$m_r" "$m_t" ||
        fail "$spheres sphere(s), slides $slides, a=$a b=$b g=$g: expected $m_r $m_t but $(tail -2 "$TEST_TMP/ray_trace.out")"
done <<END
1 0 0 0.95 5 0.8 2 50 13 6 0.09107 0.38308
1 0 0 0.99 3 0 2 50 13 6 0.37658 0.45902
1 0 0 0.999 10 0.8 4 60 20 8 0.27147 0.55426
1 2 0.1 0.97 4 0.8 2 60 16 7 0.05617 0.36503
1 2 0 0.97 4 0.8 2 60 16 7 0.07742 0.46503
1 b 0 0.97 4 0.8 2 60 16 7 0.09270 0.49704
1 t 0 0.97 4 0.8 2 60 16 7 0.09836 0.49973
2 0 0 0.95 5 0.8 2 50 13 6 0.11455 0.34920
2 0 0 0.99 3 0 2 50 13 6 0.41474 0.46388
2 0 0 0.999 10 0.8 4 60 20 8 0.33258 0.51137
2 2 0.1 0.97 4 0.8 2 60 16 7 0.07518 0.32476
2 2 0 0.97 4 0.8 2 60 16 7 0.10903 0.41844
2 b 0 0.97 4 0.8 2 60 16 7 0.13153 0.45127
2 t 0 0.97 4 0.8 2 60 16 7 0.13771 0.45607
END

# The same comparison for sample ports with walls.  These values used at least two million photons.
# spheres a b g thickness d_sphere d_sample d_entrance length_r length_t r_port_wall M_R M_T
while read -r spheres a b g d d_sphere d_sample d_entrance length_r length_t white m_r m_t; do
    "$IAD_EXECUTABLE" -z -a "$a" -b "$b" -g "$g" -n 1.4 -d "$d" \
        -S "$spheres" -H 0 -R 0.99 -T 0.99 -c 0 -C 1 -q 16 -B 5 -y "$length_r" -Y "$length_t" -K "$white" \
        -1 "$d_sphere $d_sample $d_entrance 0 0.97" -2 "$d_sphere $d_sample 0 0 0.97" \
        2>/dev/null </dev/null > "$TEST_TMP/ray_trace.out"
    matches "$m_r" "$m_t" || fail "$spheres sphere(s), walls $length_r $length_t $white, a=$a b=$b g=$g: expected $m_r $m_t but $(tail -2 "$TEST_TMP/ray_trace.out")"
done <<END
1 0.6 5 0 2 50 13 6 5 5 0.97 0.04806 0.01237
1 0.95 5 0.8 2 50 13 6 2 4 0.97 0.08825 0.32958
1 0.99 3 0 2 50 13 6 2 2 0 0.41109 0.37193
1 0.99 3 0 2 50 13 6 2 2 0.97 0.37225 0.42836
1 0.99 3 0 2 50 13 6 5 5 0.97 0.34933 0.37401
1 0.999 10 0.8 4 60 20 8 5 2 0.9 0.26865 0.52002
2 0.6 5 0 2 50 13 6 5 5 0.97 0.04807 0.01125
2 0.95 5 0.8 2 50 13 6 2 4 0.97 0.11222 0.30967
2 0.99 3 0 2 50 13 6 2 2 0 0.43339 0.38701
2 0.99 3 0 2 50 13 6 2 2 0.97 0.41114 0.43635
2 0.99 3 0 2 50 13 6 5 5 0.97 0.39285 0.40067
2 0.999 10 0.8 4 60 20 8 5 2 0.9 0.32546 0.49028
END
