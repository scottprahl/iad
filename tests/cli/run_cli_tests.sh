#!/bin/sh

set -eu

case "${1:-full}" in
    veryshort)
        "$(dirname "$0")/test_iad_basic.sh" --veryshort
        ;;
    basic)
        "$(dirname "$0")/test_iad_basic.sh"
        "$(dirname "$0")/test_iad_forward.sh"
        "$(dirname "$0")/test_iad_no_sphere.sh"
        "$(dirname "$0")/test_iad_one_sphere_no_mc.sh"
        "$(dirname "$0")/test_iad_two_sphere_no_mc.sh"
        "$(dirname "$0")/test_iad_one_sphere.sh"
        "$(dirname "$0")/test_iad_two_sphere.sh"
        "$(dirname "$0")/test_iad_ray_trace.sh"
        "$(dirname "$0")/test_iad_oblique.sh"
        "$(dirname "$0")/test_iad_oblique_slides.sh"
        "$(dirname "$0")/test_iad_search_cases.sh"
        "$(dirname "$0")/test_iad_damaged_files.sh"
        "$(dirname "$0")/test_iad_terse.sh"
        "$(dirname "$0")/test_iad_unscattered.sh"
        "$(dirname "$0")/test_iad_files.sh"
        "$(dirname "$0")/test_iad_convergence.sh"
        "$(dirname "$0")/test_iad_options.sh"
        "$(dirname "$0")/test_iad_order.sh"
        "$(dirname "$0")/test_iad_slides.sh"
        "$(dirname "$0")/test_ez_rt_callers.sh"
        "$(dirname "$0")/test_ad_basic.sh"
        "$(dirname "$0")/test_exit_codes.sh"
        "$(dirname "$0")/test_iad_uncertainty.sh"
        "$(dirname "$0")/test_iad_limit.sh"
        "$(dirname "$0")/test_iad_thick_search.sh"
        "$(dirname "$0")/test_iad_one_parameter.sh"
        "$(dirname "$0")/test_iad_two_parameter.sh" \
        "$(dirname "$0")/test_iad_bad_measurements.sh"
        ;;
    full)
        "$(dirname "$0")/run_cli_tests.sh" basic
        ;;
    long)
        # Monte Carlo work, too slow for the short suite
        "$(dirname "$0")/test_mc_slides.sh"
        "$(dirname "$0")/test_iad_port_wall.sh"
        "$(dirname "$0")/test_mc_port_wall.sh"
        ;;
    batch)
        shift
        "$(dirname "$0")/test_iad_files.sh" --batch "$@"
        ;;
    *)
        echo "usage: $0 [veryshort|basic|full|long|batch]" >&2
        exit 2
        ;;
esac
