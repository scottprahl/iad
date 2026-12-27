#!/bin/sh

. "$(dirname "$0")/lib.sh"

announce "iad file workflow cases"

copy_fixture() {
    src=$1
    dest=$2
    cp "$ROOT_DIR/tests/rxt/$src" "$TEST_TMP/$dest"
}

run_file_case() {
    input=$1
    output=$2
    shift 2
    "$IAD_EXECUTABLE" -M 0 -q 4 "$@" "$input" > "$TEST_TMP/file_case.out" 2>&1 || {
        cat "$TEST_TMP/file_case.out" >&2
        fail "iad file case failed for $input"
    }
    assert_exists "$output"
    assert_contains "$output" "*"
}

# usage: test_iad_files.sh --batch [directory] [default|nomc]
# Every file is processed.  Some of those in a problems directory cannot be read, and that is allowed.
if [ "${1:-}" = "--batch" ]; then
    batch_dir=${2:-tests/rxt}
    batch_mode=${3:-default}
    case "$batch_mode" in
        default|nomc) ;;
        *) fail "unknown batch mode: $batch_mode" ;;
    esac
    cd "$ROOT_DIR"
    [ -d "$batch_dir" ] || fail "no directory $batch_dir"
    case "$batch_dir" in
        tests/rxt*) echo "only the files that are shipped with iad are used" >&2 ;;
    esac

    manifest="$TEST_TMP/rxt_files.txt"
    find "$batch_dir" -type f -name "*.rxt" | sort > "$manifest"
    [ -s "$manifest" ] || fail "no files in $batch_dir"
    export IAD_EXECUTABLE ROOT_DIR
    xargs -P "${TEST_JOBS:-4}" -n 1 "$CLI_DIR/test_iad_files.sh" --one "$batch_mode" < "$manifest" ||
        fail "some files in $batch_dir could not be processed"
    echo "processed $(wc -l < "$manifest" | tr -d ' ') .rxt files" >&2
    exit 0
fi

if [ "${1:-}" = "--one" ]; then
    cd "$ROOT_DIR"
    base=$(basename "$3")
    cp "$3" "$TEST_TMP/$base"

    opts="-q 4"
    [ "$2" = "nomc" ] && opts="-M 0 $opts"
    case "$base" in
        fairway_A.rxt|fairway_E.rxt) opts="-c 0 -M 0 -q 4" ;;
        royston9_D.rxt) opts="-e 0.005 $opts" ;;
        thinh*) opts="-c 0 $opts" ;;
        tio2_vis.rxt|royston1.rxt) opts="-M 0 -q 4" ;;
        ville1.rxt) opts="-a 0 $opts" ;;
    esac

    cd "$TEST_TMP"
    # shellcheck disable=SC2086
    if "$IAD_EXECUTABLE" $opts "$base" > stdout 2>&1; then
        assert_exists "${base%.rxt}.txt"
        echo "iad $opts $3" >&2
    else
        case "$3" in
            */problems/*) echo "iad $opts $3: cannot be read" >&2 ;;
            *) cat stdout >&2; fail "iad $opts $3" ;;
        esac
    fi
    exit 0
fi

copy_fixture "0_sphere/basic_A.rxt" "basic_A.rxt"
copy_fixture "1_sphere/vio_A.rxt" "vio_A.rxt"
copy_fixture "1_sphere/sample_C.rxt" "sample_C.rxt"
echo "not an rxt file" > "$TEST_TMP/notes.txt"

(
    cd "$TEST_TMP"
    run_file_case basic_A.rxt basic_A.txt
    run_file_case vio_A explicit_vio_A.txt -o explicit_vio_A.txt
    "$IAD_EXECUTABLE" -M 0 -q 4 vio_A.rxt sample_C.rxt notes.txt > multiple.out 2>&1
)
assert_exists "$TEST_TMP/vio_A.txt"
assert_exists "$TEST_TMP/sample_C.txt"
assert_not_exists "$TEST_TMP/notes.txt.txt"

rm -f "$TEST_TMP/vio_A.txt" "$TEST_TMP/sample_C.txt"
(
    cd "$TEST_TMP"
    "$IAD_EXECUTABLE" -M 0 -q 4 * > glob.out 2>&1
)
assert_exists "$TEST_TMP/basic_A.txt"
assert_exists "$TEST_TMP/vio_A.txt"
assert_exists "$TEST_TMP/sample_C.txt"
assert_not_exists "$TEST_TMP/notes.txt.txt"
