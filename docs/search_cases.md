# Which search should be done?

A sample has three unknowns: a, b, and g. Each measurement and each constraint removes one.
There are 48 combinations of constraints and 7 sets of measurements, but only 16 different cases for the constraints:

* any two of `-a`, `-b`, `-A` (mu_a), and `-F` (mu_s) fix both a and b
* `-j` (mu_s') with g known is the same as `-F`; without g it links mu_s and g

## Rules

1. **Constraints are never changed.** Everything the user gives is held fixed. `-j` holds mu_s(1-g).
2. **Constraints that contradict each other are an error.** `iad` stops when they are on the command line. When they
   come from columns in a data file, that row gets its own mark and the other rows are still done.
3. **M_U fixes b.** If b is already known then M_U is a check. M_U = 0 means that it was not measured.
4. **A missing measurement is not zero.** A measured M_T of zero means that the sample is opaque (infinite b, unless
   the constraints fix b). A missing M_T says nothing.
5. **If there are too many unknowns,** assume g=0, and then infinite b if there are still too many. A known a, mu_a, mu_s,
   or mu_s' is used with the real thickness.
6. **Refuse** M_T alone with nothing known but g, because a=0 and a=1 give very different answers. Refuse M_U alone unless
   a constraint gives the albedo. The row gets its own mark.
7. **If there are too many measurements,** minimize the errors in M_R and M_T together and say that it was done.
8. **`*` means that every measurement and every constraint is matched,** including M_U.

## Steps

All steps are done.

Each step is made in `iad` and `iadp` together, with its rows of the table as tests and in `make parity`.

1. Tests: turn the table into a test for each program, with values that agree and values that do not.
2. Record which measurements were given (`iad_type.w`, `iad_io.w`, `iad_main.w`), so missing and zero differ. This also
   fixes M_T alone when the index is not 1.
3. Reduce the constraints to one of the 16 cases in one place, and stop if they contradict each other.
4. Replace `determine_search` with the table below.
5. Score M_R and M_T together when there are extra measurements, and check everything before marking `*`.
6. Searches that do not exist yet: b with a and mu_s' known, and the others that hold mu_s(1-g) while g varies.
7. M_R alone with a known a, mu_a, mu_s, or mu_s' uses the real thickness.
8. Fix `-r -t -a -b`, which can stop `iad` with an error before the remaining rows are done.
9. Update the manual (`-j`, single measurements, the meaning of each mark), `iad -h`, and both changelogs.

What changes for existing users: step 7 changed 10 expected results in `test_iad_basic.sh` (`-r` with `-a`, `-F`, or
`-A`). A very thick sample then needs a large `-d` or a measured M_T of 0. No data file in `tests/rxt` has only M_R together
with a column that constrains it. Rows that were `*` while missing a measurement or constraint will no longer be `*`.

With spheres and lost light, the values usually disagree until the lost light is included. When more is known than needed,
the correction is therefore done even if the first fit fails, and only the last fit is judged.

When mu_s' is known and g is not, two samples can match exactly. With M_R, M_T, and mu_s'=0.8, both mu_a=0.40, g=0.5 and
mu_a=0.54, g=-0.22 do. The search looks for forward scattering first. With M_R, mu_a, and mu_s', the reflectance hardly
depends on g (less than 0.001 for g between 0.35 and 0.99 in the test case), so the g that is found means little.

Not included: problems with more than one exact answer (item 24 in `PLAN.md`), and `-s`, which still forces a search.

## The table

**Case:** *under* means that something must be assumed (shown in parentheses), *exact* that there is one answer,
and *over +n* that there are n more values than needed.

**iad now** and **iadp now** show the result and the search used today:

* *ok*: the proposed search is done, and `*` is given only when everything matches

Test: a=0.8, b=2, g=0.5, n=1.4, 1 mm thick, no slides, spheres, or lost light. The contradictory
case uses the same constraints with measurements for a=0.7, b=2.5, and g=0.3.

### M_R

| Known | Case | Search | iad now | iadp now |
|---|---|---|---|---|
| - | under | find a (g=0, b=inf) | ok (A) | ok (A) |
| a | under | find b (g=0) | ok (B) | ok (B) |
| b | under | find a (g=0) | ok (A) | ok (A) |
| mu_a | under | find mu_s (g=0) | ok (Bs) | ok (Bs) |
| mu_s | under | find mu_a (g=0) | ok (Ba) | ok (Ba) |
| mu_s' | under | find mu_a (g=0) | ok (Ba) | ok (Ba) |
| a, b | exact | find g | ok (G) | ok (G) |
| a, mu_s' | exact | find g | ok (G) | ok (G) |
| b, mu_s' | exact | find g | ok (G) | ok (G) |
| mu_a, mu_s' | exact | find g | ok (G) | ok (G) |
| g | under | find a (b=inf) | ok (A) | ok (A) |
| g, a | exact | find b | ok (B) | ok (B) |
| g, b | exact | find a | ok (A) | ok (A) |
| g, mu_a | exact | find mu_s | ok (Bs) | ok (Bs) |
| g, mu_s or mu_s' | exact | find mu_a | ok (Ba) | ok (Ba) |
| g, a, b | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |

### M_T

| Known | Case | Search | iad now | iadp now |
|---|---|---|---|---|
| - | under | refuse: ask for `-a 0` or `-a 1` | ok () | ok () |
| a | under | find b (g=0) | ok (B) | ok (B) |
| b | under | find a (g=0) | ok (A) | ok (A) |
| mu_a | under | find mu_s (g=0) | ok (Bs) | ok (Bs) |
| mu_s | under | find mu_a (g=0) | ok (Ba) | ok (Ba) |
| mu_s' | under | find mu_a (g=0) | ok (Ba) | ok (Ba) |
| a, b | exact | find g | ok (G) | ok (G) |
| a, mu_s' | exact | find g | ok (G) | ok (G) |
| b, mu_s' | exact | find g | ok (G) | ok (G) |
| mu_a, mu_s' | exact | find g | ok (G) | ok (G) |
| g | under | refuse: ask for `-a 0` or `-a 1` | ok () | ok () |
| g, a | exact | find b | ok (B) | ok (B) |
| g, b | exact | find a | ok (A) | ok (A) |
| g, mu_a | exact | find mu_s | ok (Bs) | ok (Bs) |
| g, mu_s or mu_s' | exact | find mu_a | ok (Ba) | ok (Ba) |
| g, a, b | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |

### M_U

| Known | Case | Search | iad now | iadp now |
|---|---|---|---|---|
| - | under | refuse: M_U gives only b | ok () | ok () |
| a | under | nothing to find; check the fit (g=0) | ok (NOTHING) | ok (NOTHING) |
| b | under | refuse: M_U gives only b | ok () | ok () |
| mu_a | under | nothing to find; check the fit (g=0) | ok (NOTHING) | ok (NOTHING) |
| mu_s | under | nothing to find; check the fit (g=0) | ok (NOTHING) | ok (NOTHING) |
| mu_s' | under | nothing to find; check the fit (g=0) | ok (NOTHING) | ok (NOTHING) |
| a, b | under | nothing to find; check the fit (g=0) | ok (NOTHING) | ok (NOTHING) |
| a, mu_s' | exact | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| b, mu_s' | under | nothing to find; check the fit (g=0) | ok (NOTHING) | ok (NOTHING) |
| mu_a, mu_s' | exact | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g | under | refuse: M_U gives only b | ok () | ok () |
| g, a | exact | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, b | under | refuse: M_U gives only b | ok () | ok () |
| g, mu_a | exact | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, mu_s or mu_s' | exact | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, a, b | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |

### M_R M_T

| Known | Case | Search | iad now | iadp now |
|---|---|---|---|---|
| - | under | find a, b (g=0) | ok (AB) | ok (AB) |
| a | exact | find b, g | ok (BG) | ok (BG) |
| b | exact | find a, g | ok (AG) | ok (AG) |
| mu_a | exact | find mu_s, g | ok (BsG) | ok (BsG) |
| mu_s | exact | find mu_a, g | ok (BaG) | ok (BaG) |
| mu_s' | exact | find mu_a, g | ok (BaG) | ok (BaG) |
| a, b | over +1 | find g | ok (G) | ok (G) |
| a, mu_s' | over +1 | find g | ok (G) | ok (G) |
| b, mu_s' | over +1 | find g | ok (G) | ok (G) |
| mu_a, mu_s' | over +1 | find g | ok (G) | ok (G) |
| g | exact | find a, b | ok (AB) | ok (AB) |
| g, a | over +1 | find b | ok (B) | ok (B) |
| g, b | over +1 | find a | ok (A) | ok (A) |
| g, mu_a | over +1 | find mu_s | ok (Bs) | ok (Bs) |
| g, mu_s or mu_s' | over +1 | find mu_a | ok (Ba) | ok (Ba) |
| g, a, b | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |

### M_R M_U

| Known | Case | Search | iad now | iadp now |
|---|---|---|---|---|
| - | under | find a (g=0) | ok (A) | ok (A) |
| a | exact | find g | ok (G) | ok (G) |
| b | under | find a (g=0) | ok (A) | ok (A) |
| mu_a | exact | find g | ok (G) | ok (G) |
| mu_s | exact | find g | ok (G) | ok (G) |
| mu_s' | exact | find g | ok (G) | ok (G) |
| a, b | over +1 | find g | ok (G) | ok (G) |
| a, mu_s' | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| b, mu_s' | over +1 | find g | ok (G) | ok (G) |
| mu_a, mu_s' | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g | exact | find a | ok (A) | ok (A) |
| g, a | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, b | over +1 | find a | ok (A) | ok (A) |
| g, mu_a | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, mu_s or mu_s' | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, a, b | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |

### M_T M_U

| Known | Case | Search | iad now | iadp now |
|---|---|---|---|---|
| - | under | find a (g=0) | ok (A) | ok (A) |
| a | exact | find g | ok (G) | ok (G) |
| b | under | find a (g=0) | ok (A) | ok (A) |
| mu_a | exact | find g | ok (G) | ok (G) |
| mu_s | exact | find g | ok (G) | ok (G) |
| mu_s' | exact | find g | ok (G) | ok (G) |
| a, b | over +1 | find g | ok (G) | ok (G) |
| a, mu_s' | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| b, mu_s' | over +1 | find g | ok (G) | ok (G) |
| mu_a, mu_s' | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g | exact | find a | ok (A) | ok (A) |
| g, a | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, b | over +1 | find a | ok (A) | ok (A) |
| g, mu_a | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, mu_s or mu_s' | over +1 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, a, b | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |

### M_R M_T M_U

| Known | Case | Search | iad now | iadp now |
|---|---|---|---|---|
| - | exact | find a, g | ok (AG) | ok (AG) |
| a | over +1 | find g | ok (G) | ok (G) |
| b | over +1 | find a, g | ok (AG) | ok (AG) |
| mu_a | over +1 | find g | ok (G) | ok (G) |
| mu_s | over +1 | find g | ok (G) | ok (G) |
| mu_s' | over +1 | find g | ok (G) | ok (G) |
| a, b | over +2 | find g | ok (G) | ok (G) |
| a, mu_s' | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| b, mu_s' | over +2 | find g | ok (G) | ok (G) |
| mu_a, mu_s' | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g | over +1 | find a | ok (A) | ok (A) |
| g, a | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, b | over +2 | find a | ok (A) | ok (A) |
| g, mu_a | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, mu_s or mu_s' | over +2 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
| g, a, b | over +3 | nothing to find; check the fit | ok (NOTHING) | ok (NOTHING) |
