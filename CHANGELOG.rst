Changelog
=========

v4.0.0 (1 Jan 2027)
-------------------

Backwards-incompatible changes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*   remove the faulty power law for ``mu_s'`` (``-F 'R 500 1.0 -1.3'``).  The one for ``mu_s``
    (``-F 'P 500 1.0 -1.3'``) and the other uses of ``-F`` are unchanged
*   only ``M_R`` with a known ``a``, ``mu_a``, ``mu_s``, or ``mu_s'`` now uses the real thickness of
    the sample.  It used to assume that the sample was infinitely thick.  For example,
    ``iad -r 0.3 -F 2 -g 0.5`` now finds ``mu_a=0.033`` and not 0.194 per mm.  Add ``-t 0`` if
    nothing is transmitted
*   ``iad`` no longer guesses when only ``M_T``, or only ``M_T`` and ``g``, is known.  Add ``-a 0``
    if the sample does not scatter, or ``-a 1`` if it does not absorb
*   ``*`` means that every measurement and every known value matches.  Rows used to be marked ``*``
    even when a measurement or a known value was ignored
*   the ``M`` column in a data file is the limit on lost-light iterations, like ``-M``.  It was
    another name for the number of spheres.  Use ``S`` for that
*   ``-w`` is used for both ``M_R`` and ``M_T`` when one sphere is used at a time, unless ``-W`` is
    given.  It used to change only ``M_R``
*   ``-R`` changes only the standard for ``M_R``, and ``-T`` only the one for ``M_T``, like the ``R``
    and ``T`` columns.  Either one alone used to change both
*   a value in a column has the same limits as the option with the same letter
*   test fixtures moved from ``test/`` to ``tests/rxt/{0,1,2}_sphere``, and only a few are included
*   remove ``Spheres_Inverse_RT`` and ``Spheres_Inverse_RT2`` from ``libiad``.  Both ignored some of
    the values they were given, and could return the wrong properties without an error.  Use
    ``Inverse_RT`` and then ``Correct_For_Lost_Light``
*   ``ez_Inverse_RT`` returns error 40 when no sample matches the measurements.  It used to return
    the closest sample without an error

Data file columns
~~~~~~~~~~~~~~~~~
*   add ``j`` (reduced scattering coefficient) and ``H`` (baffles) columns
*   fix the ``e`` and ``q`` columns, which were ignored
*   fix ``A`` and ``F`` columns that come before a ``d`` column.  The thickness from the header or
    the row above was used
*   fix a ``g`` column with 1 or -1, which stopped the program
*   ``-W`` greater than 1 is refused.  The value of ``-w`` was tested by mistake

Integrating spheres
~~~~~~~~~~~~~~~~~~~
These change the optical properties found from sphere measurements.

*   lost light is found more accurately.  All of the losses must now settle, and not only the
    direct ones.  Stopping too soon made ``mu_a`` as much as 4% too large for the samples tested
*   check lost light and the sphere equations with a separate ray tracer
    (``tests/ray_trace``)
*   add ``Correct_For_Lost_Light`` to ``libiad``, so programs that use the library get the same
    results as ``iad``
*   ``mc_lost -L`` prints the lost light that ``iad`` uses.  The new ``-Q``, ``-E``, ``-F``,
    ``-f`` and ``-X`` options describe the second port, slide absorption, and the measurement
*   fix the optical thickness found from unscattered transmission at an angle (``-i`` with
    ``M_U``).  The angle outside the sample was used instead of the one inside, which made
    ``mu_a`` 12% and ``mu_s'`` 31% too large for one sample at 60 degrees
*   ``iad -i`` and ``ad -i`` no longer print a table of angles for every calculation.  Use
    ``iad -x 1024`` to see it
*   fix ``-i`` never finishing for samples with an index of 1 between slides
*   fix unscattered light when the top slide absorbs.  This changes it by less than 0.001 at
    normal incidence
*   ``iad -z`` turns the sample over for transmission with ``-G n`` and ``-G f``.  It gave the
    transmission for ``-G t`` and ``-G b``
*   test every ``-G`` option at several angles against Monte Carlo
*   read data that start on the same line as the number of measurements.  They were skipped
*   fix ``nan`` for ``-p 1``, and for two spheres when the detectors have no area
*   the wall of a sample port can have a thickness.  Use ``-y`` for its length in the reflection
    sphere, ``-Y`` for the transmission sphere, and ``-K`` for its reflectance, or columns with the
    same letters.  Ignoring a 2 mm wall made ``mu_a`` 57% too large in one example with a 12.7 mm
    port.  Nothing changes without these options
*   the temporary ``-Y`` option for diffuse losses is gone, because they are now correct.  ``-Y`` is
    the length of a port wall
*   add error 51 to ``libiad`` for a tilted beam that hits the wall of a port (marked ``P``)
*   ``struct measure_type`` in ``libiad`` is larger, so programs that use it must be compiled again
*   ``mc_lost`` has ``-y``, ``-Y``, ``-K``, and ``-W`` for port walls.  ``-c`` prints what the standard and
    an empty port look like behind them, with ``-R`` for the standard and ``-S`` for the number of spheres
*   check port walls with the ray tracer
*   fix one-sphere ``M_R`` when there is a baffle.  The first bounce was left out
    of the signals for the standard and for the open port, so a 99% standard was
    predicted to read less than 99%
*   one-sphere ``M_T`` is the signal with the sample divided by the signal with
    nothing in the sample port, so an empty port reads 1.  This matches the manual
    and the two-sphere ``M_T``.  Since v3.16.1 it was also multiplied by the
    reflectance of the wall or the standard
*   fix two-sphere ``M_R`` and ``M_T``.  Light passing between the spheres now
    includes the bounce off the wall, and only when that sphere has a baffle
*   two-sphere measurements treat unscattered light as one-sphere measurements do.
    Light passing straight through is reflected by the wall or standard in the exit
    port, or leaves if the port is open (``-C 0``).  It used to be treated as scattered
    light, and the exit port was always open.  This matters most for an open exit port
*   warn when ``-C 0`` is used but unscattered light cannot leave, because the exit port
    is closed or is narrower than the beam
*   a beam wider than the exit port is allowed when the port holds the standard
    (``-C 1``).  The standard is assumed to reflect the entire beam, with a warning
*   reject a transmission sphere wall reflectance above 1 in a data file
*   manual explains how to measure the wall reflectance with and without a baffle
*   a fit must be within about 0.1% of the measurements to be marked ``*``.  It used to
    be 1%, so some measurements that no sample can match were called successful.  Use
    ``-e 0.0001`` for the old limit
*   ``-e`` no longer changes how well lost light must settle
*   test that known samples are recovered when light is lost out the sides
*   fix ``M_T``, and ``M_R`` for two spheres, when a sphere with a baffle has the standard in its
    third port.  The gain counted too much of the light reflected by the standard.  The change is
    0.01% or less
*   fix ``M_R`` and ``M_T`` for spheres without a baffle (``-H 0``, ``1``, or ``2``).
    Light leaving the flat sample was allowed to fall back on the sample, and light
    that hits the wall first was treated as if it came from the sample
*   use the curved area of each port, the cap that it removes from the sphere,
    and not the flat area of its opening.  This matters only for large ports:
    ``M_R`` and ``M_T`` change by about 0.004 for a 25 mm port in a 76 mm sphere
*   fix the transmission sphere port diameters in the output header when the two
    spheres have different sizes

Impossible measurements
~~~~~~~~~~~~~~~~~~~~~~~
*   ``iad`` and ``iadp`` test ``M_R``, ``M_T``, and ``M_U`` in the same way and in the same order
*   light at exactly 90 degrees (``-i 90``) is refused by ``iad``, ``ad``, ``mc_lost``, and ``iadp``.
    The results were impossible, for example a reflection of -5.7
*   ``ad`` stops when the angle is wrong.  It used to continue as if the angle was zero
*   a measurement that is ``nan`` is refused on the command line and marked ``?`` in a data file
*   mark ``M_U`` ``U`` when it is more than a clear sample transmits, or when ``M_T`` is zero
*   mark ``M_T`` above 1, and ``M_R`` less than the surfaces reflect, for two spheres too.
*   with spheres, ``M_R`` can be as large as the reading for a perfectly white sample.  This is about
    1.05 for an 80% standard.  The limit was 1 for one sphere
*   mark a row ``!`` when ``M_R + M_U > 1`` and ``M_T`` was not measured
*   a clear or white sample is no longer refused because its measurements were rounded
*   remove ``MinMax_MR_MT`` and the last argument of ``measure_OK`` from ``libiad``

Inversion
~~~~~~~~~
*   choose the search the same way for every combination of measurements and known values.  Known
    values are never changed.  ``docs/search_cases.md`` has a table with all of them
*   ``-j`` keeps ``mu_s'`` constant while ``g`` changes.  It used to be ignored in many cases
*   when more is known than needed, make the errors in ``M_R`` and ``M_T`` as small as possible
    together and say so
*   stop when known values contradict each other.  A row in a data file is marked ``C``
*   mark a row ``N`` when too little is known to find an answer
*   a measurement that is missing is no longer treated as zero
*   ``M_U`` is used to check the answer when ``b`` is already known
*   include lost light when more is known than needed, even if the first fit fails
*   fix ``-r -t -a -b``, which could stop with an error before the remaining rows were done
*   fix searches that stopped at zero absorption.  They failed, or reported no
    absorption, for measurements that can be matched exactly
*   fix searches for a single optical depth in thick samples.  With one measurement and a
    known ``a``, ``mu_a``, or ``mu_s``, they could jump over the answer and mark the row ``x``.
    For example, ``iad -t 0.16 -a 0.995 -g 0.8`` failed
*   fix searches for ``a`` alone in thick samples that hardly absorb, and searches for ``g`` alone
    when the best value was between the ones that were tried.  Every search for one unknown value now
    looks over the whole range first, and is tested with many samples
*   fix searches for ``g`` with ``a``, ``b``, ``mu_a``, or ``mu_s`` that stopped at ``g=1`` or ``g=-1``.
    When nothing matches, every ``g`` is tried in turn, and the other value comes from ``M_T``
*   when two samples match exactly, the one that scatters backward less is usually chosen.  For example,
    ``iad -r 0.4 -t 0.1 -u 0.045884 -n 1.5`` finds ``g=-0.76`` and not -0.92, and ``mu_a`` changes from
    0.70 to 0.44 per mm
*   fix rows marked ``U`` when the sample does not scatter and ``M_U`` was rounded up, or when a sphere
    is used
*   fix rows marked ``r`` when the sample does not scatter and ``M_R`` was rounded down
*   replace the precomputed grid with an adaptive grid (``iad_agrid``) for initial guesses
*   refine adaptive-grid cells that bracket the measurements, not just cells
    where the model bends.  A smooth cell containing the answer used to stay
    coarse, leaving the search to start too far away to converge
*   fix ``iad -z`` reporting unscattered reflection and transmission that
    ignored absorbing slides, so forward output could not be fed back through
    the inverse
*   support ``FIND_BaG`` and ``FIND_BsG`` searches with the adaptive grid
*   add new L2_SCALED deviation metric and make it the default
*   add bounded Nelder-Mead amoeba with explicit lower/upper bounds
*   initialize the simplex in physical space using scipy-style 5% steps
*   add Monte Carlo simplex hot-start so re-inversions reuse previous solution
*   reduce MC update factor from 0.8 to 0.3
*   no longer try to rescue a failed convergence with Monte Carlo
*   accept a valid boundary-clamped solution even after the simplex hits its iteration cap
*   improved single sphere MT calc when unscattered T exits
*   reset defaults for each data point
*   ``iad`` is fully reproducible: the same input always gives the same answer,
    since the lost-light Monte Carlo starts from a fixed seed.  The standalone
    ``mc_lost`` takes ``-s`` to choose a seed, where zero draws one from the clock
*   fix searches that vary ``g`` when the answer is exactly one of the anisotropies tried first.
    Sometimes a sample that scatters backward was returned instead

Library
~~~~~~~
*   ``make clib`` builds a Python package with ``libiad`` and ``mc_lost`` for ``iadpython``
*   ``Struct_Sizes`` in ``libiad`` gives the sizes of its structures, so that other languages can
    check that their copies match
*   rewrite the minimization, root finding, and Gauss-Legendre routines from published algorithms, and
    remove two unused files (``nr_hj`` and ``nr_amotr``)
*   rename the ``nr_`` files to ``util_``.  ``nr_util`` is now ``util_alloc``, without
    the functions that were not used

Command line and output
~~~~~~~~~~~~~~~~~~~~~~~
*   add ``-U 0.01``, which shows the errors in ``mu_a``, ``mu_s'``, and ``g`` after each row when ``M_R``
    and ``M_T`` may each be wrong by 0.01.  Lost light is included.  ``Estimate_Errors`` does
    the same in ``libiad``
*   warn when ``-M`` stops the lost-light calculation while the lost light is still changing.  Such
    rows are still marked ``*``
*   stop with an error when a line in a ``.rxt`` file has a missing or extra value.  The values
    were taken from the next line, and every row after that was wrong
*   stop with an error, and not only a message, when something in a ``.rxt`` file is not a number
*   read files that give the number of measurements as ``2.00``.  This added a false first row
*   ``iad *`` processes every ``.rxt`` file matched by the glob and ignores the rest
*   accept several input files in one invocation and print each filename as it is processed
*   ``iad -z`` now prints intrinsic, derived, sphere, and calculated R/T quantities
*   ``iad -z`` prints the derived and calculated quantities to four decimals
    instead of three
*   allow incidence angle to appear in a column of ``.rxt`` files
*   when ``-w`` is given, use it for ``-W`` as well
*   tag output header with ``iad`` so the writing program is identifiable
*   clearer messages when an inversion fails
*   catch low M_R measurements early
*   suppress spurious "max R" error with double spheres

Fixes
~~~~~
*   ``ad``, ``iad``, and ``mc_lost`` exit with an error code when an option is unknown or has no
    value.  ``iad`` also does for every other error in the command line
*   fix ``-o outfile`` placed after the input filename (POSIX getopt on macOS/BSD)
*   fix missing break in ``-x`` option parsing
*   flag ``M_R + M_T > 1`` with ``!`` when no spheres are used, instead of
    silently reporting a bogus fit (e.g. ``iad -r 0.4 -t 0.7``)
*   explain failures for measurements given on the command line; nothing was
    printed before.  A single ``-r``/``-t``/``-u`` measurement now names its
    one error, while input files still get the full legend
*   give every error code its own message instead of silently printing
    nothing for the sphere, phase-function, and file errors
*   stop reporting "too many iterations" for searches that stopped early.  A
    search that gives up without matching the measurements is now ``x`` (no
    solution found) and a failed lost-light correction is ``m``; ``+`` is
    reserved for actually hitting the iteration limit
*   compare lost-light changes by magnitude in the Monte Carlo loop; a drop of
    any size used to look like convergence, mis-sizing the photon budget and
    skipping a needed iteration
*   reuse the same photon histories across Monte Carlo calls, so the change
    between iterations reflects the optical properties rather than the full
    Monte Carlo standard error
*   clear the radial arrays at the start of each Monte Carlo simulation
*   give the Monte Carlo the top and bottom slides separately.  It read only
    the top slide and applied it to both faces, so ``-G t`` modelled slides on
    both faces and ``-G b`` modelled none at all
*   stop applying ``-E`` slide absorption to a slide that ``-G`` removed;
    ``iad -G 0 -E 0.5`` asked for no slides and lost most of its light to them
*   fix the test in ``Sp_mu_RT_Flip`` that required the slide indices *and*
    the slide absorptions to differ, which no command line can produce
*   take the transmission lost-light estimate from the flipped sample for
    ``-G n`` and ``-G f``.  Adding-doubling can ignore the flip because total
    transmittance is reciprocal, but lost light is not
*   remove the unused ``MC_Lost_With_Stderr``
*   show ``AD`` rather than ``IAD`` above the iterations for ``-x 8``
*   reallocate redistribution-function cache when quadrature-point count changes
*   fix ``-q`` with many quadrature points.  Radau quadrature could not find all
    its roots above 60 points and exited; every size up to 128 now works
*   fix ``mc_lost`` build
*   fix an assertion that aborted debug builds whenever the slides absorbed;
    a photon crossing an absorbing slide weighs less than one before it has
    scattered at all
*   label the Monte Carlo tolerance in 1/mm rather than as a percentage; it is
    compared against absolute changes in ``mu_a`` and ``mu_s'``
*   report the illumination and the incidence cosine correctly in the Monte
    Carlo debug output
*   fix ``make lib`` failing with "cat: lib_ad.h: No such file or directory".
    The ``libiad.h`` rule deleted two of its own inputs and neither was a
    prerequisite, so it could not be run a second time
*   document that the ``ez_RT`` family treats slides as clear, and add a test
    that fails if it is ever called from code where slide absorption is set
*   single-sphere command-line fixes
*   improve M_T calculation
*   fix valid measurements being rejected because M_T is too big.  The limit
    ignored scattered light, so ``-C 0`` rejected every M_T, and other values of
    ``-C`` and one-sphere measurements had limits that were too low
*   improve lost-light and sphere debug output

Documentation
~~~~~~~~~~~~~
*   rewrite the README and convert it from Markdown to ``README.rst``
*   document every command-line option in the manual
*   add a troubleshooting section to the manual
*   the manual explains baffles and ports, and has the formulas for one sphere
*   the manual explains the debugging output and has a new figure for ``-G``
*   add examples of data files to the manual
*   describe the current inversion algorithm in the manual
*   correct the grammar, punctuation, and mistakes in the manual
*   ``cweave`` now produces warning-free docs; fix ``iad_src.pdf`` generation

Build, source, and tests
~~~~~~~~~~~~~~~~~~~~~~~~
*   compile with ``-O2``.  ``iad``, ``ad``, ``mc_lost``, and ``libiad`` are more than twice as fast,
    with the same results
*   fix all compiler warnings
*   ``make install`` also installs ``mc_lost``, which ``iadp`` uses
*   ``make mc_lost`` always checks whether ``mc_lost`` is out of date
*   convert ``mc_lost.c`` to a CWEB ``mc_lost.w`` source
*   rewrite C-style comments in the ``.w`` files in CWEB style
*   rename source files so that no filename contains a hyphen
*   move command-line tests out of the Makefile into shell scripts under ``tests/cli``
*   generate ``src/version.c`` with make and retire ``version.pl``
*   ``make dist`` and ``make windist`` follow the new test layout and ship
    ``iadplus``, ``iadsum``, and ``CITATION.cff``
*   remove dead code
*   tabs-to-spaces and formatting passes across CWEB sources

Python helpers
~~~~~~~~~~~~~~
*   add ``--html`` output option and docstrings to ``iadplus``
*   improve the notebooks and plots that ``iadplus`` creates
*   report a clear error when the ``iad`` executable cannot be found
*   improve ``iadsum``
*   add ``--engine iadp`` to ``iadplus`` to use the Python version of ``iad``, and
    let ``iadsum`` summarize its results
*   ``iadplus`` accepts the options for port walls (``-y``, ``-Y``, and ``-K``)
*   ``iadplus`` and ``iadsum`` use the ``d`` column for the thickness of the sample, and not a ``D``
    column before it
*   the links in a report are never to the repository that has the measurements
*   ``iadplus`` repeats the analysis when the measurements have changed.  It used to show the
    old results beside the new measurements
*   ``iadplus`` refuses files that would overwrite each other's reports
*   ``iadplus`` and ``iadsum`` find the thickness when a comment has the letter ``d``, when column
    labels are run together, and when ``-l`` leaves out rows
*   ``iadplus`` graphs only what was measured when there is just one measurement
*   ``iadplus`` and ``iadsum`` label wavelengths below 300nm correctly
*   ``iadplus`` works with a negative ``-g``, with ``--dir .``, and with files that have
    Greek letters or are not UTF-8
*   ``iadplus`` returns an error code when it cannot make a report, and refuses ``-o`` and ``-v``
*   ``iadsum`` leaves out quantities that were not measured, and accepts report names with Greek letters
*   ``iadplus --error 0.01`` adds error bars, which show how much ``mu_a``, ``mu_s'``, and ``g`` change
    when M_R and M_T are each off by 0.01
*   HTML reports show formulas instead of LaTeX
*   reports by ``iadplus`` start with how many rows were fitted, and what to check for the others
*   ``iadplus`` writes all results to a ``.csv`` file, including the scattering coefficient, albedo, and
    optical thickness
*   ``iadplus`` repeats the analysis when another version of ``iad`` is installed
*   HTML reports by ``iadplus`` are a single file that includes the graphs
*   long lines fit on the page in PDF reports, and graphs of constant values do not show rounding errors
*   correct the DOI of ``iad``

v3.16.3 (15 May 2024)
---------------------
*   fixed bug that discarded info from "g" input column
*   improved readme

v3.16.2 (23 Apr 2024)
---------------------
*   fixed bug in mc_lost affecting lost light estimation
*   force one MC run when port sizes are present
*   revised manual
*   add wavelength constraints -l '500 600' to limit processing
*   allow reduced scattering to be specified with -j
*   better checks for out of date redistribution matrix
*   exit properly with bad header
*   reduce max iterations to 100
*   include mc_test.c in distribution
*   show line number for bad .rxt entry
*   invalidate h calc when angles change
*   build targets for test programs
*   better debug -x 1 output
*   improved iadsum
*   improved iadplus 
*   made mc_lost as standalong executable
*   made forward calculation work with no spheres
*   improved g spacing in grid
*   better support for m.u measurements

v3.16.1 (25 Mar 2024)
---------------------
*   clarify and revise single sphere effects
*   avoid MC for failed 1 parameter searches
*   change 'empty' -> 'entrance' or 'empty' -> 'third' as appropriate
*   enable constraints in rxt files
*   fix command line regression of constraints
*   improve -x 2 debugging for grid generation
*   improve Valid_Grid
*   add -J to generate grid for plotting
*   improvements to iadplus

v3.16.0 (16 Mar 2024)
---------------------
*   flexible columns input files!
*   add -w and -W command line options
*   include MC lost light in -z calculations
*   include MC lost light in 1 parameter searches
*   better support for overwriting r&t file data from command-line
*   first version of python wrapper iadplus
*   add more simple checks for bad r & t values

v3.15.1 (4 Mar 2024)
--------------------
*   add -x 1 support back for debugging
*   add -L 633 to set wavelength to 633nm
*   fix building docs/iad_src.pdf
*   add separate mc_test and mc_lost_test
*   improve -x debugging
*   allow more constraint situations
*   remove unused code

v3.15.0 (2 Mar 2024)
--------------------
*   support for spheres with no baffles
*   better help message
*   works better with extreme anisotropies
*   clarify MT calculations
*   improve header in output file

v3.14.5 (5 Feb 2024)
--------------------
*   improve command line parameter handling
*   fix URU calc for oblique angles
*   use exit(EXIT_SUCCESSS) and exit(EXIT_FAILURE) consistently
*   detab more files
*   add mctest target

v3.14.4 (1 Feb 2024)
--------------------
*   fix lost diffuse light code
*   dramatically improve the look of generated .c and .h files
*   remove Mathematica support
*   Makefile cleanup
*   add test for lost light calculation
*   use POSIX getopt
*   use M_PI instead of number
*   add test code for lost light estimation
*   fix oblique test code

v3.14.3 (31 Jan 2024)
---------------------
*   produce 64-bit windows executable since
*   32-bit triggered false positive virus detection

v3.14.1 (30 Jan 2024)
---------------------
*   no longer toss correct solution in some cases
*   only calculate redistribution matrix when needed
*   improve debug comments
*   start stripping tabs from cweb files

v3.14.0 (25 Jan 2024)
---------------------
*   fix handling of slides (@anishabahl)
*   fix github build
*   improve Makefile
*   warn on bad sphere wall reflectivity

v3.13.2 (24 Jan 2024)
---------------------
*   fix port size normalization (@jgroehl)
*   update copyright year

v3.13.1 (24 Jan 2024)
---------------------
*   left debugging statements in

v3.13.0 (24 Jan 2024)
---------------------
*   add -1 feature for parameters in .rxt files

v3.12.1 (26 May 2023)
---------------------
*   bump version to get zenodo links correct

v3.12.0 (26 May 2023)
----------------------
*   add continuous building (@tvercat)
*   improve cweave/ctwill processing (@ascherer)
*   add CITATION.cff to base level of repository
*   add DOI for citation purposes
*   added badges to README page (whee!)

v3.11.6 (18 Nov 2021)
---------------------
*   fix initialization for couple of corner cases (finding just g)
*   found while adding tests to iadpython.

v3.11.5 (7 Nov 2020)
--------------------
*   fix initialization problem when using ad_layers

v3.11.4 (15 Oct 2019)
---------------------
*   solve compilation problem on Raspberry Pi by adding -fsigned-char complier option
*   touch .c and .h files in Makefile to avoid needing ctangle

v3.11.3 (21 Aug 2019)
---------------------
*   improve an error message when using -F
*   add command-line option to specify search explicitly
*   improve help message

v3.11.2 (29 Mar 2019)
---------------------
*   Add separate License file
*   Make copyright notices consistent
*   Add some basic hints to the README.md for Windows users
*   Update the doc/CHANGELOG

v3.11.1 (28 Mar 2019)
---------------------
*   The main change in this release is that windows executables can now be built with MinGW-w64 and tested under Wine.

v3.10.3 (3 July 2018)
---------------------
*   This release mostly improves packaging so that everything compiles cleanly on MacOS X and linux.
*   Improved tests and fixed a few minor bugs in the frameworks
*   Improved information presented during debugging.

v3.10.2 (2 Nov 2017)
--------------------
*   This version adds header files needed to install libiad that formerly needed to be generated with ctangle.

v3.10.1 (2 Nov 2017)
--------------------
*   This version now includes .c and .h files that are generated using the ctangle program. The program should build cleanly on unix/macos platforms.
