List of things that might or might not ever be done
===================================================

* add a warning or an error when `-G n` or `-G f` is used with two spheres

* show the sphere calculations (`-x 128`) for two spheres

* use or remove `-x 256` and `-x 512`, which print nothing

* light at an angle is inaccurate for extremely thick samples that absorb almost nothing.
  `ad -a 1 -b 10000 -g 0.9 -n 1.4 -i 40 -q 12` gives a total transmission of -0.016.  It is fine for
  `-b 100` and without `-i`.  `iadp` does the same.  Rounding errors may build up as layers are doubled

* the largest allowed `M_R` ignores the wall of the sample port.  It is too small only for a nearly perfect
  white sample, a standard of 95% or darker, and a thick white wall.  For an 80% standard and a 5 mm wall it is
  1.057 but should be 1.075

Done in version 4.0.0
---------------------

* revise manual

* carefully review all the weird slide configurations

* add slide configurations to mc_lost.w

* add section on debug search commands

* add section on baffles

* add section on trouble-shooting

* add section on using free form input

* add section on command line options

* add section on spheres
