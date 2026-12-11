"""imageruler2d.py  in.csv out.txt scheme
Minimum length scales of a 2D x-y layout with imageruler (v0.3.0); called by fd3_minFeature2d.m.

Arguments (all required):
  in.csv   2D 0/1 matrix, comma separated (1 = silicon = solid, 0 = air = void); rows = x,
           columns = y. Used as given (mirroring, waveguide and outer air added by the caller).
  out.txt  receives one line "scheme solid_px void_px" (length scales in pixels).
  scheme   NONE or LARGE_FEATURE_EDGES_STRICT (imageruler.IgnoreScheme member name).
           One scheme per call.

Uses imageruler.minimum_length_scale(x, periodic=(False, False), ignore_scheme=...), which
returns the largest diameter of an approximately circular brush for which opening the solid
(void) phase produces no violations. NONE ignores no violations; LARGE_FEATURE_EDGES_STRICT is
the scheme of T.pass140_ruler in fd3_minFeature2d.m.

Exit status: 0 success, 2 bad arguments or input (message on stderr), otherwise a Python
exception. Timeouts are handled by the caller.
"""
import sys

import numpy as np
import imageruler

SCHEMES = {
    "NONE": imageruler.IgnoreScheme.NONE,
    "LARGE_FEATURE_EDGES_STRICT": imageruler.IgnoreScheme.LARGE_FEATURE_EDGES_STRICT,
}

if len(sys.argv) != 4 or sys.argv[3] not in SCHEMES:
    sys.stderr.write("usage: imageruler2d.py in.csv out.txt {%s}\n" % "|".join(SCHEMES))
    sys.exit(2)

a = np.loadtxt(sys.argv[1], delimiter=",", ndmin=2)
if a.ndim != 2 or not np.all((a == 0) | (a == 1)):
    sys.stderr.write("in.csv must be a 2D 0/1 matrix (1 = silicon)\n")
    sys.exit(2)
x = a.astype(bool)
s, v = imageruler.minimum_length_scale(x, periodic=(False, False), ignore_scheme=SCHEMES[sys.argv[3]])
with open(sys.argv[2], "w") as f:
    f.write(f"{sys.argv[3]} {s} {v}\n")
