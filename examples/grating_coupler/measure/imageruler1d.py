"""imageruler1d.py  in.csv out.txt
Minimum length scales of a 1D layout with imageruler (v0.3.0); called by minFeature1d.m.
in.csv: one row of 0/1 (1 = silicon = solid), including the attached waveguide and outer air.
The row is tiled 16 times along y, which is treated as periodic.
out.txt: one line "scheme solid_px void_px" per ignore scheme.
"""
import sys
import numpy as np
import imageruler

row = np.loadtxt(sys.argv[1], delimiter=",").astype(bool).ravel()
x = np.tile(row[None, :], (16, 1))
with open(sys.argv[2], "w") as f:
    for sch in [imageruler.IgnoreScheme.NONE, imageruler.IgnoreScheme.LARGE_FEATURE_EDGES_STRICT]:
        s, v = imageruler.minimum_length_scale(x, periodic=(True, False), ignore_scheme=sch)
        f.write(f"{sch.value} {s} {v}\n")
