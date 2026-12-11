# GNU Octave compatibility

The CPU code paths (2D engine, 3D reference core, design parameterization of the example, most tests) also run under GNU Octave 8.4 when
this folder is on the path. `setupPaths` does not add it.

It provides minimal versions of `gather`, `string`, `contains`, `decomposition` and of `save` accepting `-v7.3`. GPU, CUDA-core and
parallel-pool code needs MATLAB.
