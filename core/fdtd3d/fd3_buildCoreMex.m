function fd3_buildCoreMex(nvcc, arch)
%FD3_BUILDCOREMEX  Compile the CUDA core fd3_core_mex.cu with MEXCUDA.
%   FD3_BUILDCOREMEX() takes nvcc from the environment variable MW_NVCC_PATH, or from the system
%   path if it is not set, and uses -arch=sm_XY from the ComputeCapability of the currently
%   selected GPU. The MEX file is written next to this file.
%   FD3_BUILDCOREMEX(NVCC, ARCH) sets them explicitly (e.g. ARCH = 'sm_89'; empty = default).
%
%   tests/fdtd3d/fd3_t12_mexRerun compares the compiled core with the reference core.
if nargin < 1 || isempty(nvcc)
    nvcc = getenv('MW_NVCC_PATH');
    if isempty(nvcc), [st, nvcc] = system('command -v nvcc'); nvcc = strtrim(nvcc); if st ~= 0, nvcc = ''; end, end
end
if nargin < 2 || isempty(arch)
    cc = gpuDevice().ComputeCapability;                 % e.g. '7.5'
    arch = ['sm_' strrep(cc, '.', '')];
end
assert(isfile(nvcc), 'fd3_buildCoreMex: nvcc not found: %s', nvcc);
setenv('MW_NVCC_PATH', nvcc);
here = fileparts(mfilename('fullpath'));
fprintf('fd3_buildCoreMex: nvcc = %s,-arch=%s\n', nvcc, arch);
mexcuda('-v', '-outdir', here, sprintf('NVCCFLAGS=$NVCCFLAGS -arch=%s -O3 -lineinfo', arch), ...
    fullfile(here, 'fd3_core_mex.cu'));
end
