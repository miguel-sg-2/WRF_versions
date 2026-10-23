#!/bin/bash
# wrf_env.sh -- runtime environment for the WRF build on Kestrel
# Usage: source /path/to/wrf_env.sh   (in your shell or at the top of your job script)

module load cpe-stack/25.03
module load PrgEnv-gnu/8.6.0
module load craype-x86-spr
# Cray HDF5/NetCDF must stay unloaded: WRF was linked against the spack libraries
module unload cray-hdf5 cray-netcdf cray-hdf5-parallel cray-netcdf-hdf5parallel 2>/dev/null

SPACK=/nopt/nlr/apps/kestrel-cpu/spack/envs/sw26.05/opt/gcc-13.2.1
HDF5_ROOT=$SPACK/hdf5-1.14.6-l2tg54n6of22r6zrk2gqn642dp4zlu3s
NETCDF_C_ROOT=$SPACK/netcdf-c-4.9.3-npmm3um432kiufsqrbujwrtsbxvojnjm
PNETCDF_ROOT=$SPACK/parallel-netcdf-1.14.1-oicnrtqxh3g7n6z6xfu7tvorvnsp4hc5

# The wrf.exe rpath already points here; these also make ncdump/h5dump use the same libraries
export PATH=$NETCDF_C_ROOT/bin:$HDF5_ROOT/bin:$PNETCDF_ROOT/bin${PATH:+:$PATH}
export LD_LIBRARY_PATH=$HDF5_ROOT/lib:$NETCDF_C_ROOT/lib:$PNETCDF_ROOT/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}

# WRF needs an unlimited stack at run time (not at build time)
ulimit -s unlimited

