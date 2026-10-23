#!/bin/bash
# =============================================================================
# build_wrf_kestrel.sh
# Build your own WRF with the Cray GNU toolchain (PrgEnv-gnu / GCC 13) on
# Kestrel, reusing the dependency stack from the working wrf-4.5.1 install.
#
# Usage (run on a COMPUTE node, not a login node):
#   srun -A <account> --pty --mem=32G --cpus-per-task=8 --time=04:00:00 bash
#   ./build_wrf_kestrel.sh /path/to/WRF
#
# Optional environment overrides:
#   WRF_CONFIG_OPT=34   number of the gfortran "dmpar" entry in ./configure menu
#   WRF_NEST_OPT=1      nesting option (1 = basic)
#   WRF_CASE=em_real    argument passed to ./compile
#   J="-j 4"            parallel make; use J="-j 1" if you see compiler crashes
#   USE_PNETCDF=0       set to 1 to enable parallel-netcdf (PNETCDF)
#   CLEAN_FIRST=1       set to 0 to skip ./clean -a
# =============================================================================
set -eo pipefail

WRF_SRC="$(realpath "${1:-$PWD}")"
WRF_CONFIG_OPT="${WRF_CONFIG_OPT:-34}"
WRF_NEST_OPT="${WRF_NEST_OPT:-1}"
WRF_CASE="${WRF_CASE:-em_real}"
export J="${J:--j 4}"
USE_PNETCDF="1" # "${USE_PNETCDF:-0}"
CLEAN_FIRST="1" # "${CLEAN_FIRST:-1}"

# ----------------------------------------------------------------------------
# 1. Modules (from the reference modulefile)
# ----------------------------------------------------------------------------
# Make the `module` command available in non-interactive shells
if ! type module >/dev/null 2>&1; then
  for f in /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash /etc/profile.d/lmod.sh; do
    [ -f "$f" ] && source "$f" && break
  done
fi

module load cpe-stack/25.03
module load PrgEnv-gnu/8.6.0
module load craype-x86-spr
module load jasper/4.2.8

module unload cray-hdf5 cray-netcdf cray-hdf5-parallel cray-netcdf-hdf5parallel 2>/dev/null
module list | grep -i -E "hdf5|netcdf" || echo "no cray hdf5/netcdf loaded: good"

module list

# ----------------------------------------------------------------------------
# 2. Dependency paths (from the reference modulefile)
# ----------------------------------------------------------------------------
SPACK=/nopt/nlr/apps/kestrel-cpu/spack/envs/sw26.05/opt/gcc-13.2.1
HDF5_ROOT=$SPACK/hdf5-1.14.6-l2tg54n6of22r6zrk2gqn642dp4zlu3s
NETCDF_C_ROOT=$SPACK/netcdf-c-4.9.3-npmm3um432kiufsqrbujwrtsbxvojnjm
PNETCDF_ROOT=$SPACK/parallel-netcdf-1.14.1-oicnrtqxh3g7n6z6xfu7tvorvnsp4hc5
NETCDF_F_ROOT=/nopt/nlr/apps/kestrel-cpu/software/wrfRHEL9/wrf-4.5.1-craype-gnu/install/deps/netcdf-fortran-4.6.2



for d in "$HDF5_ROOT" "$NETCDF_C_ROOT" "$PNETCDF_ROOT" "$NETCDF_F_ROOT"; do
  [ -d "$d" ] || { echo "ERROR: dependency directory not found: $d"; exit 1; }
done
[ -f "$WRF_SRC/configure" ] || { echo "ERROR: $WRF_SRC is not a WRF source directory (no ./configure)"; exit 1; }

for r in "$HDF5_ROOT" "$NETCDF_C_ROOT" "$PNETCDF_ROOT" "$NETCDF_F_ROOT"; do
  export PATH="$r/bin:$PATH"
  export LD_LIBRARY_PATH="$r/lib:$LD_LIBRARY_PATH"
  export LIBRARY_PATH="$r/lib:$LIBRARY_PATH"
  export CPATH="$r/include:$CPATH"
done

# ----------------------------------------------------------------------------
# 3. Merge NetCDF-C and NetCDF-Fortran into one prefix (WRF expects a single
#    $NETCDF containing both include/ and lib/)
# ----------------------------------------------------------------------------
NETCDF_MERGED="$(dirname "$WRF_SRC")/netcdf_merged_$(basename "$WRF_SRC")"
rm -rf "$NETCDF_MERGED"
mkdir -p "$NETCDF_MERGED"/{include,lib,bin}
for r in "$NETCDF_C_ROOT" "$NETCDF_F_ROOT"; do
  for sub in include lib bin; do
    if [ -d "$r/$sub" ]; then
      for f in "$r/$sub"/*; do
        [ -d "$f" ] && continue          # skip pkgconfig/, cmake/, plugin/ etc.
        ln -sf "$f" "$NETCDF_MERGED/$sub/$(basename "$f")"
      done
    fi
  done
done
export NETCDF="$NETCDF_MERGED"
export PNETCDF=$PNETCDF_ROOT

# ----------------------------------------------------------------------------
# 4. WRF build environment
# ----------------------------------------------------------------------------
export WRF_EM_CORE=1
export WRF_NMM_CORE=0
export WRFIO_NCD_LARGE_FILE_SUPPORT=1
export NETCDF4=1                      # enable NetCDF-4 / HDF5 I/O
unset NETCDF_classic
# ulimit -s unlimited 2>/dev/null || true

export XALT_EXECUTABLE_TRACKING=no
unset LD_PRELOAD
export J="-j 4"

echo "================ Environment ================"
echo "Host        : $(hostname)"
echo "gfortran    : $(gfortran --version | head -1)"
echo "gcc         : $(gcc --version | head -1)"
echo "ftn wrapper : $(which ftn)"
echo "NETCDF      : $NETCDF"
echo "HDF5        : $HDF5"
echo "PNETCDF     : ${PNETCDF:-<disabled>}"
echo "WRF source  : $WRF_SRC"
echo "Parallel    : $J"
echo "============================================="

# ----------------------------------------------------------------------------
# 5. Configure
# ----------------------------------------------------------------------------
cd "$WRF_SRC"
[ "$CLEAN_FIRST" = "1" ] && ./clean -a >/dev/null 2>&1 || true

echo ">>> Running ./configure (option $WRF_CONFIG_OPT, nesting $WRF_NEST_OPT)"
printf '%s\n%s\n' "$WRF_CONFIG_OPT" "$WRF_NEST_OPT" | ./configure

[ -f configure.wrf ] || { echo "ERROR: configure.wrf was not generated"; exit 1; }

# Sanity check that the chosen menu entry is gfortran + MPI
if ! grep -q "^SFC *= *gfortran" configure.wrf; then
  echo "WARNING: configure.wrf does not use gfortran. Menu numbers differ between"
  echo "         WRF versions; rerun ./configure by hand, note the number for"
  echo "         'GNU (gfortran/gcc) dmpar', and set WRF_CONFIG_OPT."
fi

# ----------------------------------------------------------------------------
# 6. Patch configure.wrf
#    - Cray wrappers (ftn/cc) provide MPI (cray-mpich) with no mpif90 needed
#    - GCC >= 10 needs relaxed Fortran argument/BOZ checking for old WRF code
# ----------------------------------------------------------------------------
sed -i -E 's/^(DM_FC *=).*/\1 ftn/'  configure.wrf
sed -i -E 's/^(DM_CC *=).*/\1 cc/'   configure.wrf

if ! grep -q "fallow-argument-mismatch" configure.wrf; then
  sed -i -E 's/^(FCBASEOPTS_NO_G *=.*)$/\1 -fallow-argument-mismatch -fallow-invalid-boz/' configure.wrf
fi
if ! grep -q "fallow-argument-mismatch" configure.wrf; then
  echo "ERROR: could not add -fallow-argument-mismatch; edit configure.wrf by hand."
  exit 1
fi

sed -i "s|^DEP_LIB_PATH *=.*|DEP_LIB_PATH =|" configure.wrf
sed -i "s|^NETCDF4_DEP_LIB *=.*|NETCDF4_DEP_LIB = -L$HDF5_ROOT/lib -Wl,-rpath,$HDF5_ROOT/lib -L$NETCDF_C_ROOT/lib -Wl,-rpath,$NETCDF_C_ROOT/lib \$(HDF5) \$(ZLIB) \$(GPFS) \$(CURL)|" configure.wrf
sed -n '94,100p' configure.wrf

echo ">>> Key lines in configure.wrf:"
grep -nE "^(SFC|SCC|DM_FC|DM_CC|FCBASEOPTS_NO_G|FCOPTIM|NETCDFPATH|LIB_EXTERNAL)" configure.wrf || true
# ----------------------------------------------------------------------------
# 7. Compile
# ----------------------------------------------------------------------------
echo ">>> Compiling $WRF_CASE (log: compile.log)"
./compile "$WRF_CASE" >& compile.log || true

# ----------------------------------------------------------------------------
# 8. Verify
# ----------------------------------------------------------------------------
echo ">>> Checking results"
if grep -q "internal compiler error" compile.log; then
  echo "WARNING: internal compiler error(s) found:"
  grep -n -B3 "internal compiler error" compile.log | head -30
fi

if ls main/wrf.exe main/real.exe >/dev/null 2>&1; then
  echo "SUCCESS: executables built:"
  ls -l main/*.exe
else
  echo "FAILED: wrf.exe/real.exe missing. First errors in compile.log:"
  grep -n "Error" compile.log | head -20
  exit 1
fi

cat <<EOF

To use this build later (e.g. in a job script), load the same modules and set:
  export LD_LIBRARY_PATH=$NETCDF/lib:$HDF5/lib:\$LD_LIBRARY_PATH
  export PATH=$WRF_SRC/main:\$PATH
EOF
