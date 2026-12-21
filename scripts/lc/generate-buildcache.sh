set -eo pipefail
trap 'echo "# $BASH_COMMAND"' DEBUG

run_cmd() {
    if ! eval $1 ; then
        echo "FAILED"
        exit 1
    fi
}

### Create a tar file called $DEV_PKG_NAME.tar.gz containing:
# dev-pkg/
#   *cloned spheral repo.*
#   resources/
#     pip_cache/
#     mirror/
#     build_cache/
#     bootstrap/
#       metadata/
#       bootstrap_cache/

# Also creates a tar file called spack-dev-pkg.tar.gz containing:
# spack
# the spack packages repo
###############################################################################
###############################################################################

# What is the local script path.
SCRIPT_DIR=${SCRIPT_DIR:-'scripts'}

# Seed the packaged pip cache from an existing cache when available.
SPHERAL_PIP_CACHE_DIR=${SPHERAL_PIP_CACHE_DIR:-"$HOME/.cache/spheral_pip"}

# DEV_PKG_NAME defines the title of the spheral install. This is a combination of
# the system type and the current spheral version string.
DEV_PKG_NAME=${DEV_PKG_NAME:-$SYS_TYPE-spheral-dev-pkg-undefined}

# CI_BUILD_DIR Place to put the build cache tar file
CI_BUILD_DIR=${CI_BUILD_DIR:-$PWD/../}

# TPL_DIR Where to create the TPL directory
TPL_DIR=${TPL_DIR:-$PWD/../spheral-spack-tpls}

if [[ -e "$TPL_DIR" ]]; then
    echo "Buildcache requires a fresh TPL_DIR: $TPL_DIR" >&2
    exit 1
fi

###############################################################################
###############################################################################

# Get name of current directory, should be DEV_PKG_NAME
PKG_DIR=${PWD##*/}

# RESOURCE_DIR is a directory created internally to maintain spack & pip
# resources required for building and running Spheral
RESOURCE_DIR=$PWD/resources

# Print for sanity check.
echo $PWD
echo $RESOURCE_DIR
echo $TPL_DIR

SPACK_CACHE_DIR=spack-dev-pkg
echo $SPACK_CACHE_DIR

# Clear only the pip builds and cache owned by this generation step.
rm -rf pip-cache-online pip-cache-offline "$RESOURCE_DIR/pip_cache"
mkdir -p "$RESOURCE_DIR/pip_cache"

if [[ -d "$SPHERAL_PIP_CACHE_DIR" ]]; then
    cp -a "$SPHERAL_PIP_CACHE_DIR/." "$RESOURCE_DIR/pip_cache/"
fi

# tpl-manager --dev-pkg does the following:
# Creates a local Spack repo
# Activates and concretizes the dev_pkg Spheral Spack environment
# Installs the Spheral dependencies for all specs
# --spack-cache-dir causes tpl-manager to create a tar file called
# <tpl_dir>/../<spack-cache-dir>.tar.gz of the --tpl-dir before any installs occur
# This command also creates a gitlab.cmake host config file
run_cmd "./$SCRIPT_DIR/devtools/tpl-manager.py --dev-pkg --clean --tpl-dir $TPL_DIR --spack-cache-dir $SPACK_CACHE_DIR"

# Source Spack for the current terminal
source $TPL_DIR/spack/share/spack/setup-env.sh

# Activate our dev spack environment
run_cmd "spack env activate ./scripts/spack/environments/dev_pkg"

# Create a mirror of all tpl specs in our environment
# (should only be our deps for a single spec in the env).
run_cmd "spack mirror create -a -d $RESOURCE_DIR/mirror --exclude-specs 'llnlspheral spheral'"

# Use spack to list all specs in the mirror and push them to the buildcache.
run_cmd "spack buildcache push -u -f $RESOURCE_DIR/mirror $(spack find --format /{hash})"

# Mirror bootstrap packages needed to start a spack instance on an airgapped system.
run_cmd "spack bootstrap mirror --binary-packages $RESOURCE_DIR"

# The single release spec's host-config was created by the TPL install above.
HOST_CONFIG_FILE="gitlab.cmake"
CMAKE_EXE=$(awk '/CMake executable/ {print $NF}' "$HOST_CONFIG_FILE")

# Populate the cache with the release Python and current requirements.
"$CMAKE_EXE" -S . -B pip-cache-online -C "$HOST_CONFIG_FILE" \
    -DCMAKE_INSTALL_PREFIX="$PWD/pip-cache-online/install" \
    -DSPHERAL_PIP_CACHE_DIR="$RESOURCE_DIR/pip_cache" \
    -DSPHERAL_NETWORK_CONNECTED=ON
"$CMAKE_EXE" --build pip-cache-online --target python_build_env

# Verify installation into a fresh environment using only the packaged cache.
# Disabled for now as it takes a long time
# "$CMAKE_EXE" -S . -B pip-cache-offline -C "$HOST_CONFIG_FILE" \
#     -DCMAKE_INSTALL_PREFIX="$PWD/pip-cache-offline/install" \
#     -DSPHERAL_PIP_CACHE_DIR="$RESOURCE_DIR/pip_cache" \
#     -DSPHERAL_NETWORK_CONNECTED=OFF
# "$CMAKE_EXE" --build pip-cache-offline --target python_build_env

rm -rf pip-cache-online pip-cache-offline

tar -czf $CI_BUILD_DIR/$DEV_PKG_NAME.tar.gz -C ../ $PKG_DIR
