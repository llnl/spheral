set -Eeuo pipefail
trap 'echo "# $BASH_COMMAND"' DEBUG

BUILD_ALLOC=${BUILD_ALLOC:-""}
NPROC=${NPROC:-"1"}
SCRIPT_DIR=${SCRIPT_DIR:-'scripts'}
SPHERAL_PIP_CACHE_DIR=${SPHERAL_PIP_CACHE_DIR:-~/.cache/spheral_pip}

if [[ -z "${DEV_PKG_SPEC}" ]]; then
  echo "DEV_PKG_SPEC var must be set."
  exit 1
fi

if [[ -z "${INSTALL_DIR}" ]]; then
  echo "INSTALL_DIR var must be set."
  exit 1
fi

mkdir -p "$SPHERAL_PIP_CACHE_DIR"
mkdir -p $INSTALL_DIR

# Check if a tar file of the spack and spack package repos exists
if [[ -z "${TPL_DIR:-}" ]]; then
    SPACK_CACHE_DIR=${SPACK_CACHE_DIR:-spack-dev-pkg.tar.gz}
    TPL_DIR=$INSTALL_DIR/spheral-spack-tpls
    if [[ ! -d "${TPL_DIR}/spack" && -f "$SPACK_CACHE_DIR" ]]; then
        # Untar into the install directory
        tar -xzf $SPACK_CACHE_DIR -C $INSTALL_DIR
    fi
fi
echo $TPL_DIR
# Now ensure the proper directories exist
if [[ ! -d "${TPL_DIR}/spack" ]]; then
    echo "Spack repo must exist in TPL_DIR"
    exit 1
fi

echo $DEV_PKG_SPEC
echo $INSTALL_DIR
echo $SCRIPT_DIR
echo $BUILD_ALLOC
echo $PWD

cp -a $PWD/resources/pip_cache/. $SPHERAL_PIP_CACHE_DIR

source $TPL_DIR/spack/share/spack/setup-env.sh
spack env activate ./scripts/spack/environments/dev_pkg
# Must update the current path while preserving dependency selection
spack develop --no-clone --path "$PWD" "$DEV_PKG_SPEC"
spack mirror remove spheral-mirror || true
spack mirror remove spheral-cache || true
spack bootstrap remove spheral-sources || true
spack bootstrap remove spheral-binaries || true
spack bootstrap add --trust spheral-sources $PWD/resources/metadata/sources
spack bootstrap add --trust spheral-binaries $PWD/resources/metadata/binaries
spack mirror add --unsigned spheral-mirror $PWD/resources/mirror
spack mirror add --unsigned spheral-cache $PWD/resources
spack buildcache update-index $PWD/resources/mirror

# With these inputs, tpl-manager will build with --use-buildcache package:never,dependencies:only -u initconfig
# This ensures the TPLs are only built from cache and Spheral isn't built
$BUILD_ALLOC ./$SCRIPT_DIR/devtools/tpl-manager.py --tpl-dir $TPL_DIR --spec "$DEV_PKG_SPEC" --skip-init --dev-pkg

HOST_CONFIG_FILE=gitlab.cmake
$BUILD_ALLOC ./$SCRIPT_DIR/devtools/host-config-build.py --host-config $HOST_CONFIG_FILE -i $INSTALL_DIR --build --no-clean --nprocs $NPROC -DSPHERAL_PIP_CACHE_DIR=$SPHERAL_PIP_CACHE_DIR -DSPHERAL_NETWORK_CONNECTED=Off
