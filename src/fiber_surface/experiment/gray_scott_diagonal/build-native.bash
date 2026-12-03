# Source after load-env.sh. Match the Eigen headers used to build MFA and the
# original Gray–Scott tools. The activated environment also contains Eigen 5.
build_gray_scott_tools() {
    local build_dir=$1
    local eigen_config="$build_dir/gray-scott-eigen"
    local headers="$MFA_PATH/include/eigen3"
    local version
    version=$(awk '/^#define EIGEN_(WORLD|MAJOR|MINOR)_VERSION [0-9]+$/ {
        version = (version == "" ? $3 : version "." $3)
    } END {print version}' "$headers/Eigen/src/Core/util/Macros.h")
    [[ -n $version ]] || { echo "Could not read the bundled Eigen version in $headers" >&2; return 1; }
    mkdir -p "$eigen_config"
    cat > "$eigen_config/Eigen3Config.cmake" <<'CMAKE'
set(EIGEN3_INCLUDE_DIR "$ENV{MFA_PATH}/include/eigen3")
include("${EIGEN3_INCLUDE_DIR}/cmake/FindEigen3.cmake")
CMAKE
    printf 'set(PACKAGE_VERSION "%s")\n' "$version" > "$eigen_config/Eigen3ConfigVersion.cmake"
    cat >> "$eigen_config/Eigen3ConfigVersion.cmake" <<'CMAKE'
if(NOT PACKAGE_VERSION VERSION_LESS PACKAGE_FIND_VERSION AND PACKAGE_FIND_VERSION_MAJOR EQUAL 3)
  set(PACKAGE_VERSION_COMPATIBLE TRUE)
endif()
CMAKE
    cmake -S . -B "$build_dir" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-flto=auto" \
        -Dmfa_thread=tbb -DEigen3_DIR="$eigen_config" -DCMAKE_NO_SYSTEM_FROM_IMPORTED=ON
    cmake --build "$build_dir" -j 3 --target fiber_grid_recovery fiber_repair_boundary \
        fiber_find_seeds fiber_trace_endpoint_fibers fiber_march_surface fiber_stitch_surface
}
