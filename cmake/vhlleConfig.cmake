include(CMakeFindDependencyMacro)
find_dependency(GSL REQUIRED)
include("${CMAKE_CURRENT_LIST_DIR}/vhlleTargets.cmake")

# <prefix>/lib/cmake/vhlle -> <prefix>/share/vhlle
get_filename_component(_vhlle_prefix "${CMAKE_CURRENT_LIST_DIR}/../../.." ABSOLUTE)
set(vhlle_DATA_DIR "${_vhlle_prefix}/share/vhlle")