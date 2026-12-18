# --------------------------------------------------------------------------- #
#    Main CMake file for SMS++ SVMBlock                                       #
#                                                                             #
#    This file allows one to build the library using CMake.                   #
#    To do so, you can use the following commands:                            #
#                                                                             #
#        $ cmake -S <source-path> -B <build-path>                             #
#        $ cmake --build <build-path>                                         #
#                                                                             #
#    The following command also installs the library in the system:           #
#                                                                             #
#        $ cmake --build <build-path> --target install                        #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
cmake_minimum_required(VERSION 3.24)
cmake_policy(VERSION 3.15)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/DeriveVersion.cmake)
smspp_derive_version(SMSPP_MODULE_VERSION)

project(SVMBlock
        VERSION ${SMSPP_MODULE_VERSION}
        DESCRIPTION "SMS++ Support Vector Machines module"
        HOMEPAGE_URL https://gitlab.com/smspp/svmblock
        LANGUAGES C CXX)

# These variables make the code harder to read but easier to change.
set(modName ${PROJECT_NAME})

# C-safe form of modName for the preprocessor macros in <modName>Config.h
string(MAKE_C_IDENTIFIER "${modName}" modMacro)
set(modNamespace "SMS++")

# Find out if it's being called by the umbrella.
get_directory_property(hasParent PARENT_DIRECTORY)

# This adds the cmake directory to the module search paths,
# allowing us to use our modules.
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# ----- Settings ------------------------------------------------------------ #
# Sets the default build type (if none was specified).
# See: https://cmake.org/cmake/help/latest/variable/CMAKE_BUILD_TYPE.html
include(BuildType)

# ----- Settings ------------------------------------------------------------ #
option(SVMBlock_USE_LIBSVM "Whether SVMBlock will use LIBSVM or not." ON)
option(SVMBlock_USE_LIBLINEAR
       "Whether SVMBlock will use LIBLINEAR or not." ON)
option(SVMBlock_USE_HWLOC
       "Whether svm_arch will read the memory of the machine by hwloc." ON)

# ----- Requirements -------------------------------------------------------- #
# If it's not being called by the umbrella, we need to
# look for the system-installed libraries.
if (NOT hasParent)
    find_package(SMS++ REQUIRED)
endif ()

if (SVMBlock_USE_LIBSVM)
    # Needed for LIBSVMSolver
    find_package(LIBSVM 3.0)
    if (NOT LIBSVM_FOUND)
        set(SVMBlock_USE_LIBSVM OFF)
    endif ()
endif ()

if (SVMBlock_USE_LIBLINEAR)
    # Needed for LIBLINEARSolver
    find_package(LIBLINEAR 2.0)
    if (NOT LIBLINEAR_FOUND)
        set(SVMBlock_USE_LIBLINEAR OFF)
    endif ()
endif ()

# Whether LIBSVMSolver is in the library, which whoever uses SVMBlock has to
# know: the tests only run the batch that attaches it when it is there. It is
# a cache entry because LIBSVM_FOUND, being set by find_package(), only lives
# in this directory.
set(SVMBlock_HAS_LIBSVM ${SVMBlock_USE_LIBSVM}
    CACHE INTERNAL "Whether SVMBlock was built with LIBSVM.")

set(SVMBlock_HAS_LIBLINEAR ${SVMBlock_USE_LIBLINEAR}
    CACHE INTERNAL "Whether SVMBlock was built with LIBLINEAR.")

# ----- Configuration header ------------------------------------------------ #
# This will generate a *Config.h header in the build directory.
configure_file(cmake/${modName}Config.h.in ${modName}Config.h)

# ----- RPATH --------------------------------------------------------------- #
# The installed libraries and executables look for the libraries of the same
# installation relative to their own location, so that the installed tree can
# be moved as a whole [see SMSppModule.cmake of SMS++].
include(GNUInstallDirs)
smspp_install_rpath()

# ----- The machine's own values -------------------------------------------- #
# The defaults of a few of the parameters are rules whose coefficients are
# properties of the machine: they are measured here, at the first compilation,
# and written into a header that is not part of the sources. Cross-compiling
# there is no machine to measure, and the conservative values the module
# carries are used instead.

if (NOT CMAKE_CROSSCOMPILING)
    set(archHeader ${CMAKE_CURRENT_SOURCE_DIR}/include/SVMBlockArch.h)

    add_executable(svm_arch tools/svm_arch.cpp)
    target_compile_features(svm_arch PRIVATE cxx_std_20)
    find_package(Threads REQUIRED)
    target_link_libraries(svm_arch PRIVATE Threads::Threads)

    # The memory of the machine is read by hwloc, where it is found; without
    # it SVMBlockArch.h leaves the memory to the default of SVMBlock.h.
    if (SVMBlock_USE_HWLOC)
        find_path(HWLOC_INCLUDE_DIR hwloc.h)
        find_library(HWLOC_LIBRARY hwloc)
        if (HWLOC_INCLUDE_DIR AND HWLOC_LIBRARY)
            target_compile_definitions(svm_arch PRIVATE SVMBlock_USE_HWLOC)
            target_include_directories(svm_arch PRIVATE ${HWLOC_INCLUDE_DIR})
            target_link_libraries(svm_arch PRIVATE ${HWLOC_LIBRARY})
        endif ()
    endif ()

    add_custom_command(
            OUTPUT ${archHeader}
            COMMAND "$<TARGET_FILE:svm_arch>"
                    ${CMAKE_CURRENT_SOURCE_DIR}/include
            DEPENDS svm_arch
            COMMENT "Measuring the machine svm_arch is compiled on"
            VERBATIM
    )

    add_custom_target(generate_svm_arch DEPENDS ${archHeader})
endif ()

# ----- Library ------------------------------------------------------------- #
# With the BUILD_SHARED_LIBS variable we can specify if the library will
# be STATIC or SHARED, so no reason to do it now.
add_library(${modName})
target_compile_features(${modName} PUBLIC cxx_std_20)

if (NOT CMAKE_CROSSCOMPILING)
    add_dependencies(${modName} generate_svm_arch)
endif ()

# The name of the shared library carries the version of its binary interface,
# which any minor release may change while the major version is 0, and then
# any major release.
if (PROJECT_VERSION_MAJOR EQUAL 0)
    set(soVersion ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR})
else ()
    set(soVersion ${PROJECT_VERSION_MAJOR})
endif ()
set_target_properties(${modName} PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION ${soVersion})

# The classes of the module register themselves in the factory from a static
# initialiser, and a linker that drops what looks unused takes the
# registration away with it: whoever links the target calls the function
# that forces the module in [see SMSppModule.cmake of SMS++].
smspp_keep_module(${modName})

# When adding source files with target_sources(), PRIVATE means that the files
# should only be added to this library, whereas PUBLIC means they should be
# added to this library and to any target that links to it.
# INTERFACE can be used for sources that should not be added to this library
# but should be added to anything that links to it.
# Note: do not GLOB files here.
target_sources(${modName} PRIVATE
        src/SVMBlock.cpp
        src/SVCBlock.cpp
        src/SVRBlock.cpp
        src/SMOSolver.cpp)

# When using target_include_directories(), PUBLIC means that any targets
# that link to this target also need that include directory.
# Other options are PRIVATE (only affect the current target, not dependencies),
# and INTERFACE (only needed for dependencies).

# Different INSTALL_INTERFACE and BUILD_INTERFACE paths are used when
# generating the target import file (***Targets.cmake).
# This means that if a target finds this library in its build directory
# will look into the BUILD_INTERFACE path for its headers, if it finds it
# installed in the system will look into the INSTALL_INTERFACE path.
target_include_directories(
        ${modName} PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
        $<INSTALL_INTERFACE:include/${modNamespace}>)

# When linking other targets to the library with target_link_libraries(),
# PRIVATE means that the libraries will be linked only to this library,
# PUBLIC means they will be linked also to the targets that depend on this
# library, INTERFACE means they will be linked only to the targets that depend
# on this library.
target_link_libraries(${modName} PUBLIC ${modNamespace}::SMS++)

# FastFlow, which src/SVMBlock.cpp includes: inside the umbrella it comes with
# the build interface of SMS++, which an installed SMS++ does not carry, so
# that a build of this module alone fetches it [see FastFlow.cmake of SMS++]
if (NOT hasParent)
    smspp_fetch_fastflow()
    target_include_directories(${modName} PRIVATE ${fastflow_SOURCE_DIR})
endif ()

# ----- Backends ------------------------------------------------------------ #
# LIBSVMSolver and LIBLINEARSolver, which wrap an external library, are each
# a plugin of its own with the shared libraries, which a program loads when
# it asks the factory for it, and are in the library with the static ones
# [see smspp_backend() in SMSppModule.cmake of SMS++].
if (SVMBlock_USE_LIBSVM)
    message(STATUS "SVMBlock: LIBSVM found, configuring LIBSVMSolver")
    smspp_backend(${modName} LIBSVMSolver _bk)
    target_sources(${_bk} PRIVATE src/LIBSVMSolver.cpp)
    target_link_libraries(${_bk} PUBLIC LIBSVM::LIBSVM)
endif ()

if (SVMBlock_USE_LIBLINEAR)
    message(STATUS "SVMBlock: LIBLINEAR found, configuring LIBLINEARSolver")
    smspp_backend(${modName} LIBLINEARSolver _bk)
    target_sources(${_bk} PRIVATE src/LIBLINEARSolver.cpp)
    target_link_libraries(${_bk} PUBLIC LIBLINEAR::LIBLINEAR)
endif ()

# This alias is defined so that executables in this same project can use
# the library with this notation.
add_library(${modNamespace}::${modName} ALIAS ${modName})

# ----- C++20 module -------------------------------------------------------- #
# The module smspp.svmblock (src/SVMBlock.cppm) exports the names of the
# headers and re-exports smspp; like the module smspp of the core, it is built
# when SMSpp_BUILD_MODULE is ON, which needs CMake 3.28 or later, the Ninja or
# Visual Studio generator and a compiler that scans the dependencies of the
# modules.
# Where these are missing, or a module it imports is not there, the option
# is turned off with a warning [see CheckModule.cmake of SMS++].
smspp_check_module(${modNamespace}::SMS++_module)
if (SMSpp_BUILD_MODULE)
    # the scan of the module dependencies, and $<LINK_ONLY> honoured also for
    # the target itself, which cmake_policy(VERSION 3.15) above leaves off
    cmake_policy(SET CMP0155 NEW)
    cmake_policy(SET CMP0131 NEW)

    add_library(${modName}_module)
    target_sources(${modName}_module PUBLIC
            FILE_SET CXX_MODULES
            BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/src
            FILES src/${modName}.cppm)
    target_compile_features(${modName}_module PUBLIC cxx_std_20)
    # the interface takes the include paths and the definitions of the
    # library, but not its compile options (e.g., the -fopenmp of a source,
    # which no header needs), so that it agrees with the module it imports;
    # the installed package takes them from the installed library, whose
    # target of this name is not there, and gives the include paths as -I
    # options, before which CMake puts no prefix of the package
    set(_inc $<TARGET_PROPERTY:${modName},INTERFACE_INCLUDE_DIRECTORIES>)
    set(_def $<TARGET_PROPERTY:${modName},INTERFACE_COMPILE_DEFINITIONS>)
    target_include_directories(${modName}_module PRIVATE
            $<BUILD_INTERFACE:${_inc}>)
    target_compile_definitions(${modName}_module PRIVATE
            $<BUILD_INTERFACE:${_def}>)
    set(_lib ${modNamespace}::${modName})
    set(_inc $<TARGET_PROPERTY:${_lib},INTERFACE_INCLUDE_DIRECTORIES>)
    set(_def $<TARGET_PROPERTY:${_lib},INTERFACE_COMPILE_DEFINITIONS>)
    target_compile_options(${modName}_module PRIVATE
            $<INSTALL_INTERFACE:$<LIST:TRANSFORM,${_inc},PREPEND,-I>>)
    target_compile_definitions(${modName}_module PRIVATE
            $<INSTALL_INTERFACE:${_def}>)
    unset(_lib)
    unset(_inc)
    unset(_def)
    # the headers of the backends, which the interface includes, include
    # those of their libraries
    foreach (_ext LIBSVM::LIBSVM LIBLINEAR::LIBLINEAR)
        if (TARGET ${_ext})
            target_include_directories(${modName}_module PRIVATE
                    $<TARGET_PROPERTY:${_ext},INTERFACE_INCLUDE_DIRECTORIES>)
        endif ()
    endforeach ()
    target_link_libraries(${modName}_module PUBLIC $<LINK_ONLY:${modName}>
            ${modNamespace}::SMS++_module)
    add_library(${modNamespace}::${modName}_module ALIAS ${modName}_module)
endif ()

# ----- Tests --------------------------------------------------------------- #
if (BUILD_TESTING)
    # enable testing in this directory's scope: the umbrella calls
    # enable_testing() only after this subdirectory has been processed, so the
    # test would otherwise not be registered with CTest
    enable_testing()
    add_subdirectory(test)
endif ()

# ----- Data ---------------------------------------------------------------- #
# The data sets of the LIBSVM repository, in the sparse text format that
# SVMBlock::load( istream , 'l' ) reads, which the batches of tests/SVMBlock
# run on.
#
# The instances the tests read are, for each <fmt> of DATA_FORMATS, the
# archive <fmt>.tgz in the GitLab Package Registry of the project
# DATA_PROJECT, extracted into data/<fmt>. Nothing of this is built with the
# module: extract_<DATA_PREFIX>_<fmt> downloads the archive (by building
# download_<DATA_PREFIX>_<fmt>) and extracts it, and it is built when the
# tests that read the instances are run, by a test that sets up the fixture
# <DATA_PREFIX>_<fmt>_extracted they require.
#
# A published version is never replaced: new data go out under a new
# version, written here first [see the upload scripts in data/], and the
# archive and the marker of its extraction carry it in their name, so that a
# tree holding the data of an older version (a cache of the CI, or a clone
# that has been extracted before) downloads and extracts again instead of
# taking them for the current ones.
set(DATA_VERSION 2026-09-06)
set(DATA_PROJECT 85124108)
set(DATA_PREFIX svm)
set(DATA_FORMATS libsvm)

foreach (fmt ${DATA_FORMATS})
    set(url "https://gitlab.com/api/v4/projects/${DATA_PROJECT}/packages/\
generic/${fmt}/${DATA_VERSION}/${fmt}.tgz")
    set(archive ${CMAKE_CURRENT_SOURCE_DIR}/data/${fmt}-${DATA_VERSION}.tgz)
    set(script
        ${CMAKE_CURRENT_BINARY_DIR}/download_${DATA_PREFIX}_${fmt}.cmake)
    # the marker of the extraction, on which what is made from the instances
    # depends too
    set(DATA_MARKER_${fmt}
        ${CMAKE_CURRENT_SOURCE_DIR}/data/.extracted-${fmt}-${DATA_VERSION})

    file(WRITE ${script} "
file(DOWNLOAD \"${url}\" \"${archive}\" SHOW_PROGRESS STATUS _status)
list(GET _status 0 _code)
list(GET _status 1 _message)
if(NOT _code EQUAL 0)
  # what is on disk is whatever the server answered with, and leaving it there
  # would let the build take it for the archive: the next attempt has to
  # download again rather than fail while extracting it
  file(REMOVE \"${archive}\")
  message(FATAL_ERROR \"cannot download ${url}: \${_message}\")
endif()
file(SIZE \"${archive}\" _size)
if(_size LESS 1024)
  file(REMOVE \"${archive}\")
  message(FATAL_ERROR \"${archive} came down with \${_size} bytes, so the \
server answered but not with the archive: try again later\")
endif()
")

    add_custom_command(
            OUTPUT ${archive}
            COMMAND ${CMAKE_COMMAND} -P ${script}
            COMMENT "Downloading ${fmt}.tgz from the GitLab Package Registry"
            VERBATIM)
    add_custom_target(download_${DATA_PREFIX}_${fmt} DEPENDS ${archive})

    add_custom_command(
            OUTPUT ${DATA_MARKER_${fmt}}
            COMMAND ${CMAKE_COMMAND} -E tar xzf ${archive}
            COMMAND ${CMAKE_COMMAND} -E touch ${DATA_MARKER_${fmt}}
            WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/data
            COMMENT "Extracting ${fmt}.tgz"
            VERBATIM
            DEPENDS ${archive})
    add_custom_target(extract_${DATA_PREFIX}_${fmt}
                      DEPENDS ${DATA_MARKER_${fmt}})
    # the archive is the output of a command in both targets: it has to be
    # downloaded once, before it is extracted
    add_dependencies(extract_${DATA_PREFIX}_${fmt}
                     download_${DATA_PREFIX}_${fmt})
endforeach ()

# ----- Install instructions ------------------------------------------------ #
# The following commands are used when installing the library
# and its CMake configuration files on the system.
# They are not required for local builds (see below).

include(GNUInstallDirs)

# Install the library
install(TARGETS ${modName}
        EXPORT ${modName}Targets
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} # .dll
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} # .so .dylib
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}) # .lib

# Install the module, whose interface is compiled again by each importer
if (SMSpp_BUILD_MODULE)
    install(TARGETS ${modName}_module
            EXPORT ${modName}Targets
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
            ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
            FILE_SET CXX_MODULES
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace}/modules)
endif ()

# Install the headers
install(DIRECTORY include/
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace})

# Install the auto-generated configuration header (see above).
install(FILES ${PROJECT_BINARY_DIR}/${modName}Config.h
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${modNamespace})

# (Generate and) install the target import file, that allows other
# CMake projects to import the target.
install(EXPORT ${modName}Targets
        NAMESPACE ${modNamespace}::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Generate the package version file, that allows other
# CMake projects to know the version.
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}ConfigVersion.cmake
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY AnyNewerVersion)

# Generate the package configuration file, that allows other
# CMake projects to find the library with find_package().
configure_package_config_file(
        ${CMAKE_CURRENT_LIST_DIR}/cmake/${modName}Config.cmake.in
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}Config.cmake
        INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Install the package version and configuration files.
install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}Config.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/${modName}ConfigVersion.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Shipping custom find modules should not be encouraged because third
# party developers should provide for them.
file(GLOB findMods ${CMAKE_CURRENT_LIST_DIR}/cmake/Find*)
install(FILES ${findMods}
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/${modName})

# Install the README and LICENSE files.
install(FILES
        ${CMAKE_CURRENT_LIST_DIR}/README.md
        ${CMAKE_CURRENT_LIST_DIR}/LICENSE
        DESTINATION ${CMAKE_INSTALL_DATADIR}/${modName})

# ----- Add the build tree to RPATH------------------------------------------ #
# Add the binary directory to RPATH, so executables that use
# dynamic loading will look into it.
if (hasParent)
    set(SMSPP_BUILD_RPATH
            "${SMSPP_BUILD_RPATH};${CMAKE_CURRENT_BINARY_DIR}"
            PARENT_SCOPE)
endif ()

# ----- Packaging support --------------------------------------------------- #
# The following commands allow one to build a proper package using CPack.
# See: https://cmake.org/cmake/help/latest/manual/cpack.1.html

# Using this with the umbrella project is too messy.
if (NOT hasParent)
    set(CPACK_PACKAGE_VENDOR "SMS++ Team")
    set(CPACK_PACKAGE_CONTACT "Donato Meoli")
    set(CPACK_PACKAGE_DESCRIPTION_SUMMARY ${PROJECT_DESCRIPTION})
    set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_LIST_DIR}/LICENSE")
    set(CPACK_RESOURCE_FILE_README "${CMAKE_CURRENT_LIST_DIR}/README.md")
    set(CPACK_SOURCE_IGNORE_FILES
            \\\\.git/
            \\\\.gitignore$
            \\\\.gitattributes$)
    include(CPack)
endif ()

# --------------------------------------------------------------------------- #
# Remove from the search paths the cmake directory we added at the beginning.
list(REMOVE_AT CMAKE_MODULE_PATH -1)

# --------------------------------------------------------------------------- #
