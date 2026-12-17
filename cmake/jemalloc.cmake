# Pinned jemalloc (SENRI_JEMALLOC=ON), built from the release tarball as a static library.
# Produces the imported target jemalloc::jemalloc, which replaces malloc/free and operator
# new/delete in whatever links it. It must come before libstdc++ and libc on the link line,
# which CMake guarantees for a directly linked target.
#
# Include after htslib.cmake: it shares SENRI_DOWNLOAD_CACHE.

include(ExternalProject)

set(JEMALLOC_VERSION 5.4.0)
set(JEMALLOC_SHA256 200776fac271093e7c2f21edd6d62657ecd2be578d9328633f2a86bfa6ef4f1d)
set(_je_name "jemalloc-${JEMALLOC_VERSION}.tar.bz2")
set(_je_release_url
    "https://github.com/jemalloc/jemalloc/releases/download/${JEMALLOC_VERSION}/${_je_name}")

if(SENRI_JEMALLOC_TARBALL)
    set(_je_url "${SENRI_JEMALLOC_TARBALL}")
else()
    set(_je_url "${SENRI_DOWNLOAD_CACHE}/${_je_name}")
    if(EXISTS "${_je_url}")
        file(SHA256 "${_je_url}" _je_have)
        if(NOT _je_have STREQUAL JEMALLOC_SHA256)
            message(WARNING "jemalloc: ${_je_url} has the wrong SHA-256; downloading again")
            file(REMOVE "${_je_url}")
        endif()
    endif()
    if(NOT EXISTS "${_je_url}")
        message(STATUS "jemalloc: downloading ${_je_release_url} into ${SENRI_DOWNLOAD_CACHE}")
        file(MAKE_DIRECTORY "${SENRI_DOWNLOAD_CACHE}")
        string(RANDOM LENGTH 8 _je_tmp_suffix)
        set(_je_tmp "${_je_url}.${_je_tmp_suffix}.part")
        file(DOWNLOAD "${_je_release_url}" "${_je_tmp}"
             EXPECTED_HASH SHA256=${JEMALLOC_SHA256} STATUS _je_dl TLS_VERIFY ON)
        list(GET _je_dl 0 _je_dl_code)
        if(NOT _je_dl_code EQUAL 0)
            file(REMOVE "${_je_tmp}")
            list(GET _je_dl 1 _je_dl_msg)
            message(FATAL_ERROR "jemalloc: download failed (${_je_dl_msg}). Offline: pass "
                                "-DSENRI_JEMALLOC_TARBALL=/path/to/${_je_name}")
        endif()
        file(RENAME "${_je_tmp}" "${_je_url}")
    else()
        message(STATUS "jemalloc: using cached ${_je_url}")
    endif()
endif()

set(_je_prefix ${CMAKE_BINARY_DIR}/_deps/jemalloc)
set(_je_src ${_je_prefix}/src/jemalloc_ext)
set(_je_lib ${_je_src}/lib/libjemalloc.a)

# --disable-libdl: a fully static binary cannot dlopen/dlsym.
# narenas:2: jemalloc's default (4 arenas per CPU) needs up to a third more memory than glibc's
# allocator in tumour/normal runs. Of 2, 4, 8 and the default, only 2 stayed at or below glibc on
# the full Oncospan and HG008 sets (-th 8 and 16, 2026-12-17); it gives up about 2 points of the
# speed gain. Very small runs can still need more than glibc. The MALLOC_CONF environment variable still overrides it.
set(_je_malloc_conf "narenas:2")
ExternalProject_Add(jemalloc_ext
    PREFIX            ${_je_prefix}
    URL               ${_je_url}
    URL_HASH          SHA256=${JEMALLOC_SHA256}
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    BUILD_IN_SOURCE   TRUE
    CONFIGURE_COMMAND
        ./configure CC=${CMAKE_C_COMPILER} CXX=${CMAKE_CXX_COMPILER}
            --disable-shared --enable-static --disable-doc --disable-libdl
            --with-malloc-conf=${_je_malloc_conf}
    BUILD_COMMAND     make -j build_lib_static
    INSTALL_COMMAND   ""
    BUILD_BYPRODUCTS  ${_je_lib}
    LOG_CONFIGURE     TRUE
    LOG_BUILD         TRUE
    LOG_OUTPUT_ON_FAILURE TRUE)

add_library(jemalloc::jemalloc STATIC IMPORTED GLOBAL)
set_target_properties(jemalloc::jemalloc PROPERTIES IMPORTED_LOCATION ${_je_lib})
target_link_libraries(jemalloc::jemalloc INTERFACE Threads::Threads m)
add_dependencies(jemalloc::jemalloc jemalloc_ext)
