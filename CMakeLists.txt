cmake_minimum_required(VERSION 3.16)
project(littoral VERSION 0.14.0 LANGUAGES C CXX ASM)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

include(CheckCXXSourceCompiles)
include(CheckIncludeFile)
include(CheckCCompilerFlag)
find_package(Threads REQUIRED)
find_package(OpenMP)
find_package(PkgConfig QUIET)

option(LITTORAL_WITH_ZLIB_NG "Use zlib-ng for SIMD gzip inflate/deflate when available" ON)
set(USE_ZLIB_NG OFF)
set(USE_VENDORED_ZLIB_NG OFF)
if(LITTORAL_WITH_ZLIB_NG)
    if(PkgConfig_FOUND)
        pkg_check_modules(PC_ZLIBNG QUIET zlib-ng)
    endif()
    set(_ZNG_INC_HINTS ${PC_ZLIBNG_INCLUDE_DIRS})
    set(_ZNG_LIB_HINTS ${PC_ZLIBNG_LIBRARY_DIRS})
    if(DEFINED ENV{CONDA_PREFIX} AND NOT "$ENV{CONDA_PREFIX}" STREQUAL "")
        list(APPEND _ZNG_INC_HINTS "$ENV{CONDA_PREFIX}/include")
        list(APPEND _ZNG_LIB_HINTS "$ENV{CONDA_PREFIX}/lib" "$ENV{CONDA_PREFIX}/lib64")
    endif()
    if(DEFINED ENV{PREFIX} AND NOT "$ENV{PREFIX}" STREQUAL "")
        list(APPEND _ZNG_INC_HINTS "$ENV{PREFIX}/include")
        list(APPEND _ZNG_LIB_HINTS "$ENV{PREFIX}/lib" "$ENV{PREFIX}/lib64")
    endif()
    list(APPEND _ZNG_INC_HINTS
        /opt/homebrew/include
        /usr/local/include
        /usr/include
    )
    list(APPEND _ZNG_LIB_HINTS
        /opt/homebrew/lib
        /usr/local/lib
        /usr/local/lib64
        /usr/local/lib/x86_64-linux-gnu /usr/local/lib/aarch64-linux-gnu
        /usr/lib/x86_64-linux-gnu
        /usr/lib/aarch64-linux-gnu
        /usr/lib
        /usr/lib64
    )

    find_path(ZLIBNG_INCLUDE_DIR NAMES zlib-ng.h HINTS ${_ZNG_INC_HINTS})
    find_library(ZLIBNG_LIBRARY NAMES z-ng HINTS ${_ZNG_LIB_HINTS})
    if(ZLIBNG_INCLUDE_DIR AND ZLIBNG_LIBRARY)
        set(CMAKE_REQUIRED_INCLUDES "${ZLIBNG_INCLUDE_DIR}")
        set(CMAKE_REQUIRED_LIBRARIES "${ZLIBNG_LIBRARY}")
        set(CMAKE_REQUIRED_QUIET TRUE)
        check_cxx_source_compiles("
            #include <cstdint>
            #include <cstring>
            #include <zlib-ng.h>
            int main() {
                const uint8_t in[4] = {'A', 'C', 'G', 'T'};
                uint8_t gz[128]{}, out[16]{};
                zng_stream ds{};
                if (zng_deflateInit2(&ds, 1, Z_DEFLATED, 16 + MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK) return 1;
                ds.next_in = const_cast<uint8_t*>(in); ds.avail_in = 4;
                ds.next_out = gz; ds.avail_out = sizeof(gz);
                int dr = zng_deflate(&ds, Z_FINISH);
                uint32_t gz_len = static_cast<uint32_t>(sizeof(gz) - ds.avail_out);
                zng_deflateEnd(&ds);
                if (dr != Z_STREAM_END || gz_len == 0) return 2;
                zng_stream is{};
                if (zng_inflateInit2(&is, 16 + MAX_WBITS) != Z_OK) return 3;
                is.next_in = gz; is.avail_in = gz_len;
                is.next_out = out; is.avail_out = sizeof(out);
                int ir = zng_inflate(&is, Z_FINISH);
                int rr = zng_inflateReset(&is);
                zng_inflateEnd(&is);
                return (ir == Z_STREAM_END && rr == Z_OK && std::memcmp(in, out, 4) == 0) ? 0 : 4;
            }
        " LITTORAL_ZLIBNG_LINKS)
        unset(CMAKE_REQUIRED_INCLUDES)
        unset(CMAKE_REQUIRED_LIBRARIES)
        unset(CMAKE_REQUIRED_QUIET)
        if(LITTORAL_ZLIBNG_LINKS)
            set(USE_ZLIB_NG ON)
        endif()
    endif()

    set(_VENDOR_ZNG_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/littoral/_native/zlib_ng")
    if(NOT USE_ZLIB_NG AND EXISTS "${_VENDOR_ZNG_DIR}/zlib-ng.h")
        set(_ZNG_SRCS
            "${_VENDOR_ZNG_DIR}/adler32.c"
            "${_VENDOR_ZNG_DIR}/cpu_features.c"
            "${_VENDOR_ZNG_DIR}/crc32.c"
            "${_VENDOR_ZNG_DIR}/crc32_braid_comb.c"
            "${_VENDOR_ZNG_DIR}/deflate.c"
            "${_VENDOR_ZNG_DIR}/deflate_fast.c"
            "${_VENDOR_ZNG_DIR}/deflate_huff.c"
            "${_VENDOR_ZNG_DIR}/deflate_medium.c"
            "${_VENDOR_ZNG_DIR}/deflate_quick.c"
            "${_VENDOR_ZNG_DIR}/deflate_rle.c"
            "${_VENDOR_ZNG_DIR}/deflate_slow.c"
            "${_VENDOR_ZNG_DIR}/deflate_stored.c"
            "${_VENDOR_ZNG_DIR}/functable.c"
            "${_VENDOR_ZNG_DIR}/inflate.c"
            "${_VENDOR_ZNG_DIR}/inftrees.c"
            "${_VENDOR_ZNG_DIR}/insert_string.c"
            "${_VENDOR_ZNG_DIR}/insert_string_roll.c"
            "${_VENDOR_ZNG_DIR}/trees.c"
            "${_VENDOR_ZNG_DIR}/zutil.c"
            "${_VENDOR_ZNG_DIR}/arch/generic/adler32_c.c"
            "${_VENDOR_ZNG_DIR}/arch/generic/adler32_fold_c.c"
            "${_VENDOR_ZNG_DIR}/arch/generic/crc32_braid_c.c"
            "${_VENDOR_ZNG_DIR}/arch/generic/crc32_chorba_c.c"
            "${_VENDOR_ZNG_DIR}/arch/generic/crc32_fold_c.c"
        )
        set(_ZNG_DEFS
            ZLIBNG_NATIVE_API WITH_OPTIM
            HAVE_ATTRIBUTE_ALIGNED HAVE_BUILTIN_ASSUME_ALIGNED
            HAVE_BUILTIN_CTZ HAVE_BUILTIN_CTZLL
            HAVE_VISIBILITY_HIDDEN HAVE_VISIBILITY_INTERNAL
        )
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            list(APPEND _ZNG_DEFS _LARGEFILE64_SOURCE=1 __USE_LARGEFILE64)
        endif()
        string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" _PROC_LOWER)
        if(_PROC_LOWER MATCHES "^(x86_64|amd64)$")
            list(APPEND _ZNG_DEFS
                HAVE_CPUID_GNU X86_FEATURES X86_SSE2 X86_SSSE3
                X86_SSE41 X86_SSE42 X86_PCLMULQDQ_CRC X86_AVX2
            )
            list(APPEND _ZNG_SRCS
                "${_VENDOR_ZNG_DIR}/arch/x86/x86_features.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/chunkset_sse2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/chorba_sse2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/compare256_sse2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/slide_hash_sse2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/adler32_ssse3.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/chunkset_ssse3.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/chorba_sse41.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/adler32_sse42.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/crc32_pclmulqdq.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/slide_hash_avx2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/chunkset_avx2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/compare256_avx2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/adler32_avx2.c"
            )
            set_source_files_properties(
                "${_VENDOR_ZNG_DIR}/arch/x86/adler32_ssse3.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/chunkset_ssse3.c"
                PROPERTIES COMPILE_OPTIONS "-mssse3"
            )
            set_source_files_properties(
                "${_VENDOR_ZNG_DIR}/arch/x86/chorba_sse41.c"
                PROPERTIES COMPILE_OPTIONS "-msse4.1"
            )
            set_source_files_properties(
                "${_VENDOR_ZNG_DIR}/arch/x86/adler32_sse42.c"
                PROPERTIES COMPILE_OPTIONS "-msse4.2"
            )
            set_source_files_properties(
                "${_VENDOR_ZNG_DIR}/arch/x86/crc32_pclmulqdq.c"
                PROPERTIES COMPILE_OPTIONS "-msse4.2;-mpclmul"
            )
            set_source_files_properties(
                "${_VENDOR_ZNG_DIR}/arch/x86/slide_hash_avx2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/chunkset_avx2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/compare256_avx2.c"
                "${_VENDOR_ZNG_DIR}/arch/x86/adler32_avx2.c"
                PROPERTIES COMPILE_OPTIONS "-mavx2;-mbmi2"
            )
        elseif(_PROC_LOWER MATCHES "^(aarch64|arm64)$")
            list(APPEND _ZNG_DEFS ARM_FEATURES ARM_CRC32 WITH_ALL_FALLBACKS)
            check_include_file(sys/auxv.h LITTORAL_HAVE_SYS_AUXV_H)
            if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND LITTORAL_HAVE_SYS_AUXV_H)
                list(APPEND _ZNG_DEFS HAVE_SYS_AUXV_H ARM_AUXV_HAS_CRC32)
            endif()
            check_include_file(arm_acle.h LITTORAL_HAVE_ARM_ACLE_H)
            if(LITTORAL_HAVE_ARM_ACLE_H)
                list(APPEND _ZNG_DEFS HAVE_ARM_ACLE_H ARM_CRC32_INTRIN)
            endif()
            list(APPEND _ZNG_SRCS
                "${_VENDOR_ZNG_DIR}/arch/arm/arm_features.c"
                "${_VENDOR_ZNG_DIR}/arch/arm/crc32_armv8.c"
                "${_VENDOR_ZNG_DIR}/arch/generic/chunkset_c.c"
                "${_VENDOR_ZNG_DIR}/arch/generic/compare256_c.c"
                "${_VENDOR_ZNG_DIR}/arch/generic/slide_hash_c.c"
            )
            check_c_compiler_flag("-march=armv8-a+crc" LITTORAL_HAVE_ARMV8_CRC_FLAG)
            if(LITTORAL_HAVE_ARMV8_CRC_FLAG)
                set_source_files_properties(
                    "${_VENDOR_ZNG_DIR}/arch/arm/crc32_armv8.c"
                    PROPERTIES COMPILE_OPTIONS "-march=armv8-a+crc"
                )
            endif()
        else()
            list(APPEND _ZNG_DEFS DISABLE_RUNTIME_CPU_DETECTION)
            list(APPEND _ZNG_SRCS
                "${_VENDOR_ZNG_DIR}/arch/generic/chunkset_c.c"
                "${_VENDOR_ZNG_DIR}/arch/generic/compare256_c.c"
                "${_VENDOR_ZNG_DIR}/arch/generic/slide_hash_c.c"
            )
        endif()

        add_library(littoral_zng_vendored STATIC ${_ZNG_SRCS})
        target_include_directories(littoral_zng_vendored PUBLIC "${_VENDOR_ZNG_DIR}")
        target_compile_definitions(littoral_zng_vendored PRIVATE ${_ZNG_DEFS})
        target_compile_options(littoral_zng_vendored PRIVATE -O3 -ffp-contract=off -DNDEBUG -Wall -Wextra)
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            target_compile_options(littoral_zng_vendored PRIVATE -fPIE)
        endif()
        set(USE_ZLIB_NG ON)
        set(USE_VENDORED_ZLIB_NG ON)
    endif()
endif()
if(NOT USE_ZLIB_NG)
    find_package(ZLIB REQUIRED)
endif()

find_package(Python3 COMPONENTS Interpreter REQUIRED)
set(_AMR_REF_Z "${CMAKE_CURRENT_SOURCE_DIR}/src/littoral/_native/amr_ref.z")
set(_AMR_REF_S "${CMAKE_CURRENT_BINARY_DIR}/amr_ref_embed.S")
add_custom_command(
    OUTPUT "${_AMR_REF_S}"
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/src/littoral/_native/embed_amr.py" "${_AMR_REF_Z}" "${_AMR_REF_S}"
    DEPENDS "${_AMR_REF_Z}" "${CMAKE_CURRENT_SOURCE_DIR}/src/littoral/_native/embed_amr.py"
    VERBATIM
)
add_executable(littoral src/littoral/_native/main.cpp "${_AMR_REF_S}")
target_include_directories(littoral PRIVATE src/littoral/_native)
target_compile_options(littoral PRIVATE -O3 -ffp-contract=off -Wall -Wextra -Werror)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_compile_options(littoral PRIVATE -fPIE)
    target_link_options(littoral PRIVATE -pie)
endif()

if(USE_VENDORED_ZLIB_NG)
    message(STATUS "LITTORAL gzip backend: vendored zlib-ng 2.3.3")
    target_compile_definitions(littoral PRIVATE LITTORAL_USE_ZLIB_NG)
    target_link_libraries(littoral PRIVATE littoral_zng_vendored)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_options(littoral PRIVATE "-Wl,--export-dynamic-symbol=zng_inflate")
    endif()
elseif(USE_ZLIB_NG)
    message(STATUS "LITTORAL gzip backend: zlib-ng (${ZLIBNG_LIBRARY})")
    target_compile_definitions(littoral PRIVATE LITTORAL_USE_ZLIB_NG)
    target_include_directories(littoral PRIVATE "${ZLIBNG_INCLUDE_DIR}")
    target_link_libraries(littoral PRIVATE "${ZLIBNG_LIBRARY}")
else()
    message(STATUS "LITTORAL gzip backend: zlib")
    target_link_libraries(littoral PRIVATE ZLIB::ZLIB)
endif()

target_link_libraries(littoral PRIVATE Threads::Threads)
if(OpenMP_CXX_FOUND)
    target_link_libraries(littoral PRIVATE OpenMP::OpenMP_CXX)
endif()

install(TARGETS littoral RUNTIME DESTINATION bin)
