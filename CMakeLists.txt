cmake_minimum_required(VERSION 3.20)

project(Obsidian LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(OBSIDIAN_USE_AVX2    "Enable AVX2 optimizations" ON)
option(OBSIDIAN_USE_OPENGL "Use OpenGL GPU backend instead of ObsidianGL software rasterizer" OFF)

set_property(GLOBAL PROPERTY USE_FOLDERS ON)

set(CMAKE_SUPPRESS_REGENERATION true)
set_property(GLOBAL PROPERTY PREDEFINED_TARGETS_FOLDER "CMake")

set(SDK_DIR ${CMAKE_BINARY_DIR})

foreach(CONFIG Debug Release RelWithDebInfo MinSizeRel)
    string(TOUPPER ${CONFIG} CFG)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${CFG} ${SDK_DIR}/bin/${CONFIG})
    set(CMAKE_LIBRARY_OUTPUT_DIRECTORY_${CFG} ${SDK_DIR}/bin/${CONFIG})
    set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_${CFG} ${SDK_DIR}/lib/${CONFIG})
endforeach()

set(SDL_SHARED OFF CACHE BOOL "" FORCE)
set(SDL_STATIC ON  CACHE BOOL "" FORCE)
set(SDL_TEST   OFF CACHE BOOL "" FORCE)
set(SDL_TEST_LIBRARY OFF CACHE BOOL "" FORCE)

add_subdirectory(Dependencies/SDL3)

get_property(SDL_TARGETS DIRECTORY Dependencies/SDL3 PROPERTY BUILDSYSTEM_TARGETS)
foreach(TARGET_NAME IN LISTS SDL_TARGETS)
    set_target_properties(${TARGET_NAME} PROPERTIES FOLDER "Dependencies/SDL3")
endforeach()

add_library(glm INTERFACE)
target_include_directories(glm INTERFACE ${CMAKE_SOURCE_DIR}/Dependencies/glm/include)

add_library(stb_image INTERFACE)
target_include_directories(stb_image INTERFACE ${CMAKE_SOURCE_DIR}/Dependencies/stb_image/include)

add_library(glad STATIC ${CMAKE_SOURCE_DIR}/Dependencies/glad/src/glad.c)
target_include_directories(glad PUBLIC ${CMAKE_SOURCE_DIR}/Dependencies/glad/include)
set_target_properties(glad PROPERTIES FOLDER "Dependencies")

add_subdirectory(Dependencies/assimp)

# SIMD instruction set is a global, process-wide decision: every engine module shares
# Shading/SIMDConfig.h and the functor shaders are compiled into the consuming modules,
# so the active width (Float4/Float8) MUST be identical everywhere or the Shader ABI
# diverges across the DLL boundary. Apply /arch uniformly to all engine targets here;
# Shading/SIMDConfig.h stays the single source of truth (OBSIDIAN_FORCE_* overrides this).
if(OBSIDIAN_USE_AVX2)
    if(MSVC)
        add_compile_options(/arch:AVX2)
    else()
        add_compile_options(-mavx2)
    endif()
endif()

add_subdirectory(Sources/ObsidianGL ${CMAKE_SOURCE_DIR}/Sources/ObsidianGL)
add_subdirectory(Sources/OnyxDebug ${CMAKE_SOURCE_DIR}/Sources/OnyxDebug)
add_subdirectory(Sources/OnyxMaths ${CMAKE_SOURCE_DIR}/Sources/OnyxMaths)
add_subdirectory(Sources/OnyxTools ${CMAKE_SOURCE_DIR}/Sources/OnyxTools)
add_subdirectory(Sources/OnyxWindowing ${CMAKE_SOURCE_DIR}/Sources/OnyxWindowing)
add_subdirectory(Sources/OnyxRendering ${CMAKE_SOURCE_DIR}/Sources/OnyxRendering)
add_subdirectory(Sources/OnyxUI ${CMAKE_SOURCE_DIR}/Sources/OnyxUI)
add_subdirectory(Sources/OnyxCore ${CMAKE_SOURCE_DIR}/Sources/OnyxCore)
add_subdirectory(Sources/Game ${CMAKE_SOURCE_DIR}/Sources/Game)

set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Game)