project(OnyxTools LANGUAGES CXX)

file(GLOB_RECURSE ONYXTOOLS_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE ONYXTOOLS_INC CONFIGURE_DEPENDS "include/*.h" "include/*.inl")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${ONYXTOOLS_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${ONYXTOOLS_INC})

add_library(OnyxTools STATIC ${ONYXTOOLS_SRC} ${ONYXTOOLS_INC})

set_target_properties(OnyxTools PROPERTIES
    FOLDER "Libraries"
)

target_include_directories(OnyxTools
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
