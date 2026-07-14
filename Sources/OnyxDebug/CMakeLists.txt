project(OnyxDebug LANGUAGES CXX)

file(GLOB_RECURSE ONYXDEBUG_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE ONYXDEBUG_INC CONFIGURE_DEPENDS "include/*.h")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${ONYXDEBUG_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${ONYXDEBUG_INC})

add_library(OnyxDebug STATIC ${ONYXDEBUG_SRC} ${ONYXDEBUG_INC})

set_target_properties(OnyxDebug PROPERTIES
    FOLDER "Libraries"
)

target_include_directories(OnyxDebug
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
