project(OnyxMaths LANGUAGES CXX)

file(GLOB_RECURSE ONYXMATHS_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE ONYXMATHS_INC CONFIGURE_DEPENDS "include/*.h")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${ONYXMATHS_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${ONYXMATHS_INC})

add_library(OnyxMaths STATIC ${ONYXMATHS_SRC} ${ONYXMATHS_INC})

set_target_properties(OnyxMaths PROPERTIES
    FOLDER "Libraries"
)

target_link_libraries(OnyxMaths
    PUBLIC
        glm
)

target_include_directories(OnyxMaths
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
