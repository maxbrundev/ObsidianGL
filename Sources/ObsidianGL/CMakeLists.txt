project(ObsidianGL LANGUAGES CXX)

file(GLOB_RECURSE OBSIDIAN_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE OBSIDIAN_INC CONFIGURE_DEPENDS "include/*.h")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${OBSIDIAN_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${OBSIDIAN_INC})

add_library(ObsidianGL SHARED ${OBSIDIAN_SRC} ${OBSIDIAN_INC})

target_compile_definitions(ObsidianGL PRIVATE OBSIDIANGL_BUILD)

target_include_directories(ObsidianGL
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

target_link_libraries(ObsidianGL 
    PUBLIC 
        glm
)

set_target_properties(ObsidianGL PROPERTIES
    OUTPUT_NAME "ObsidianGL"
    FOLDER "Libraries"
)