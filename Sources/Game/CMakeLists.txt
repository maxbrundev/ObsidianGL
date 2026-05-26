project(Game LANGUAGES CXX)

file(GLOB_RECURSE GAME_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE GAME_INC CONFIGURE_DEPENDS "include/*.h")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${GAME_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${GAME_INC})
source_group(""                                                        FILES main.cpp)

add_executable(Game main.cpp ${GAME_SRC} ${GAME_INC})

set_target_properties(Game PROPERTIES
    FOLDER "Applications"
    OBJECT_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/Bin-Int/Game
)

target_link_libraries(Game 
    PRIVATE 
        OnyxEngine
        ObsidianGL 
        SDL3::SDL3
        glm
        stb_image
)

target_include_directories(Game 
    PRIVATE 
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)