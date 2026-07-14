project(Game LANGUAGES CXX)

file(GLOB_RECURSE GAME_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE GAME_INC CONFIGURE_DEPENDS "include/*.h")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${GAME_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${GAME_INC})
source_group(""                                                        FILES main.cpp)

add_executable(Game main.cpp ${GAME_SRC} ${GAME_INC})

set_target_properties(Game PROPERTIES
    FOLDER "Applications"
)

target_link_libraries(Game 
    PRIVATE
        OnyxCore
        ObsidianGL
        SDL3::SDL3
        glm
        stb_image
)

target_include_directories(Game
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# --- Resources: show the whole tree in the IDE (utility target, never compiled)
#     and copy it next to the executable on every build ---
file(GLOB_RECURSE RESOURCE_FILES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/Resources/*)
source_group(TREE ${CMAKE_SOURCE_DIR}/Resources PREFIX "Resources" FILES ${RESOURCE_FILES})

add_custom_target(Resources SOURCES ${RESOURCE_FILES})
set_target_properties(Resources PROPERTIES FOLDER "Resources")

add_custom_command(TARGET Game POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/Resources $<TARGET_FILE_DIR:Game>/Resources
    COMMENT "Copying Resources to build output"
)