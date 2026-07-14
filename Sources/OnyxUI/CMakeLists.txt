project(OnyxUI LANGUAGES CXX)

set(IMGUI_DIR ${CMAKE_SOURCE_DIR}/Dependencies/ImGui)

file(GLOB_RECURSE ONYXUI_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE ONYXUI_INC CONFIGURE_DEPENDS "include/*.h" "include/*.inl")
file(GLOB IMGUI_SRC CONFIGURE_DEPENDS "${IMGUI_DIR}/src/*.cpp")
file(GLOB IMGUI_INC CONFIGURE_DEPENDS "${IMGUI_DIR}/include/*.h")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${ONYXUI_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${ONYXUI_INC})
source_group("Dependencies/ImGui" FILES ${IMGUI_SRC} ${IMGUI_INC})

add_library(OnyxUI STATIC ${ONYXUI_SRC} ${ONYXUI_INC} ${IMGUI_SRC} ${IMGUI_INC})

set_target_properties(OnyxUI PROPERTIES
    FOLDER "Libraries"
)

target_link_libraries(OnyxUI
    PUBLIC
        OnyxRendering
        OnyxDebug
        glm
        SDL3::SDL3
        opengl32
)

target_include_directories(OnyxUI
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${IMGUI_DIR}/include>
)
