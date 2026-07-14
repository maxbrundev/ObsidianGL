project(OnyxRendering LANGUAGES CXX)

file(GLOB_RECURSE ONYXRENDERING_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE ONYXRENDERING_INC CONFIGURE_DEPENDS "include/*.h" "include/*.inl")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${ONYXRENDERING_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${ONYXRENDERING_INC})

add_library(OnyxRendering STATIC ${ONYXRENDERING_SRC} ${ONYXRENDERING_INC})

if(OBSIDIAN_USE_OPENGL)
    target_compile_definitions(OnyxRendering PUBLIC ONYX_BACKEND_OPENGL)
endif()

set_target_properties(OnyxRendering PROPERTIES
    FOLDER "Libraries"
)

target_link_libraries(OnyxRendering
    PUBLIC
        ObsidianGL
        OnyxDebug
        OnyxMaths
        OnyxTools
        glm
        glad
        opengl32
    PRIVATE
        stb_image
        assimp
)

target_include_directories(OnyxRendering
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
