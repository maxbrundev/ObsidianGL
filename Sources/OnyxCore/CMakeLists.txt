project(OnyxCore LANGUAGES CXX)

file(GLOB_RECURSE ONYXCORE_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE ONYXCORE_INC CONFIGURE_DEPENDS "include/*.h" "include/*.inl")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${ONYXCORE_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${ONYXCORE_INC})

add_library(OnyxCore STATIC ${ONYXCORE_SRC} ${ONYXCORE_INC})

set_target_properties(OnyxCore PROPERTIES
    FOLDER "Libraries"
)

target_link_libraries(OnyxCore
    PUBLIC
        ObsidianGL
        OnyxDebug
        OnyxMaths
        OnyxTools
        OnyxWindowing
        OnyxRendering
        OnyxUI
        SDL3::SDL3
        glm
        glad
        opengl32
    PRIVATE
        stb_image
)

target_include_directories(OnyxCore
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
