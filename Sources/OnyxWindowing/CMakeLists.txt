project(OnyxWindowing LANGUAGES CXX)

file(GLOB_RECURSE ONYXWINDOWING_SRC CONFIGURE_DEPENDS "src/*.cpp" "src/*.h")
file(GLOB_RECURSE ONYXWINDOWING_INC CONFIGURE_DEPENDS "include/*.h" "include/*.inl")

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/src     PREFIX "src"     FILES ${ONYXWINDOWING_SRC})
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR}/include PREFIX "include" FILES ${ONYXWINDOWING_INC})

add_library(OnyxWindowing STATIC ${ONYXWINDOWING_SRC} ${ONYXWINDOWING_INC})

set_target_properties(OnyxWindowing PROPERTIES
    FOLDER "Libraries"
)

target_link_libraries(OnyxWindowing
    PUBLIC
        ObsidianGL
        OnyxTools
        SDL3::SDL3
)

target_include_directories(OnyxWindowing
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
