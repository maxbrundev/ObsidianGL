#include "OnyxEngine/RHI/OpenGL/GLShaderStorageBuffer.h"

template<>
OnyxEngine::RHI::GLShaderStorageBuffer::TShaderStorageBuffer() : TBuffer<EBackendType::OpenGL, GLBufferContext>(Rendering::Settings::EBufferType::SHADER_STORAGE)
{
}
