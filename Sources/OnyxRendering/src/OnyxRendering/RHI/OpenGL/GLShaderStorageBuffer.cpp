#include "OnyxRendering/RHI/OpenGL/GLShaderStorageBuffer.h"

template<>
OnyxRendering::RHI::GLShaderStorageBuffer::TShaderStorageBuffer() : TBuffer<EBackendType::OpenGL, GLBufferContext>(OnyxRendering::Settings::EBufferType::SHADER_STORAGE)
{
}
