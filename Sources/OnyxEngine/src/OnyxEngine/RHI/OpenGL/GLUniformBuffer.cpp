#include "OnyxEngine/RHI/OpenGL/GLUniformBuffer.h"

template<>
OnyxEngine::RHI::GLUniformBuffer::TUniformBuffer() : TBuffer<EBackendType::OpenGL, GLBufferContext>(Rendering::Settings::EBufferType::UNIFORM)
{
}
