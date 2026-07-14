#include "OnyxRendering/RHI/OpenGL/GLUniformBuffer.h"

template<>
OnyxRendering::RHI::GLUniformBuffer::TUniformBuffer() : TBuffer<EBackendType::OpenGL, GLBufferContext>(OnyxRendering::Settings::EBufferType::UNIFORM)
{
}
