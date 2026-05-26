#include "OnyxEngine/RHI/OpenGL/GLIndexBuffer.h"

template<>
OnyxEngine::RHI::GLIndexBuffer::TIndexBuffer() : TBuffer<EBackendType::OpenGL, GLBufferContext>(Rendering::Settings::EBufferType::INDEX)
{
}
