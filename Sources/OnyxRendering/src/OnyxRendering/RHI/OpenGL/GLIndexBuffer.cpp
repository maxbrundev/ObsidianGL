#include "OnyxRendering/RHI/OpenGL/GLIndexBuffer.h"

template<>
OnyxRendering::RHI::GLIndexBuffer::TIndexBuffer() : TBuffer<EBackendType::OpenGL, GLBufferContext>(OnyxRendering::Settings::EBufferType::INDEX)
{
}
