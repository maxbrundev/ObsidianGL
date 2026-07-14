#include "OnyxRendering/RHI/OpenGL/GLVertexBuffer.h"


template<>
OnyxRendering::RHI::GLVertexBuffer::TVertexBuffer()
	: TBuffer<EBackendType::OpenGL, GLBufferContext>(OnyxRendering::Settings::EBufferType::VERTEX)
{
}
