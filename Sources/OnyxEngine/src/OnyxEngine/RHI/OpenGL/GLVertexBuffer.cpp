#include "OnyxEngine/RHI/OpenGL/GLVertexBuffer.h"


template<>
OnyxEngine::RHI::GLVertexBuffer::TVertexBuffer()
	: TBuffer<EBackendType::OpenGL, GLBufferContext>(Rendering::Settings::EBufferType::VERTEX)
{
}
