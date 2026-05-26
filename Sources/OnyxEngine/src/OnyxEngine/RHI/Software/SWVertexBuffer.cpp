#include "OnyxEngine/RHI/Software/SWVertexBuffer.h"


template<>
OnyxEngine::RHI::SWVertexBuffer::TVertexBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(Rendering::Settings::EBufferType::VERTEX)
{
}
