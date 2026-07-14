#include "OnyxRendering/RHI/Software/SWVertexBuffer.h"


template<>
OnyxRendering::RHI::SWVertexBuffer::TVertexBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(OnyxRendering::Settings::EBufferType::VERTEX)
{
}
