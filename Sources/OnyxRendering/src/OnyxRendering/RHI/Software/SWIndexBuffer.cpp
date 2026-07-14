#include "OnyxRendering/RHI/Software/SWIndexBuffer.h"


template<>
OnyxRendering::RHI::SWIndexBuffer::TIndexBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(OnyxRendering::Settings::EBufferType::INDEX)
{
}
