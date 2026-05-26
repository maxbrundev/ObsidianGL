#include "OnyxEngine/RHI/Software/SWIndexBuffer.h"


template<>
OnyxEngine::RHI::SWIndexBuffer::TIndexBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(Rendering::Settings::EBufferType::INDEX)
{
}
