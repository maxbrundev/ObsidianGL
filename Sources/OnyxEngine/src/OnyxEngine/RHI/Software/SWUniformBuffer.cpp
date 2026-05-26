#include "OnyxEngine/RHI/Software/SWUniformBuffer.h"


template<>
OnyxEngine::RHI::SWUniformBuffer::TUniformBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(Rendering::Settings::EBufferType::UNIFORM)
{
}
