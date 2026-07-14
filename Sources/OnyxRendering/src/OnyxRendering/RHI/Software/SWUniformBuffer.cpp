#include "OnyxRendering/RHI/Software/SWUniformBuffer.h"


template<>
OnyxRendering::RHI::SWUniformBuffer::TUniformBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(OnyxRendering::Settings::EBufferType::UNIFORM)
{
}
