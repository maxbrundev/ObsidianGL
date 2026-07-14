#include "OnyxRendering/RHI/Software/SWShaderStorageBuffer.h"


template<>
OnyxRendering::RHI::SWShaderStorageBuffer::TShaderStorageBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(OnyxRendering::Settings::EBufferType::SHADER_STORAGE)
{
}
