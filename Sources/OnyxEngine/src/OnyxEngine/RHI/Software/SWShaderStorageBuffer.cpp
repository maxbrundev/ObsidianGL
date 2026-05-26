#include "OnyxEngine/RHI/Software/SWShaderStorageBuffer.h"


template<>
OnyxEngine::RHI::SWShaderStorageBuffer::TShaderStorageBuffer()
	: TBuffer<EBackendType::ObsidianGL, SWBufferContext>(Rendering::Settings::EBufferType::SHADER_STORAGE)
{
}
