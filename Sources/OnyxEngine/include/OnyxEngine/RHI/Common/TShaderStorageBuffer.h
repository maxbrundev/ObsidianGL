#pragma once

#include "OnyxEngine/RHI/Common/TBuffer.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class ShaderStorageBufferContext, class BufferContext>
	class TShaderStorageBuffer : public TBuffer<Backend, BufferContext>
	{
	public:
		TShaderStorageBuffer();

	private:
		ShaderStorageBufferContext m_context;
	};
}
