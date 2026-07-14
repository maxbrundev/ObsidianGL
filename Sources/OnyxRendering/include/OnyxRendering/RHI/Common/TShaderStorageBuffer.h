#pragma once

#include "OnyxRendering/RHI/Common/TBuffer.h"

namespace OnyxRendering::RHI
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
