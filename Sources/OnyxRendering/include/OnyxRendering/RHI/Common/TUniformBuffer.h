#pragma once

#include "OnyxRendering/RHI/Common/TBuffer.h"

namespace OnyxRendering::RHI
{
	template<EBackendType Backend, class UniformBufferContext, class BufferContext>
	class TUniformBuffer : public TBuffer<Backend, BufferContext>
	{
	public:
		TUniformBuffer();

	private:
		UniformBufferContext m_context;
	};
}
