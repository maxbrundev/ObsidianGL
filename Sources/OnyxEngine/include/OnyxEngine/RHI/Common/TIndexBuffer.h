#pragma once

#include "OnyxEngine/RHI/Common/TBuffer.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class IndexBufferContext, class BufferContext>
	class TIndexBuffer : public TBuffer<Backend, BufferContext>
	{
	public:
		TIndexBuffer();

	private:
		IndexBufferContext m_context;
	};
}
