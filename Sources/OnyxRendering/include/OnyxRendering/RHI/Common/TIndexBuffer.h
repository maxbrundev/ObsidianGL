#pragma once

#include "OnyxRendering/RHI/Common/TBuffer.h"

namespace OnyxRendering::RHI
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
