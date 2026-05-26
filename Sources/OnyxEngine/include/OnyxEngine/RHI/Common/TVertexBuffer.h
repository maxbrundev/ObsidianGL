#pragma once

#include "OnyxEngine/RHI/Common/TBuffer.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class VertexBufferContext, class BufferContext>
	class TVertexBuffer final : public TBuffer<Backend, BufferContext>
	{
	public:
		TVertexBuffer();

	private:
		VertexBufferContext m_context;
	};
}
