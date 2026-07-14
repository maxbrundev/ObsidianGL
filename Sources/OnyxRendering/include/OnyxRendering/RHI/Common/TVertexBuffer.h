#pragma once

#include "OnyxRendering/RHI/Common/TBuffer.h"

namespace OnyxRendering::RHI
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
