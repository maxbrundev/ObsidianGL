#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TVertexBuffer.h"
#include "OnyxRendering/RHI/Common/TIndexBuffer.h"
#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Settings/EDataType.h"
#include "OnyxRendering/Settings/VertexAttribute.h"

namespace OnyxRendering::RHI
{
	template<EBackendType Backend, class VertexArrayContext, class VertexBufferContext, class IndexBufferContext, class BufferContext>
	class TVertexArray final
	{
	public:
		using IndexBuffer = TIndexBuffer<Backend, IndexBufferContext, BufferContext>;
		using VertexBuffer = TVertexBuffer<Backend, VertexBufferContext, BufferContext>;

		TVertexArray();
		~TVertexArray();

		bool IsValid() const;
		void SetLayout(OnyxRendering::Settings::VertexAttributeLayout p_attributes, VertexBuffer& p_vertexBuffer, IndexBuffer& p_indexBuffer);
		void ResetLayout();
		void Bind() const;
		void Unbind() const;
		uint32_t GetID() const;

	private:
		VertexArrayContext m_context;
	};
}
