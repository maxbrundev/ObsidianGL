#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TVertexBuffer.h"
#include "OnyxEngine/RHI/Common/TIndexBuffer.h"
#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Rendering/Settings/EDataType.h"
#include "OnyxEngine/Rendering/Settings/VertexAttribute.h"

namespace OnyxEngine::RHI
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
		void SetLayout(Rendering::Settings::VertexAttributeLayout p_attributes, VertexBuffer& p_vertexBuffer, IndexBuffer& p_indexBuffer);
		void ResetLayout();
		void Bind() const;
		void Unbind() const;
		uint32_t GetID() const;

	private:
		VertexArrayContext m_context;
	};
}
