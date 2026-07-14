#pragma once

#include <cstdint>
#include <memory>

#include <OnyxRendering/RHI/IndexBuffer.h>
#include <OnyxRendering/RHI/VertexArray.h>
#include <OnyxRendering/RHI/VertexBuffer.h>
#include <OnyxRendering/Resources/IMesh.h>

namespace Game::Core::Chunks
{
	struct ChunkDrawBatch : public OnyxRendering::Resources::IMesh
	{
		uint32_t VertexCount = 0;
		uint32_t IndexCount = 0;

		std::unique_ptr<OnyxRendering::RHI::VertexBuffer> VertexBuffer;
		std::unique_ptr<OnyxRendering::RHI::IndexBuffer> IndexBuffer;
		std::unique_ptr<OnyxRendering::RHI::VertexArray> VertexArray;

		void Bind() const override;
		void Unbind() const override;

		uint32_t GetVertexCount() const override { return VertexCount; }
		uint32_t GetIndexCount() const override { return IndexCount; }
		uint32_t GetVertexBufferID() const override { return VertexBuffer ? VertexBuffer->GetID() : 0; }
		uint32_t GetIndexBufferID() const override { return IndexBuffer ? IndexBuffer->GetID() : 0; }

		void Reset();
		bool IsReady() const { return VertexBuffer && VertexCount > 0; }
	};
}
