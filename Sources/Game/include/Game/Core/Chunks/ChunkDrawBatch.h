#pragma once

#include <cstdint>
#include <memory>

#include <OnyxEngine/RHI/IndexBuffer.h>
#include <OnyxEngine/RHI/VertexArray.h>
#include <OnyxEngine/RHI/VertexBuffer.h>
#include <OnyxEngine/Resources/IMesh.h>

namespace Game::Core::Chunks
{
	struct ChunkDrawBatch : public OnyxEngine::Resources::IMesh
	{
		uint32_t VertexCount = 0;
		uint32_t IndexCount = 0;

		std::unique_ptr<OnyxEngine::RHI::VertexBuffer> VertexBuffer;
		std::unique_ptr<OnyxEngine::RHI::IndexBuffer> IndexBuffer;
		std::unique_ptr<OnyxEngine::RHI::VertexArray> VertexArray;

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
