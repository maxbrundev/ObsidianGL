#pragma once

#include <memory>
#include <unordered_map>
#include <vector>

#include <OnyxRendering/Data/Frustum.h>
#include <OnyxRendering/Geometry/Vertex.h>
#include <OnyxRendering/Data/PipelineState.h>
#include <OnyxRendering/Driver.h>
#include <OnyxRendering/Resources/AShader.h>
#include <OnyxRendering/Resources/Texture.h>

#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/Chunks/ChunkKey.h"
#include "Game/Core/Mesh/ChunkMeshData.h"

namespace Game::Rendering
{
	class ChunkRenderer
	{
	public:
		void Initialize(OnyxRendering::Driver& p_driver);
		void Shutdown();

		void UploadChunkMesh(Core::Chunks::Chunk& p_chunk, const Core::Mesh::ChunkMeshData& p_meshData);

		void DrawOpaque(OnyxRendering::Data::PipelineState p_pipelineState, const std::unordered_map<Core::Chunks::ChunkKey, Core::Chunks::Chunk*, Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxRendering::Data::Frustum& p_frustum, OnyxRendering::Driver& p_driver);

		void DrawWater(OnyxRendering::Data::PipelineState p_pipelineState, const std::unordered_map<Core::Chunks::ChunkKey, Core::Chunks::Chunk*, Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxRendering::Data::Frustum& p_frustum, OnyxRendering::Driver& p_driver);

		OnyxRendering::Resources::AShader* GetTerrainShader() const { return m_terrainShader; }
		OnyxRendering::Resources::Texture* GetAtlasTexture() const { return m_atlasTexture; }

	private:
		void UploadBatch(Core::Chunks::ChunkDrawBatch& p_batch, const std::vector<OnyxRendering::Geometry::Vertex>& p_verts);

		static void GenerateQuadIndices(uint32_t p_quadCount, std::vector<uint32_t>& p_out);

		OnyxRendering::Resources::AShader* m_terrainShader = nullptr;
		OnyxRendering::Resources::Texture* m_atlasTexture = nullptr;
		std::vector<uint32_t> m_batchIndices;
	};
}
