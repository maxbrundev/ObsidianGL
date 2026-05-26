#pragma once

#include <memory>
#include <unordered_map>
#include <vector>

#include <OnyxEngine/Data/Frustum.h>
#include <OnyxEngine/Geometry/Vertex.h>
#include <OnyxEngine/Rendering/Data/PipelineState.h>
#include <OnyxEngine/Rendering/Driver.h>
#include <OnyxEngine/Resources/AShader.h>
#include <OnyxEngine/Resources/Texture.h>

#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/Chunks/ChunkKey.h"
#include "Game/Core/Mesh/ChunkMeshData.h"

namespace Game::Rendering
{
	class ChunkRenderer
	{
	public:
		void Initialize(OnyxEngine::Rendering::Driver& p_driver);
		void Shutdown();

		void UploadChunkMesh(Core::Chunks::Chunk& p_chunk, const Core::Mesh::ChunkMeshData& p_meshData);

		void DrawOpaque(OnyxEngine::Rendering::Data::PipelineState p_pso, const std::unordered_map<Core::Chunks::ChunkKey, Core::Chunks::Chunk*, Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxEngine::Data::Frustum& p_frustum, OnyxEngine::Rendering::Driver& p_driver);

		void DrawWater(OnyxEngine::Rendering::Data::PipelineState p_pso, const std::unordered_map<Core::Chunks::ChunkKey, Core::Chunks::Chunk*, Core::Chunks::ChunkKeyHash>& p_chunks, int p_playerCX, int p_playerCZ, int p_renderDistance, const OnyxEngine::Data::Frustum& p_frustum, OnyxEngine::Rendering::Driver& p_driver);

		OnyxEngine::Resources::AShader* GetTerrainShader() const { return m_terrainShader.get(); }
		OnyxEngine::Resources::Texture* GetAtlasTexture() const { return m_atlasTexture; }

	private:
		void UploadBatch(Core::Chunks::ChunkDrawBatch& p_batch, const std::vector<OnyxEngine::Geometry::Vertex>& p_verts);

		static void GenerateQuadIndices(uint32_t p_quadCount, std::vector<uint32_t>& p_out);

		std::unique_ptr<OnyxEngine::Resources::AShader> m_terrainShader;
		OnyxEngine::Resources::Texture* m_atlasTexture = nullptr;
		std::vector<uint32_t> m_batchIndices;
	};
}
