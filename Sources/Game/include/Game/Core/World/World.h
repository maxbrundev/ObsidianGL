#pragma once

#include <unordered_map>

#include <glm/vec3.hpp>

#include "Game/Core/Blocks/EBlockType.h"
#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/Chunks/ChunkKey.h"
#include "Game/Core/Physics/RaycastHit.h"
#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Core/World/WorldGenerator.h"

namespace Game::Core::World
{
	class World
	{
	public:
		void Initialize();
		void Shutdown();
		void Update(float p_cameraX, float p_cameraZ, int p_renderDistance);

		Blocks::EBlockType GetBlock(int p_worldX, int p_worldY, int p_worldZ) const;
		void SetBlock(int p_worldX, int p_worldY, int p_worldZ, Blocks::EBlockType p_blockType);

		bool Raycast(const glm::vec3& p_origin, const glm::vec3& p_direction, float p_maxDistance, Physics::RaycastHit& p_hit) const;

		void ToggleFreeze();
		bool IsFrozen() const { return m_frozen; }

		const std::unordered_map<Chunks::ChunkKey, Chunks::Chunk*, Chunks::ChunkKeyHash>& GetChunks() const { return m_chunks; }
		std::unordered_map<Chunks::ChunkKey, Chunks::Chunk*, Chunks::ChunkKeyHash>& GetChunks() { return m_chunks; }

	private:
		Chunks::Chunk* GetOrCreateChunk(int p_chunkX, int p_chunkZ);
		void WireNeighbors(Chunks::Chunk& p_chunk);
		void DestroyChunk(Chunks::Chunk* p_chunk);

	private:
		std::unordered_map<Chunks::ChunkKey, Chunks::Chunk*, Chunks::ChunkKeyHash> m_chunks;
		WorldGenerator m_generator;
		bool m_frozen = false;
	};
}
