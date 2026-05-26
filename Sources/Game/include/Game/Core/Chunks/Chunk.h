#pragma once

#include "Game/Core/Blocks/EBlockType.h"
#include "Game/Core/Chunks/ChunkDrawBatch.h"
#include "Game/Core/World/Settings/WorldSettings.h"

namespace Game::Core::Chunks
{
	struct Chunk
	{
		struct Neighbors
		{
			Chunk* Left   = nullptr;
			Chunk* Right  = nullptr;
			Chunk* Top    = nullptr;
			Chunk* Bottom = nullptr;
		};

		int ChunkX = 0;
		int ChunkZ = 0;

		Blocks::EBlockType Blocks[World::Settings::CHUNK_SIZE][World::Settings::CHUNK_HEIGHT][World::Settings::CHUNK_SIZE];

		ChunkDrawBatch OpaqueBatch;
		ChunkDrawBatch WaterBatch;

		Neighbors NeighborChunks;

		bool MeshDirty = true;
		bool MeshReady = false;
		bool Generated = false;

		void SetNeighbors(Chunk* p_left, Chunk* p_right, Chunk* p_top, Chunk* p_bottom);
		void ClearNeighborBackPointers();
		void UpdateNeighbors(int p_localX, int p_localZ);
		Blocks::EBlockType GetBlock(int p_localX, int p_localY, int p_localZ) const;
	};
}
