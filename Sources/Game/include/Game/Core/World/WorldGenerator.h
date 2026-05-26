#pragma once

#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Tools/Noise/FastNoiseLite.h"

namespace Game::Core::World
{
	class WorldGenerator
	{
	public:
		using SurfaceMap = int[Settings::CHUNK_SIZE][Settings::CHUNK_SIZE];

		void Initialize();
		void GenerateChunk(Chunks::Chunk& p_chunk) const;

	private:
		void GenerateTerrain(Chunks::Chunk& p_chunk, SurfaceMap& p_surface) const;
		void CarveCaves(Chunks::Chunk& p_chunk, const SurfaceMap& p_surface) const;
		void FillWater(Chunks::Chunk& p_chunk, const SurfaceMap& p_surface) const;
		void PlaceTrees(Chunks::Chunk& p_chunk, const SurfaceMap& p_surface) const;

		inline static FastNoiseLite TerrainNoise;
		inline static FastNoiseLite CaveNoise1;
		inline static FastNoiseLite CaveNoise2;
		inline static FastNoiseLite WaterNoise;
	};
}
