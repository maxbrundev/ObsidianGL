#pragma once

#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/World/EBiome.h"
#include "Game/Core/World/Settings/WorldSettings.h"
#include "Game/Tools/Noise/FastNoiseLite.h"

namespace Game::Core::World
{
	class WorldGenerator
	{
	public:
		struct ColumnInfo
		{
			int Surface;
			EBiome Biome;
		};

		using ColumnMap = ColumnInfo[Settings::CHUNK_SIZE][Settings::CHUNK_SIZE];

		void Initialize();
		void GenerateChunk(Chunks::Chunk& p_chunk) const;

	private:
		ColumnInfo ComputeColumn(int p_worldX, int p_worldZ) const;
		void ComputeColumns(const Chunks::Chunk& p_chunk, ColumnMap& p_columns) const;
		void GenerateTerrain(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const;
		void CarveCaves(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const;
		void FillWater(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const;
		void PlaceTrees(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const;

		inline static FastNoiseLite ContinentNoise;
		inline static FastNoiseLite MountainMaskNoise;
		inline static FastNoiseLite MountainRidgeNoise;
		inline static FastNoiseLite DetailNoise;
		inline static FastNoiseLite RiverNoise;
		inline static FastNoiseLite RiverWarpNoise;
		inline static FastNoiseLite TemperatureNoise;
		inline static FastNoiseLite HumidityNoise;
		inline static FastNoiseLite CaveTunnelNoise1;
		inline static FastNoiseLite CaveTunnelNoise2;
		inline static FastNoiseLite CaveThicknessNoise;
		inline static FastNoiseLite CavernNoise;
		inline static FastNoiseLite OreNoise;
	};
}
