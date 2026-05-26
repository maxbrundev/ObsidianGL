#include "Game/Core/World/WorldGenerator.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>

#include "Game/Core/World/Settings/WorldSettings.h"

static size_t PositionHash(int p_x, int p_z)
{
	uint64_t packed = (static_cast<uint64_t>(static_cast<uint32_t>(p_x)) << 32) | static_cast<uint32_t>(p_z);

	return std::hash<uint64_t>{}(packed);
}

static float TreeHash(int p_x, int p_z)
{
	return static_cast<float>(PositionHash(p_x, p_z) & 0xFFFFu) / 65535.0f;
}

static int TreeTrunkHeight(int p_x, int p_z)
{
	const size_t h = PositionHash(p_x + 1, p_z - 1);

	return Game::Core::World::Settings::TREE_TRUNK_MIN + static_cast<int>(h % (Game::Core::World::Settings::TREE_TRUNK_MAX - Game::Core::World::Settings::TREE_TRUNK_MIN + 1));
}

void Game::Core::World::WorldGenerator::Initialize()
{
	TerrainNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	TerrainNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	TerrainNoise.SetFractalOctaves(5);
	TerrainNoise.SetFrequency(0.01f);
	TerrainNoise.SetSeed(42);

	CaveNoise1.SetNoiseType(FastNoiseLite::NoiseType_Perlin);
	CaveNoise1.SetFractalType(FastNoiseLite::FractalType_None);
	CaveNoise1.SetFrequency(Settings::CAVE_FREQUENCY);
	CaveNoise1.SetSeed(1337);

	CaveNoise2.SetNoiseType(FastNoiseLite::NoiseType_Perlin);
	CaveNoise2.SetFractalType(FastNoiseLite::FractalType_None);
	CaveNoise2.SetFrequency(Settings::CAVE_FREQUENCY);
	CaveNoise2.SetSeed(7331);

	WaterNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	WaterNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	WaterNoise.SetFractalOctaves(3);
	WaterNoise.SetFrequency(0.005f);
	WaterNoise.SetSeed(9999);
}

void Game::Core::World::WorldGenerator::GenerateChunk(Chunks::Chunk& p_chunk) const
{
	if (p_chunk.Generated)
	{
		return;
	}

	p_chunk.Generated = true;
	p_chunk.MeshDirty = true;

	SurfaceMap surface = {};

	GenerateTerrain(p_chunk, surface);
	CarveCaves(p_chunk, surface);
	FillWater(p_chunk, surface);
	PlaceTrees(p_chunk, surface);
}

void Game::Core::World::WorldGenerator::GenerateTerrain(Chunks::Chunk& p_chunk, SurfaceMap& p_surface) const
{
	for (int lx = 0; lx < Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Settings::CHUNK_SIZE; ++lz)
		{
			float wx = static_cast<float>(p_chunk.ChunkX * Settings::CHUNK_SIZE + lx);
			float wz = static_cast<float>(p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz);

			float noise = (TerrainNoise.GetNoise(wx, wz) + 1.0f) * 0.5f;
			int sy = static_cast<int>(4.0f + noise * static_cast<float>(Settings::CHUNK_HEIGHT - 8));
			sy = std::clamp(sy, 4, Settings::CHUNK_HEIGHT - 2);

			p_surface[lx][lz] = sy;

			for (int ly = 0; ly < Settings::CHUNK_HEIGHT; ++ly)
			{
				if (ly == 0)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::BEDROCK;
				}
				else if (ly < sy - 4)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::STONE;
				}
				else if (ly < sy)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::DIRT;
				}
				else if (ly == sy)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::GRASS;
				}
				else
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::AIR;
				}
			}
		}
	}
}

void Game::Core::World::WorldGenerator::CarveCaves(Chunks::Chunk& p_chunk, const SurfaceMap& p_surface) const
{
	if constexpr (Settings::CAVE_DENSITY <= 0.0f)
	{
		return;
	}

	for (int lx = 0; lx < Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Settings::CHUNK_SIZE; ++lz)
		{
			int sy = p_surface[lx][lz];

			for (int ly = Settings::CAVE_MIN_Y; ly <= sy; ++ly)
			{
				float wx = static_cast<float>(p_chunk.ChunkX * Settings::CHUNK_SIZE + lx);
				float wy = static_cast<float>(ly);
				float wz = static_cast<float>(p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz);

				float n1 = CaveNoise1.GetNoise(wx, wy, wz);
				float n2 = CaveNoise2.GetNoise(wx, wy, wz);

				float d1 = std::abs(n1);
				float d2 = std::abs(n2);

				float threshold = Settings::CAVE_THRESHOLD * Settings::CAVE_DENSITY;
				int distToSurface = sy - ly;

				if (distToSurface < Settings::CAVE_MAX_Y_OFFSET)
				{
					float t = static_cast<float>(distToSurface) / static_cast<float>(Settings::CAVE_MAX_Y_OFFSET);
					threshold *= 0.7f + 0.3f * t;
				}

				if (d1 < threshold && d2 < threshold)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::AIR;
				}
			}
		}
	}
}

void Game::Core::World::WorldGenerator::FillWater(Chunks::Chunk& p_chunk, const SurfaceMap& p_surface) const
{
	if constexpr (Settings::WATER_DENSITY <= 0.0f)
	{
		return;
	}

	for (int lx = 0; lx < Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Settings::CHUNK_SIZE; ++lz)
		{
			float wx = static_cast<float>(p_chunk.ChunkX * Settings::CHUNK_SIZE + lx);
			float wz = static_cast<float>(p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz);

			float waterNoise = (WaterNoise.GetNoise(wx, wz) + 1.0f) * 0.5f;

			if (waterNoise > Settings::WATER_DENSITY)
			{
				continue;
			}

			int sy = p_surface[lx][lz];

			if (sy <= Settings::WATER_LEVEL + 1 && p_chunk.Blocks[lx][sy][lz] == Blocks::EBlockType::GRASS)
			{
				p_chunk.Blocks[lx][sy][lz] = Blocks::EBlockType::SAND;

				for (int d = 1; d <= 3 && sy - d >= 1; ++d)
				{
					if (p_chunk.Blocks[lx][sy - d][lz] == Blocks::EBlockType::DIRT)
					{
						p_chunk.Blocks[lx][sy - d][lz] = Blocks::EBlockType::SAND;
					}
				}
			}

			for (int ly = Settings::WATER_LEVEL; ly >= 1; --ly)
			{
				Blocks::EBlockType b = p_chunk.Blocks[lx][ly][lz];

				if (b == Blocks::EBlockType::AIR)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::WATER;
				}
				else if (b != Blocks::EBlockType::WATER)
				{
					break;
				}
			}
		}
	}
}

void Game::Core::World::WorldGenerator::PlaceTrees(Chunks::Chunk& p_chunk, const SurfaceMap& p_surface) const
{
	if constexpr (Settings::TREE_DENSITY <= 0.0f)
	{
		return;
	}

	for (int lx = Settings::TREE_MARGIN; lx < Settings::CHUNK_SIZE - Settings::TREE_MARGIN; ++lx)
	{
		for (int lz = Settings::TREE_MARGIN; lz < Settings::CHUNK_SIZE - Settings::TREE_MARGIN; ++lz)
		{
			int wx = p_chunk.ChunkX * Settings::CHUNK_SIZE + lx;
			int wz = p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz;

			if (TreeHash(wx, wz) >= Settings::TREE_DENSITY)
			{
				continue;
			}

			int sy = p_surface[lx][lz];

			if (p_chunk.Blocks[lx][sy][lz] != Blocks::EBlockType::GRASS)
			{
				continue;
			}

			if (sy <= Settings::WATER_LEVEL)
			{
				continue;
			}

			int trunkHeight = TreeTrunkHeight(wx, wz);

			if (sy + trunkHeight + 3 >= Settings::CHUNK_HEIGHT)
			{
				continue;
			}

			p_chunk.Blocks[lx][sy][lz] = Blocks::EBlockType::DIRT;

			for (int ty = 1; ty <= trunkHeight; ++ty)
			{
				p_chunk.Blocks[lx][sy + ty][lz] = Blocks::EBlockType::LOG;
			}

			int canopyBase = sy + trunkHeight - 1;
			int canopyTop = sy + trunkHeight + 2;

			for (int dy = canopyBase; dy <= canopyTop; ++dy)
			{
				int radius = (dy < canopyTop) ? Settings::TREE_CANOPY_RADIUS : 1;

				for (int dx = -radius; dx <= radius; ++dx)
				{
					for (int dz = -radius; dz <= radius; ++dz)
					{
						if (std::abs(dx) == radius && std::abs(dz) == radius && dy == canopyTop)
						{
							continue;
						}

						int bx = lx + dx;
						int bz = lz + dz;
						int by = dy;

						if (bx < 0 || bx >= Settings::CHUNK_SIZE || bz < 0 || bz >= Settings::CHUNK_SIZE || by >= Settings::CHUNK_HEIGHT)
						{
							continue;
						}

						if (p_chunk.Blocks[bx][by][bz] == Blocks::EBlockType::AIR)
						{
							p_chunk.Blocks[bx][by][bz] = Blocks::EBlockType::LEAVES;
						}
					}
				}
			}
		}
	}
}
