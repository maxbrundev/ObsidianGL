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

static float Lerp(float p_a, float p_b, float p_t)
{
	return p_a + (p_b - p_a) * p_t;
}

static float Smoothstep(float p_edge0, float p_edge1, float p_x)
{
	float t = std::clamp((p_x - p_edge0) / (p_edge1 - p_edge0), 0.0f, 1.0f);

	return t * t * (3.0f - 2.0f * t);
}

static float ContinentHeight(float p_continent)
{
	constexpr float SPLINE[6][2] = { { -1.0f, 16.0f }, { -0.4f, 26.0f }, { -0.15f, 41.0f }, { 0.1f, 48.0f }, { 0.5f, 62.0f }, { 1.0f, 78.0f } };

	for (int i = 0; i < 5; ++i)
	{
		if (p_continent <= SPLINE[i + 1][0])
		{
			float t = std::clamp((p_continent - SPLINE[i][0]) / (SPLINE[i + 1][0] - SPLINE[i][0]), 0.0f, 1.0f);

			return Lerp(SPLINE[i][1], SPLINE[i + 1][1], t);
		}
	}

	return SPLINE[5][1];
}

static Game::Core::Blocks::EBlockType SurfaceBlock(Game::Core::World::EBiome p_biome)
{
	switch (p_biome)
	{
	case Game::Core::World::EBiome::OCEAN: return Game::Core::Blocks::EBlockType::SAND;
	case Game::Core::World::EBiome::BEACH: return Game::Core::Blocks::EBlockType::SAND;
	case Game::Core::World::EBiome::RIVER: return Game::Core::Blocks::EBlockType::GRAVEL;
	case Game::Core::World::EBiome::DESERT: return Game::Core::Blocks::EBlockType::SAND;
	case Game::Core::World::EBiome::MOUNTAINS: return Game::Core::Blocks::EBlockType::STONE;
	default: return Game::Core::Blocks::EBlockType::GRASS;
	}
}

static Game::Core::Blocks::EBlockType FillerBlock(Game::Core::World::EBiome p_biome)
{
	switch (p_biome)
	{
	case Game::Core::World::EBiome::OCEAN: return Game::Core::Blocks::EBlockType::SAND;
	case Game::Core::World::EBiome::BEACH: return Game::Core::Blocks::EBlockType::SAND;
	case Game::Core::World::EBiome::RIVER: return Game::Core::Blocks::EBlockType::GRAVEL;
	case Game::Core::World::EBiome::DESERT: return Game::Core::Blocks::EBlockType::SAND;
	case Game::Core::World::EBiome::MOUNTAINS: return Game::Core::Blocks::EBlockType::STONE;
	default: return Game::Core::Blocks::EBlockType::DIRT;
	}
}

void Game::Core::World::WorldGenerator::Initialize()
{
	ContinentNoise.SetSeed(Settings::WORLD_SEED);
	ContinentNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	ContinentNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	ContinentNoise.SetFractalOctaves(4);
	ContinentNoise.SetFrequency(Settings::CONTINENT_FREQUENCY);

	MountainMaskNoise.SetSeed(Settings::WORLD_SEED + 1);
	MountainMaskNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	MountainMaskNoise.SetFrequency(Settings::MOUNTAIN_MASK_FREQUENCY);

	MountainRidgeNoise.SetSeed(Settings::WORLD_SEED + 2);
	MountainRidgeNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	MountainRidgeNoise.SetFractalType(FastNoiseLite::FractalType_Ridged);
	MountainRidgeNoise.SetFractalOctaves(4);
	MountainRidgeNoise.SetFrequency(Settings::MOUNTAIN_RIDGE_FREQUENCY);

	DetailNoise.SetSeed(Settings::WORLD_SEED + 3);
	DetailNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	DetailNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	DetailNoise.SetFractalOctaves(3);
	DetailNoise.SetFrequency(Settings::DETAIL_FREQUENCY);

	RiverNoise.SetSeed(Settings::WORLD_SEED + 4);
	RiverNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	RiverNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	RiverNoise.SetFractalOctaves(2);
	RiverNoise.SetFrequency(Settings::RIVER_FREQUENCY);

	RiverWarpNoise.SetSeed(Settings::WORLD_SEED + 5);
	RiverWarpNoise.SetDomainWarpType(FastNoiseLite::DomainWarpType_OpenSimplex2);
	RiverWarpNoise.SetDomainWarpAmp(Settings::RIVER_WARP_STRENGTH);
	RiverWarpNoise.SetFrequency(Settings::RIVER_WARP_FREQUENCY);

	TemperatureNoise.SetSeed(Settings::WORLD_SEED + 6);
	TemperatureNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	TemperatureNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	TemperatureNoise.SetFractalOctaves(2);
	TemperatureNoise.SetFrequency(Settings::TEMPERATURE_FREQUENCY);

	HumidityNoise.SetSeed(Settings::WORLD_SEED + 7);
	HumidityNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	HumidityNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	HumidityNoise.SetFractalOctaves(2);
	HumidityNoise.SetFrequency(Settings::HUMIDITY_FREQUENCY);

	CaveTunnelNoise1.SetSeed(Settings::WORLD_SEED + 8);
	CaveTunnelNoise1.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	CaveTunnelNoise1.SetFrequency(Settings::CAVE_TUNNEL_FREQUENCY);

	CaveTunnelNoise2.SetSeed(Settings::WORLD_SEED + 9);
	CaveTunnelNoise2.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	CaveTunnelNoise2.SetFrequency(Settings::CAVE_TUNNEL_FREQUENCY);

	CaveThicknessNoise.SetSeed(Settings::WORLD_SEED + 10);
	CaveThicknessNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	CaveThicknessNoise.SetFrequency(Settings::CAVE_THICKNESS_FREQUENCY);

	CavernNoise.SetSeed(Settings::WORLD_SEED + 11);
	CavernNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	CavernNoise.SetFractalType(FastNoiseLite::FractalType_FBm);
	CavernNoise.SetFractalOctaves(2);
	CavernNoise.SetFrequency(Settings::CAVERN_FREQUENCY);

	OreNoise.SetSeed(Settings::WORLD_SEED + 12);
	OreNoise.SetNoiseType(FastNoiseLite::NoiseType_OpenSimplex2);
	OreNoise.SetFrequency(Settings::ORE_FREQUENCY);
}

void Game::Core::World::WorldGenerator::GenerateChunk(Chunks::Chunk& p_chunk) const
{
	if (p_chunk.Generated)
	{
		return;
	}

	p_chunk.Generated = true;
	p_chunk.MeshDirty = true;

	ColumnMap columns;

	ComputeColumns(p_chunk, columns);
	GenerateTerrain(p_chunk, columns);
	CarveCaves(p_chunk, columns);
	FillWater(p_chunk, columns);
	PlaceTrees(p_chunk, columns);
}

Game::Core::World::WorldGenerator::ColumnInfo Game::Core::World::WorldGenerator::ComputeColumn(int p_worldX, int p_worldZ) const
{
	float wx = static_cast<float>(p_worldX);
	float wz = static_cast<float>(p_worldZ);

	float continent = ContinentNoise.GetNoise(wx, wz);
	float height = ContinentHeight(continent);

	float mountainMask = Smoothstep(0.1f, 0.6f, MountainMaskNoise.GetNoise(wx, wz));
	float landFactor = Smoothstep(-0.2f, 0.1f, continent);
	float mountainFactor = mountainMask * landFactor;
	float ridge = (MountainRidgeNoise.GetNoise(wx, wz) + 1.0f) * 0.5f;

	float detail = DetailNoise.GetNoise(wx, wz);

	height += mountainFactor * ridge * Settings::MOUNTAIN_HEIGHT;
	height += detail * Settings::DETAIL_AMPLITUDE;

	float riverX = wx;
	float riverZ = wz;

	RiverWarpNoise.DomainWarp(riverX, riverZ);

	float riverDistance = std::abs(RiverNoise.GetNoise(riverX, riverZ));
	float river = 1.0f - Smoothstep(Settings::RIVER_CORE, Settings::RIVER_BANK, riverDistance);

	river *= Smoothstep(-0.25f, 0.0f, continent);

	float riverBed = static_cast<float>(Settings::RIVER_BED);

	if (river > 0.0f && height > riverBed)
	{
		height = Lerp(height, riverBed, river);
	}

	ColumnInfo column;

	column.Surface = std::clamp(static_cast<int>(height), 4, Settings::CHUNK_HEIGHT - 3);

	float temperature = TemperatureNoise.GetNoise(wx, wz);
	float humidity = HumidityNoise.GetNoise(wx, wz);

	if (river > 0.5f && column.Surface <= Settings::WATER_LEVEL + 1)
	{
		column.Biome = EBiome::RIVER;
	}
	else if (column.Surface < Settings::WATER_LEVEL - 1)
	{
		column.Biome = EBiome::OCEAN;
	}
	else if (column.Surface <= Settings::WATER_LEVEL + 1)
	{
		column.Biome = EBiome::BEACH;
	}
	else if (static_cast<float>(column.Surface) >= static_cast<float>(Settings::MOUNTAIN_STONE_LINE) + detail * 8.0f)
	{
		column.Biome = EBiome::MOUNTAINS;
	}
	else if (temperature > 0.3f && humidity < 0.0f)
	{
		column.Biome = EBiome::DESERT;
	}
	else if (humidity > 0.15f)
	{
		column.Biome = EBiome::FOREST;
	}
	else
	{
		column.Biome = EBiome::PLAINS;
	}

	return column;
}

void Game::Core::World::WorldGenerator::ComputeColumns(const Chunks::Chunk& p_chunk, ColumnMap& p_columns) const
{
	for (int lx = 0; lx < Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Settings::CHUNK_SIZE; ++lz)
		{
			p_columns[lx][lz] = ComputeColumn(p_chunk.ChunkX * Settings::CHUNK_SIZE + lx, p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz);
		}
	}
}

void Game::Core::World::WorldGenerator::GenerateTerrain(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const
{
	for (int lx = 0; lx < Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Settings::CHUNK_SIZE; ++lz)
		{
			const ColumnInfo& column = p_columns[lx][lz];
			int surface = column.Surface;

			bool underwater = column.Biome == EBiome::OCEAN || column.Biome == EBiome::BEACH || column.Biome == EBiome::RIVER;
			int fillerDepth = underwater ? Settings::FILLER_DEPTH_UNDERWATER : Settings::FILLER_DEPTH;

			float wx = static_cast<float>(p_chunk.ChunkX * Settings::CHUNK_SIZE + lx);
			float wz = static_cast<float>(p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz);

			for (int ly = 0; ly < Settings::CHUNK_HEIGHT; ++ly)
			{
				if (ly == 0)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::BEDROCK;
				}
				else if (ly > surface)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::AIR;
				}
				else if (ly == surface)
				{
					p_chunk.Blocks[lx][ly][lz] = SurfaceBlock(column.Biome);
				}
				else if (ly >= surface - fillerDepth)
				{
					p_chunk.Blocks[lx][ly][lz] = FillerBlock(column.Biome);
				}
				else
				{
					float ore = OreNoise.GetNoise(wx, static_cast<float>(ly), wz);

					if (ly <= Settings::GOLD_ORE_MAX_Y && ore > Settings::GOLD_ORE_THRESHOLD)
					{
						p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::GOLD_ORE;
					}
					else if (ore > Settings::COAL_ORE_THRESHOLD)
					{
						p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::COAL_ORE;
					}
					else if (ly <= Settings::IRON_ORE_MAX_Y && ore < -Settings::IRON_ORE_THRESHOLD)
					{
						p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::IRON_ORE;
					}
					else
					{
						p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::STONE;
					}
				}
			}
		}
	}
}

void Game::Core::World::WorldGenerator::CarveCaves(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const
{
	for (int lx = 0; lx < Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Settings::CHUNK_SIZE; ++lz)
		{
			const ColumnInfo& column = p_columns[lx][lz];
			int surface = column.Surface;

			bool waterColumn = surface <= Settings::WATER_LEVEL + 1;
			int maxCarveY = waterColumn ? surface - Settings::CAVE_WATER_ROOF : surface;

			float wx = static_cast<float>(p_chunk.ChunkX * Settings::CHUNK_SIZE + lx);
			float wz = static_cast<float>(p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz);

			float thickness = Settings::CAVE_TUNNEL_THRESHOLD * (1.0f + 0.5f * CaveThicknessNoise.GetNoise(wx, wz));

			for (int ly = Settings::CAVE_MIN_Y; ly <= maxCarveY; ++ly)
			{
				float wy = static_cast<float>(ly) * Settings::CAVE_VERTICAL_SQUASH;

				float n1 = CaveTunnelNoise1.GetNoise(wx, wy, wz);
				float n2 = CaveTunnelNoise2.GetNoise(wx, wy, wz);

				float localThickness = thickness;

				if (surface - ly < Settings::CAVE_SURFACE_TAPER)
				{
					localThickness *= 0.75f;
				}

				bool carve = std::abs(n1) < localThickness && std::abs(n2) < localThickness;

				if (!carve && ly >= Settings::CAVERN_MIN_Y && ly < Settings::CAVERN_MAX_Y)
				{
					float cavern = CavernNoise.GetNoise(wx, static_cast<float>(ly), wz);
					float fade = Smoothstep(static_cast<float>(Settings::CAVERN_MAX_Y - 6), static_cast<float>(Settings::CAVERN_MAX_Y), static_cast<float>(ly));

					if (cavern > Settings::CAVERN_THRESHOLD + fade * 0.6f)
					{
						carve = true;
					}
				}

				if (carve)
				{
					p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::AIR;
				}
			}
		}
	}
}

void Game::Core::World::WorldGenerator::FillWater(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const
{
	for (int lx = 0; lx < Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Settings::CHUNK_SIZE; ++lz)
		{
			if (p_columns[lx][lz].Surface >= Settings::WATER_LEVEL)
			{
				continue;
			}

			for (int ly = Settings::WATER_LEVEL; ly >= 1; --ly)
			{
				if (p_chunk.Blocks[lx][ly][lz] != Blocks::EBlockType::AIR)
				{
					break;
				}

				p_chunk.Blocks[lx][ly][lz] = Blocks::EBlockType::WATER;
			}
		}
	}
}

void Game::Core::World::WorldGenerator::PlaceTrees(Chunks::Chunk& p_chunk, const ColumnMap& p_columns) const
{
	for (int lx = Settings::TREE_MARGIN; lx < Settings::CHUNK_SIZE - Settings::TREE_MARGIN; ++lx)
	{
		for (int lz = Settings::TREE_MARGIN; lz < Settings::CHUNK_SIZE - Settings::TREE_MARGIN; ++lz)
		{
			const ColumnInfo& column = p_columns[lx][lz];

			float density = 0.0f;

			if (column.Biome == EBiome::FOREST)
			{
				density = Settings::TREE_DENSITY_FOREST;
			}
			else if (column.Biome == EBiome::PLAINS)
			{
				density = Settings::TREE_DENSITY_PLAINS;
			}

			if (density <= 0.0f)
			{
				continue;
			}

			int wx = p_chunk.ChunkX * Settings::CHUNK_SIZE + lx;
			int wz = p_chunk.ChunkZ * Settings::CHUNK_SIZE + lz;

			if (TreeHash(wx, wz) >= density)
			{
				continue;
			}

			int sy = column.Surface;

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
