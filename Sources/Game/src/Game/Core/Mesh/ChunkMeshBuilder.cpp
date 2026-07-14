#include "Game/Core/Mesh/ChunkMeshBuilder.h"

#include <algorithm>

#include "Game/Core/Atlas/AtlasTile.h"
#include "Game/Core/Blocks/BlockFaces.h"
#include "Game/Core/World/Settings/WorldSettings.h"

static void PushQuad(std::vector<OnyxRendering::Geometry::Vertex>& p_verts, float p_tint, float p_alpha, const Game::Core::Atlas::AtlasTile& p_tile, float p_x0, float p_y0, float p_z0, float p_x1, float p_y1, float p_z1, float p_x2, float p_y2, float p_z2, float p_x3, float p_y3, float p_z3)
{
	const float u0 = p_tile.U0();
	const float v0 = p_tile.V0();
	const float u1 = p_tile.U1();
	const float v1 = p_tile.V1();

	const glm::vec4 color(p_tint, p_tint, p_tint, p_alpha);
	const glm::vec3 normal(0.0f);

	p_verts.push_back({ {p_x0, p_y0, p_z0}, color, normal, {u0, v1} });
	p_verts.push_back({ {p_x1, p_y1, p_z1}, color, normal, {u0, v0} });
	p_verts.push_back({ {p_x2, p_y2, p_z2}, color, normal, {u1, v0} });
	p_verts.push_back({ {p_x3, p_y3, p_z3}, color, normal, {u1, v1} });
}

Game::Core::Mesh::ChunkMeshData Game::Core::Mesh::ChunkMeshBuilder::Build(const Chunks::Chunk& p_chunk) const
{
	ChunkMeshData result;

	const int baseX = p_chunk.ChunkX * Game::Core::World::Settings::CHUNK_SIZE;
	const int baseZ = p_chunk.ChunkZ * Game::Core::World::Settings::CHUNK_SIZE;

	int maxY = 0;

	for (int lx = 0; lx < Game::Core::World::Settings::CHUNK_SIZE; ++lx)
	{
		for (int lz = 0; lz < Game::Core::World::Settings::CHUNK_SIZE; ++lz)
		{
			for (int ly = Game::Core::World::Settings::CHUNK_HEIGHT - 1; ly >= 0; --ly)
			{
				if (p_chunk.Blocks[lx][ly][lz] != Game::Core::Blocks::EBlockType::AIR)
				{
					if (ly > maxY)
					{
						maxY = ly;
					}

					break;
				}
			}
		}
	}

	maxY = std::min(maxY + 1, Game::Core::World::Settings::CHUNK_HEIGHT - 1);

	auto shouldDrawFace = [](Game::Core::Blocks::EBlockType p_current, Game::Core::Blocks::EBlockType p_neighbor)
	{
		if (p_neighbor == Game::Core::Blocks::EBlockType::AIR)
		{
			return true;
		}

		if (p_current == Game::Core::Blocks::EBlockType::LEAVES && p_neighbor == Game::Core::Blocks::EBlockType::LEAVES)
		{
			return true;
		}

		if (p_current == Game::Core::Blocks::EBlockType::WATER || p_current == Game::Core::Blocks::EBlockType::LEAVES)
		{
			return false;
		}

		if (p_neighbor == Game::Core::Blocks::EBlockType::LEAVES || p_neighbor == Game::Core::Blocks::EBlockType::WATER)
		{
			return true;
		}

		return false;
	};

	for (int lx = 0; lx < Game::Core::World::Settings::CHUNK_SIZE; ++lx)
	{
		for (int ly = 0; ly <= maxY; ++ly)
		{
			for (int lz = 0; lz < Game::Core::World::Settings::CHUNK_SIZE; ++lz)
			{
				const Game::Core::Blocks::EBlockType block = p_chunk.Blocks[lx][ly][lz];

				if (block == Game::Core::Blocks::EBlockType::AIR)
				{
					continue;
				}

				const float x = static_cast<float>(baseX + lx);
				const float y = static_cast<float>(ly);
				const float z = static_cast<float>(baseZ + lz);

				const Game::Core::Blocks::BlockFaces faces = Game::Core::Blocks::GetBlockFaces(block);

				auto& targetVerts = (block == Game::Core::Blocks::EBlockType::WATER) ? result.WaterVertices : result.OpaqueVertices;
				const float alpha = (block == Game::Core::Blocks::EBlockType::WATER) ? Game::Core::World::Settings::WATER_ALPHA : 1.0f;

				if (shouldDrawFace(block, p_chunk.GetBlock(lx, ly + 1, lz)))
				{
					PushQuad(targetVerts, Game::Core::World::Settings::TINT_TOP, alpha, faces.Top, x, y + 1, z + 1, x, y + 1, z, x + 1, y + 1, z, x + 1, y + 1, z + 1);
				}

				if (shouldDrawFace(block, p_chunk.GetBlock(lx, ly - 1, lz)))
				{
					PushQuad(targetVerts, Game::Core::World::Settings::TINT_BOT, alpha, faces.Bottom, x, y, z, x, y, z + 1, x + 1, y, z + 1, x + 1, y, z);
				}

				if (shouldDrawFace(block, p_chunk.GetBlock(lx, ly, lz + 1)))
				{
					PushQuad(targetVerts, Game::Core::World::Settings::TINT_NS, alpha, faces.Side, x, y, z + 1, x, y + 1, z + 1, x + 1, y + 1, z + 1, x + 1, y, z + 1);
				}

				if (shouldDrawFace(block, p_chunk.GetBlock(lx, ly, lz - 1)))
				{
					PushQuad(targetVerts, Game::Core::World::Settings::TINT_NS, alpha, faces.Side, x + 1, y, z, x + 1, y + 1, z, x, y + 1, z, x, y, z);
				}

				if (shouldDrawFace(block, p_chunk.GetBlock(lx + 1, ly, lz)))
				{
					PushQuad(targetVerts, Game::Core::World::Settings::TINT_EW, alpha, faces.Side, x + 1, y, z + 1, x + 1, y + 1, z + 1, x + 1, y + 1, z, x + 1, y, z);
				}

				if (shouldDrawFace(block, p_chunk.GetBlock(lx - 1, ly, lz)))
				{
					PushQuad(targetVerts, Game::Core::World::Settings::TINT_EW, alpha, faces.Side, x, y, z, x, y + 1, z, x, y + 1, z + 1, x, y, z + 1);
				}
			}
		}
	}

	return result;
}
