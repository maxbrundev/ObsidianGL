#include "Game/Core/World/World.h"

#include <cmath>
#include <functional>
#include <limits>

void Game::Core::World::World::Initialize()
{
	m_generator.Initialize();

	const int generationDistance = Game::Core::World::Settings::RENDER_DISTANCE + 1;

	for (int dx = -generationDistance; dx <= generationDistance; ++dx)
	{
		for (int dz = -generationDistance; dz <= generationDistance; ++dz)
		{
			GetOrCreateChunk(dx, dz);
		}
	}
}

void Game::Core::World::World::Shutdown()
{
	for (auto& [key, chunk] : m_chunks)
	{
		delete chunk;
	}

	m_chunks.clear();
}

void Game::Core::World::World::ToggleFreeze()
{
	m_frozen = !m_frozen;
}

void Game::Core::World::World::Update(float p_cameraX, float p_cameraZ, int p_renderDistance)
{
	if (m_frozen)
	{
		return;
	}

	const int playerCX = static_cast<int>(std::floor(p_cameraX / Game::Core::World::Settings::CHUNK_SIZE));
	const int playerCZ = static_cast<int>(std::floor(p_cameraZ / Game::Core::World::Settings::CHUNK_SIZE));

	const int generationDistance = p_renderDistance + 1;

	int generationBudget = 8;

	auto tryGenerate = [&](int p_dx, int p_dz)
	{
		if (generationBudget <= 0)
		{
			return;
		}

		const Chunks::ChunkKey key = { playerCX + p_dx, playerCZ + p_dz };

		if (m_chunks.find(key) == m_chunks.end())
		{
			GetOrCreateChunk(playerCX + p_dx, playerCZ + p_dz);
			--generationBudget;
		}
	};

	auto walkRing = [&](int p_radius, std::function<void(int, int)> p_func)
	{
		if (p_radius == 0)
		{
			p_func(0, 0);

			return;
		}

		for (int dx = -p_radius; dx <= p_radius; ++dx)
		{
			p_func(dx, -p_radius);
		}

		for (int dz = -p_radius + 1; dz <= p_radius; ++dz)
		{
			p_func(p_radius, dz);
		}

		for (int dx = p_radius - 1; dx >= -p_radius; --dx)
		{
			p_func(dx, p_radius);
		}

		for (int dz = p_radius - 1; dz >= -p_radius + 1; --dz)
		{
			p_func(-p_radius, dz);
		}
	};

	for (int radius = 0; radius <= generationDistance && generationBudget > 0; ++radius)
	{
		walkRing(radius, tryGenerate);
	}

	for (auto it = m_chunks.begin(); it != m_chunks.end();)
	{
		if (std::abs(it->first.first - playerCX) > p_renderDistance + 2 || std::abs(it->first.second - playerCZ) > p_renderDistance + 2)
		{
			DestroyChunk(it->second);

			it = m_chunks.erase(it);
		}
		else
		{
			++it;
		}
	}
}

Game::Core::Blocks::EBlockType Game::Core::World::World::GetBlock(int p_worldX, int p_worldY, int p_worldZ) const
{
	if (p_worldY < 0)
	{
		return Blocks::EBlockType::BEDROCK;
	}

	if (p_worldY >= Settings::CHUNK_HEIGHT)
	{
		return Blocks::EBlockType::AIR;
	}

	const int cx = static_cast<int>(std::floor(static_cast<float>(p_worldX) / Game::Core::World::Settings::CHUNK_SIZE));
	const int cz = static_cast<int>(std::floor(static_cast<float>(p_worldZ) / Game::Core::World::Settings::CHUNK_SIZE));
	const int lx = p_worldX - cx * Game::Core::World::Settings::CHUNK_SIZE;
	const int lz = p_worldZ - cz * Game::Core::World::Settings::CHUNK_SIZE;

	auto it = m_chunks.find({ cx, cz });

	if (it == m_chunks.end())
	{
		return Game::Core::Blocks::EBlockType::STONE;
	}

	return it->second->Blocks[lx][p_worldY][lz];
}

void Game::Core::World::World::SetBlock(int p_worldX, int p_worldY, int p_worldZ, Game::Core::Blocks::EBlockType p_blockType)
{
	if (p_worldY < 0 || p_worldY >= Game::Core::World::Settings::CHUNK_HEIGHT)
	{
		return;
	}

	const int cx = static_cast<int>(std::floor(static_cast<float>(p_worldX) / Game::Core::World::Settings::CHUNK_SIZE));
	const int cz = static_cast<int>(std::floor(static_cast<float>(p_worldZ) / Game::Core::World::Settings::CHUNK_SIZE));
	const int lx = p_worldX - cx * Game::Core::World::Settings::CHUNK_SIZE;
	const int lz = p_worldZ - cz * Game::Core::World::Settings::CHUNK_SIZE;

	auto it = m_chunks.find({ cx, cz });

	if (it == m_chunks.end())
	{
		return;
	}

	Game::Core::Chunks::Chunk& chunk = *it->second;

	if (chunk.Blocks[lx][p_worldY][lz] == p_blockType)
	{
		return;
	}

	chunk.Blocks[lx][p_worldY][lz] = p_blockType;
	chunk.MeshDirty = true;

	chunk.UpdateNeighbors(lx, lz);
}

bool Game::Core::World::World::Raycast(const glm::vec3& p_origin, const glm::vec3& p_direction, float p_maxDistance, Game::Core::Physics::RaycastHit& p_hit) const
{
	if (glm::dot(p_direction, p_direction) < 1e-8f)
	{
		return false;
	}

	const glm::vec3 direction = glm::normalize(p_direction);

	int voxelX = static_cast<int>(std::floor(p_origin.x));
	int voxelY = static_cast<int>(std::floor(p_origin.y));
	int voxelZ = static_cast<int>(std::floor(p_origin.z));

	const int stepX = (direction.x > 0.0f) ? 1 : (direction.x < 0.0f ? -1 : 0);
	const int stepY = (direction.y > 0.0f) ? 1 : (direction.y < 0.0f ? -1 : 0);
	const int stepZ = (direction.z > 0.0f) ? 1 : (direction.z < 0.0f ? -1 : 0);

	constexpr float infinity = std::numeric_limits<float>::infinity();

	const float tDeltaX = (stepX != 0) ? std::abs(1.0f / direction.x) : infinity;
	const float tDeltaY = (stepY != 0) ? std::abs(1.0f / direction.y) : infinity;
	const float tDeltaZ = (stepZ != 0) ? std::abs(1.0f / direction.z) : infinity;

	auto nextBoundaryDistance = [](float p_origin, int p_cell, int p_step)
	{
		if (p_step > 0)
		{
			return static_cast<float>(p_cell + 1) - p_origin;
		}

		if (p_step < 0)
		{
			return p_origin - static_cast<float>(p_cell);
		}

		return 0.0f;
	};

	float tMaxX = (stepX != 0) ? nextBoundaryDistance(p_origin.x, voxelX, stepX) * tDeltaX : infinity;
	float tMaxY = (stepY != 0) ? nextBoundaryDistance(p_origin.y, voxelY, stepY) * tDeltaY : infinity;
	float tMaxZ = (stepZ != 0) ? nextBoundaryDistance(p_origin.z, voxelZ, stepZ) * tDeltaZ : infinity;

	glm::ivec3 faceNormal(0);
	float travelled = 0.0f;

	while (travelled <= p_maxDistance)
	{
		if (voxelY >= 0 && voxelY < Game::Core::World::Settings::CHUNK_HEIGHT)
		{
			const int cx = static_cast<int>(std::floor(static_cast<float>(voxelX) / Game::Core::World::Settings::CHUNK_SIZE));
			const int cz = static_cast<int>(std::floor(static_cast<float>(voxelZ) / Game::Core::World::Settings::CHUNK_SIZE));

			auto it = m_chunks.find({ cx, cz });

			if (it != m_chunks.end())
			{
				const int lx = voxelX - cx * Game::Core::World::Settings::CHUNK_SIZE;
				const int lz = voxelZ - cz * Game::Core::World::Settings::CHUNK_SIZE;

				const Game::Core::Blocks::EBlockType block = it->second->Blocks[lx][voxelY][lz];

				if (block != Game::Core::Blocks::EBlockType::AIR && block != Game::Core::Blocks::EBlockType::WATER)
				{
					p_hit.BlockPosition = glm::ivec3(voxelX, voxelY, voxelZ);
					p_hit.FaceNormal = faceNormal;
					p_hit.BlockType = block;
					p_hit.Distance = travelled;

					return true;
				}
			}
		}

		if (tMaxX < tMaxY && tMaxX < tMaxZ)
		{
			travelled = tMaxX;
			voxelX += stepX;
			tMaxX += tDeltaX;
			faceNormal = glm::ivec3(-stepX, 0, 0);
		}
		else if (tMaxY < tMaxZ)
		{
			travelled = tMaxY;
			voxelY += stepY;
			tMaxY += tDeltaY;
			faceNormal = glm::ivec3(0, -stepY, 0);
		}
		else
		{
			travelled = tMaxZ;
			voxelZ += stepZ;
			tMaxZ += tDeltaZ;
			faceNormal = glm::ivec3(0, 0, -stepZ);
		}
	}

	return false;
}

Game::Core::Chunks::Chunk* Game::Core::World::World::GetOrCreateChunk(int p_chunkX, int p_chunkZ)
{
	const Game::Core::Chunks::ChunkKey key = { p_chunkX, p_chunkZ };

	auto it = m_chunks.find(key);

	if (it != m_chunks.end())
	{
		return it->second;
	}

	Game::Core::Chunks::Chunk* chunk = new Game::Core::Chunks::Chunk();

	chunk->ChunkX = p_chunkX;
	chunk->ChunkZ = p_chunkZ;

	m_chunks.emplace(key, chunk);

	m_generator.GenerateChunk(*chunk);

	WireNeighbors(*chunk);

	return chunk;
}

void Game::Core::World::World::WireNeighbors(Chunks::Chunk& p_chunk)
{
	auto find = [&](int p_chunkX, int p_chunkZ)
	{
		const Game::Core::Chunks::ChunkKey key = { p_chunkX, p_chunkZ };
		auto it = m_chunks.find(key);

		return (it != m_chunks.end()) ? it->second : nullptr;
	};

	Chunks::Chunk* left = find(p_chunk.ChunkX - 1, p_chunk.ChunkZ);
	Chunks::Chunk* right = find(p_chunk.ChunkX + 1, p_chunk.ChunkZ);
	Chunks::Chunk* top = find(p_chunk.ChunkX, p_chunk.ChunkZ - 1);
	Chunks::Chunk* bottom = find(p_chunk.ChunkX, p_chunk.ChunkZ + 1);

	p_chunk.SetNeighbors(left, right, top, bottom);

	if (left)
	{
		left->NeighborChunks.Right = &p_chunk;
		left->MeshDirty = true;
	}

	if (right)
	{
		right->NeighborChunks.Left = &p_chunk;
		right->MeshDirty = true;
	}

	if (top)
	{
		top->NeighborChunks.Bottom = &p_chunk;
		top->MeshDirty = true;
	}

	if (bottom)
	{
		bottom->NeighborChunks.Top = &p_chunk;
		bottom->MeshDirty = true;
	}
}

void Game::Core::World::World::DestroyChunk(Chunks::Chunk* p_chunk)
{
	p_chunk->ClearNeighborBackPointers();
	delete p_chunk;
}
