#include "Game/Core/Chunks/Chunk.h"

void Game::Core::Chunks::Chunk::SetNeighbors(Chunk* p_left, Chunk* p_right, Chunk* p_top, Chunk* p_bottom)
{
	NeighborChunks.Left = p_left;
	NeighborChunks.Right = p_right;
	NeighborChunks.Top = p_top;
	NeighborChunks.Bottom = p_bottom;
}

void Game::Core::Chunks::Chunk::ClearNeighborBackPointers()
{
	if (NeighborChunks.Left && NeighborChunks.Left->NeighborChunks.Right == this)
	{
		NeighborChunks.Left->NeighborChunks.Right = nullptr;
	}

	if (NeighborChunks.Right && NeighborChunks.Right->NeighborChunks.Left == this)
	{
		NeighborChunks.Right->NeighborChunks.Left = nullptr;
	}

	if (NeighborChunks.Top && NeighborChunks.Top->NeighborChunks.Bottom == this)
	{
		NeighborChunks.Top->NeighborChunks.Bottom = nullptr;
	}

	if (NeighborChunks.Bottom && NeighborChunks.Bottom->NeighborChunks.Top == this)
	{
		NeighborChunks.Bottom->NeighborChunks.Top = nullptr;
	}
}

void Game::Core::Chunks::Chunk::UpdateNeighbors(int p_localX, int p_localZ)
{
	if (p_localX == 0 && NeighborChunks.Left)
	{
		NeighborChunks.Left->MeshDirty = true;
	}

	if (p_localX == World::Settings::CHUNK_SIZE - 1 && NeighborChunks.Right)
	{
		NeighborChunks.Right->MeshDirty = true;
	}

	if (p_localZ == 0 && NeighborChunks.Top)
	{
		NeighborChunks.Top->MeshDirty = true;
	}

	if (p_localZ == World::Settings::CHUNK_SIZE - 1 && NeighborChunks.Bottom)
	{
		NeighborChunks.Bottom->MeshDirty = true;
	}
}

Game::Core::Blocks::EBlockType Game::Core::Chunks::Chunk::GetBlock(int p_localX, int p_localY, int p_localZ) const
{
	if (p_localY < 0)
	{
		return Blocks::EBlockType::BEDROCK;
	}

	if (p_localY >= World::Settings::CHUNK_HEIGHT)
	{
		return Blocks::EBlockType::AIR;
	}

	if (p_localX >= 0 && p_localX < World::Settings::CHUNK_SIZE && p_localZ >= 0 && p_localZ < World::Settings::CHUNK_SIZE)
	{
		return Blocks[p_localX][p_localY][p_localZ];
	}

	if (p_localX < 0)
	{
		if (!NeighborChunks.Left)
		{
			return Blocks::EBlockType::STONE;
		}

		return NeighborChunks.Left->Blocks[World::Settings::CHUNK_SIZE - 1][p_localY][p_localZ];
	}

	if (p_localX >= World::Settings::CHUNK_SIZE)
	{
		if (!NeighborChunks.Right)
		{
			return Blocks::EBlockType::STONE;
		}

		return NeighborChunks.Right->Blocks[0][p_localY][p_localZ];
	}

	if (p_localZ < 0)
	{
		if (!NeighborChunks.Top)
		{
			return Blocks::EBlockType::STONE;
		}

		return NeighborChunks.Top->Blocks[p_localX][p_localY][World::Settings::CHUNK_SIZE - 1];
	}

	if (!NeighborChunks.Bottom)
	{
		return Blocks::EBlockType::STONE;
	}

	return NeighborChunks.Bottom->Blocks[p_localX][p_localY][0];
}
