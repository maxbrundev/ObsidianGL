#pragma once

#include "Game/Core/Chunks/Chunk.h"
#include "Game/Core/Mesh/ChunkMeshData.h"

namespace Game::Core::Mesh
{
	class ChunkMeshBuilder
	{
	public:
		ChunkMeshData Build(const Chunks::Chunk& p_chunk) const;
	};
}
