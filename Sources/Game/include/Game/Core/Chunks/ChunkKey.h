#pragma once

#include <functional>
#include <utility>

namespace Game::Core::Chunks
{
	using ChunkKey = std::pair<int, int>;

	struct ChunkKeyHash
	{
		size_t operator()(const ChunkKey& p_key) const
		{
			return std::hash<int>()(p_key.first) ^ (std::hash<int>()(p_key.second) << 16);
		}
	};
}
