#pragma once

#include <cstdint>

namespace Game::Core::Blocks
{
	enum class EBlockType : uint8_t
	{
		AIR,
		GRASS,
		DIRT,
		STONE,
		BEDROCK,
		LOG,
		LEAVES,
		WATER,
		SAND
	};
}
