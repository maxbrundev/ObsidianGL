#pragma once

#include "Game/Core/Atlas/AtlasTile.h"

namespace Game::Core::Blocks
{
	constexpr Atlas::AtlasTile TILE_GRASS_TOP  = { .Col = 0,  .Row = 0 };
	constexpr Atlas::AtlasTile TILE_GRASS_SIDE = { .Col = 3,  .Row = 0 };
	constexpr Atlas::AtlasTile TILE_DIRT       = { .Col = 2,  .Row = 0 };
	constexpr Atlas::AtlasTile TILE_STONE      = { .Col = 1,  .Row = 0 };
	constexpr Atlas::AtlasTile TILE_BEDROCK    = { .Col = 1,  .Row = 1 };
	constexpr Atlas::AtlasTile TILE_LOG_TOP    = { .Col = 5,  .Row = 1 };
	constexpr Atlas::AtlasTile TILE_LOG_SIDE   = { .Col = 4,  .Row = 1 };
	constexpr Atlas::AtlasTile TILE_LEAVES     = { .Col = 6,  .Row = 1 };
	constexpr Atlas::AtlasTile TILE_WATER      = { .Col = 14, .Row = 0 };
	constexpr Atlas::AtlasTile TILE_SAND       = { .Col = 2,  .Row = 1 };
	constexpr Atlas::AtlasTile TILE_GRAVEL = { .Col = 3, .Row = 1 };
	constexpr Atlas::AtlasTile TILE_COAL_ORE = { .Col = 2, .Row = 2 };
	constexpr Atlas::AtlasTile TILE_IRON_ORE = { .Col = 1, .Row = 2 };
	constexpr Atlas::AtlasTile TILE_GOLD_ORE = { .Col = 0, .Row = 2 };
}
