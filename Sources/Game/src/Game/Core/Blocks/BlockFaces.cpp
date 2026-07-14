#include "Game/Core/Blocks/BlockFaces.h"

#include "Game/Core/Blocks/BlockTiles.h"

Game::Core::Blocks::BlockFaces Game::Core::Blocks::GetBlockFaces(EBlockType p_block)
{
	switch (p_block)
	{
	case EBlockType::GRASS: return { TILE_GRASS_TOP, TILE_GRASS_SIDE, TILE_DIRT };
	case EBlockType::DIRT: return { TILE_DIRT, TILE_DIRT, TILE_DIRT };
	case EBlockType::STONE: return { TILE_STONE, TILE_STONE, TILE_STONE };
	case EBlockType::BEDROCK: return { TILE_BEDROCK, TILE_BEDROCK, TILE_BEDROCK };
	case EBlockType::LOG: return { TILE_LOG_TOP, TILE_LOG_SIDE, TILE_LOG_TOP };
	case EBlockType::LEAVES: return { TILE_LEAVES, TILE_LEAVES, TILE_LEAVES };
	case EBlockType::WATER: return { TILE_WATER, TILE_WATER, TILE_WATER };
	case EBlockType::SAND: return { TILE_SAND, TILE_SAND, TILE_SAND };
	case EBlockType::GRAVEL: return { TILE_GRAVEL, TILE_GRAVEL, TILE_GRAVEL };
	case EBlockType::COAL_ORE: return { TILE_COAL_ORE, TILE_COAL_ORE, TILE_COAL_ORE };
	case EBlockType::IRON_ORE: return { TILE_IRON_ORE, TILE_IRON_ORE, TILE_IRON_ORE };
	case EBlockType::GOLD_ORE: return { TILE_GOLD_ORE, TILE_GOLD_ORE, TILE_GOLD_ORE };
	default: return { TILE_STONE, TILE_STONE, TILE_STONE };
	}
}
