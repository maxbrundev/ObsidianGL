#pragma once

#include "Game/Core/Atlas/AtlasTile.h"
#include "Game/Core/Blocks/EBlockType.h"

namespace Game::Core::Blocks
{
	struct BlockFaces
	{
		Atlas::AtlasTile Top;
		Atlas::AtlasTile Side;
		Atlas::AtlasTile Bottom;
	};

	BlockFaces GetBlockFaces(EBlockType p_block);
}
