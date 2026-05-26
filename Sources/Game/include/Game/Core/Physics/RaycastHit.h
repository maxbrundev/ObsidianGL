#pragma once

#include <glm/vec3.hpp>

#include "Game/Core/Blocks/EBlockType.h"

namespace Game::Core::Physics
{
	struct RaycastHit
	{
		glm::ivec3 BlockPosition = glm::ivec3(0);
		glm::ivec3 FaceNormal = glm::ivec3(0);
		Blocks::EBlockType BlockType = Blocks::EBlockType::AIR;
		float Distance = 0.0f;
	};
}
