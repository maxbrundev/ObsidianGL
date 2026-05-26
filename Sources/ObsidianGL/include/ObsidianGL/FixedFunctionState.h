#pragma once

#include <glm/mat4x4.hpp>

namespace ObsidianGL
{
	struct FixedFunctionState
	{
		glm::mat4 ModelViewMatrix = glm::mat4(1.0f);
		glm::mat4 ProjectionMatrix = glm::mat4(1.0f);
	};
}