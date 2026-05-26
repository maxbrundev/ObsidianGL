#pragma once

#include <glm/mat4x4.hpp>

namespace OnyxEngine::Rendering::Data
{
	struct EngineDrawableDescriptor
	{
		glm::mat4 ModelMatrix = glm::mat4(1.0f);
		glm::mat4 UserMatrix = glm::mat4(1.0f);
	};
}
