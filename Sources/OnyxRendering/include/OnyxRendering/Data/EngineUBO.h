#pragma once

#include <glm/glm.hpp>

namespace OnyxRendering::Data
{
	struct EngineUBO
	{
		glm::mat4 Model = glm::mat4(1.0f);
		glm::mat4 View = glm::mat4(1.0f);
		glm::mat4 Projection = glm::mat4(1.0f);
		glm::vec3 ViewPos = glm::vec3(0.0f);
		float Time = 0.0f;
	};
}
