#pragma once

#include <glm/vec3.hpp>

namespace OnyxRendering::Geometry
{
	struct BoundingSphere
	{
		glm::vec3 Position = glm::vec3(0.0f);
		float Radius = 0.0f;
	};
}
