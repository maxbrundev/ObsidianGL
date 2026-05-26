#pragma once

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include "ObsidianGL/Defines/Defines.h"

namespace ObsidianGL::Geometry
{
	struct ClipVertex
	{
		alignas(32) glm::vec4 Position;
		alignas(32) glm::vec4 Color;
		alignas(32) glm::vec3 Normal;
		glm::vec2 TexCoord;

		glm::vec4 Varyings[OGL_MAX_VARYING_SLOTS];
	};
}
