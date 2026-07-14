#pragma once

#include <glm/vec4.hpp>

#include "ObsidianGL/Defines/Defines.h"

namespace ObsidianGL::Geometry
{
	struct ClipVertex
	{
		alignas(32) glm::vec4 Position;

		float Varyings[OGL_MAX_VARYING_FLOATS];
	};
}
