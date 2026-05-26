#pragma once

#include <glm/vec4.hpp>

#include "ObsidianGL/Defines/Defines.h"

namespace ObsidianGL::Programs
{
	struct VaryingStorage
	{
		glm::vec4 VertexData[3][OGL_MAX_VARYING_SLOTS] = {};
		glm::vec4 Interpolated[OGL_MAX_VARYING_SLOTS] = {};
	};
}
