#pragma once

#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxRendering/Entities/Camera.h"

namespace OnyxRendering::Data
{
	struct FrameDescriptor
	{
		uint16_t Width = 0;
		uint16_t Height = 0;
		glm::vec3 CameraPosition = {};
		Entities::Camera* Camera = nullptr;
	};
}
