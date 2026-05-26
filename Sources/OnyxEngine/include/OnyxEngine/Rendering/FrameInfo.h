#pragma once

#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxEngine/Entities/Camera.h"

namespace OnyxEngine::Rendering
{
	struct FrameInfo
	{
		uint16_t Width = 0;
		uint16_t Height = 0;
		glm::vec3 CameraPosition = {};
		glm::quat CameraRotation = {};
		Entities::Camera* Camera = nullptr;
	};
}
