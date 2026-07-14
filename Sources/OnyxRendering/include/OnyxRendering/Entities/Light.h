#pragma once

#include <glm/vec3.hpp>
#include <glm/mat4x4.hpp>

#include "OnyxRendering/Settings/ELightType.h"

namespace OnyxMaths
{
	class Transform;
}

namespace OnyxRendering::Entities
{
	class Light
	{
	public:
		Light(OnyxMaths::Transform& p_transform);

		glm::mat4 GenerateMatrix() const;

		glm::vec3 Color = glm::vec3(1.0f);
		float Intensity = 1.0f;
		Settings::ELightType Type = Settings::ELightType::DIRECTIONAL;

		float Constant = 0.0f;
		float Linear = 0.0f;
		float Quadratic = 1.0f;
		float Cutoff = 12.0f;
		float OuterCutoff = 15.0f;

	private:
		OnyxMaths::Transform& m_transform;
	};
}
