#pragma once

#include <variant>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <glm/mat3x3.hpp>
#include <glm/mat4x4.hpp>

namespace OnyxRendering::Resources
{
	class Texture;

	using MaterialPropertyType = std::variant<
		std::monostate,
		int,
		float,
		glm::vec2,
		glm::vec3,
		glm::vec4,
		glm::mat3,
		glm::mat4,
		Texture*
	>;

	struct MaterialProperty
	{
		MaterialPropertyType Value;
		MaterialPropertyType DefaultValue;
		bool SingleUse = false;
	};
}
