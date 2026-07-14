#include "OnyxRendering/Entities/Light.h"

#include <bit>
#include <cstdint>

#include <glm/vec4.hpp>

#include "OnyxRendering/Data/Color.h"
#include "OnyxMaths/Transform.h"

OnyxRendering::Entities::Light::Light(OnyxMaths::Transform& p_transform) :
m_transform(p_transform)
{
}

glm::mat4 OnyxRendering::Entities::Light::GenerateMatrix() const
{
	glm::mat4 result(0.0f);

	const glm::vec3& position = m_transform.GetWorldPosition();
	const glm::vec3 forward = m_transform.GetWorldForward();
	const uint32_t packedColor = Data::Color(Color).Pack();

	result[0] = glm::vec4(position, Constant);
	result[1] = glm::vec4(forward, Linear);
	result[2] = glm::vec4(std::bit_cast<float>(packedColor), 0.0f, 0.0f, Quadratic);
	result[3] = glm::vec4(static_cast<float>(Type), Cutoff, OuterCutoff, Intensity);

	return result;
}
