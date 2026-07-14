#include "OnyxRendering/Data/Frustum.h"

#include <algorithm>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxMaths/Transform.h"
#include "OnyxRendering/Data/EFrustumSide.h"

void OnyxRendering::Data::Frustum::CalculateFrustum(const glm::mat4& p_viewProjection)
{
	const glm::vec4 r0 = glm::vec4(p_viewProjection[0][0], p_viewProjection[1][0], p_viewProjection[2][0], p_viewProjection[3][0]);
	const glm::vec4 r1 = glm::vec4(p_viewProjection[0][1], p_viewProjection[1][1], p_viewProjection[2][1], p_viewProjection[3][1]);
	const glm::vec4 r2 = glm::vec4(p_viewProjection[0][2], p_viewProjection[1][2], p_viewProjection[2][2], p_viewProjection[3][2]);
	const glm::vec4 r3 = glm::vec4(p_viewProjection[0][3], p_viewProjection[1][3], p_viewProjection[2][3], p_viewProjection[3][3]);

	m_planes[static_cast<uint8_t>(EFrustumSide::RIGHT)] = r3 - r0;
	m_planes[static_cast<uint8_t>(EFrustumSide::LEFT)] = r3 + r0;
	m_planes[static_cast<uint8_t>(EFrustumSide::BOTTOM)] = r3 + r1;
	m_planes[static_cast<uint8_t>(EFrustumSide::TOP)] = r3 - r1;
	m_planes[static_cast<uint8_t>(EFrustumSide::BACK)] = r3 - r2;
	m_planes[static_cast<uint8_t>(EFrustumSide::FRONT)] = r3 + r2;

	for (auto& plane : m_planes)
	{
		const float length = glm::length(glm::vec3(plane));

		if (length > 0.0001f)
		{
			plane /= length;
		}
	}
}

bool OnyxRendering::Data::Frustum::PointInFrustum(float p_x, float p_y, float p_z) const
{
	for (const auto& plane : m_planes)
	{
		if (plane.x * p_x + plane.y * p_y + plane.z * p_z + plane.w <= 0.0f)
			return false;
	}

	return true;
}

bool OnyxRendering::Data::Frustum::SphereInFrustum(float p_x, float p_y, float p_z, float p_radius) const
{
	for (const auto& plane : m_planes)
	{
		if (plane.x * p_x + plane.y * p_y + plane.z * p_z + plane.w <= -p_radius)
			return false;
	}

	return true;
}

bool OnyxRendering::Data::Frustum::CubeInFrustum(float p_x, float p_y, float p_z, float p_size) const
{
	const glm::vec3 min(p_x - p_size, p_y - p_size, p_z - p_size);
	const glm::vec3 max(p_x + p_size, p_y + p_size, p_z + p_size);

	return AABBInFrustum(min, max);
}

bool OnyxRendering::Data::Frustum::AABBInFrustum(const glm::vec3& p_min, const glm::vec3& p_max) const
{
	for (const auto& plane : m_planes)
	{
		const float px = plane.x >= 0.0f ? p_max.x : p_min.x;
		const float py = plane.y >= 0.0f ? p_max.y : p_min.y;
		const float pz = plane.z >= 0.0f ? p_max.z : p_min.z;

		if (plane.x * px + plane.y * py + plane.z * pz + plane.w < 0.0f)
		{
			return false;
		}
	}

	return true;
}

bool OnyxRendering::Data::Frustum::BoundingSphereInFrustum(const Geometry::BoundingSphere& p_boundingSphere, const OnyxMaths::Transform& p_transform) const
{
	const glm::vec3& position = p_transform.GetWorldPosition();
	const glm::quat& rotation = p_transform.GetWorldRotation();
	const glm::vec3& scale = p_transform.GetWorldScale();

	const float maxScale = std::max(std::max(std::max(scale.x, scale.y), scale.z), 0.0f);
	const float scaledRadius = p_boundingSphere.Radius * maxScale;
	const glm::vec3 sphereOffset = (rotation * p_boundingSphere.Position) * maxScale;
	const glm::vec3 worldCenter = position + sphereOffset;

	return SphereInFrustum(worldCenter.x, worldCenter.y, worldCenter.z, scaledRadius);
}
