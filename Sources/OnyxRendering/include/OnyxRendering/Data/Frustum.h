#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include "OnyxRendering/Geometry/BoundingSphere.h"

namespace OnyxMaths
{
	class Transform;
}

namespace OnyxRendering::Data
{
	class Frustum
	{
	public:
		void CalculateFrustum(const glm::mat4& p_viewProjection);

		bool PointInFrustum(float p_x, float p_y, float p_z) const;
		bool SphereInFrustum(float p_x, float p_y, float p_z, float p_radius) const;
		bool CubeInFrustum(float p_x, float p_y, float p_z, float p_size) const;
		bool AABBInFrustum(const glm::vec3& p_min, const glm::vec3& p_max) const;
		bool BoundingSphereInFrustum(const Geometry::BoundingSphere& p_boundingSphere, const OnyxMaths::Transform& p_transform) const;

		const glm::vec4& GetPlane(int p_index) const { return m_planes[p_index]; }

	private:
		glm::vec4 m_planes[6] = {};
	};
}
