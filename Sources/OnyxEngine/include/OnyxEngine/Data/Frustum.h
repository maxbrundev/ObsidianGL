#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Data
{
	class ONYXENGINE_API Frustum
	{
	public:
		void CalculateFrustum(const glm::mat4& p_viewProjection);

		bool PointInFrustum(float p_x, float p_y, float p_z) const;
		bool SphereInFrustum(float p_x, float p_y, float p_z, float p_radius) const;
		bool CubeInFrustum(float p_x, float p_y, float p_z, float p_size) const;
		bool AABBInFrustum(const glm::vec3& p_min, const glm::vec3& p_max) const;

		const glm::vec4& GetPlane(int p_index) const { return m_planes[p_index]; }

	private:
		glm::vec4 m_planes[6] = {};
	};
}
