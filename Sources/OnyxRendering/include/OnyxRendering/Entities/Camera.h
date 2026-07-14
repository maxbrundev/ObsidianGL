#pragma once

#include <cstdint>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxRendering/Data/Frustum.h"
#include "OnyxRendering/Settings/EProjectionMode.h"

namespace OnyxMaths
{
	class Transform;
}

namespace OnyxRendering::Entities
{
	class Camera
	{
	public:
		Camera(OnyxMaths::Transform& p_transform);
		~Camera() = default;

		void ComputeMatrices(uint16_t p_windowWidth, uint16_t p_windowHeight);

		void SetPosition(const glm::vec3& p_position);
		void SetRotation(const glm::quat& p_rotation);

		const glm::vec3& GetPosition() const;
		const glm::quat& GetRotation() const;

		OnyxMaths::Transform& GetTransform() { return m_transform; }

		void SetProjectionMode(OnyxRendering::Settings::EProjectionMode p_projectionMode);

		void SetSize(float p_value);
		void SetFov(float p_value);
		void SetNear(float p_value);
		void SetFar(float p_value);

		void SetClearColorBuffer(bool p_value);
		void SetClearDepthBuffer(bool p_value);

		void SetClearColor(const glm::vec3& p_clearColor);

		OnyxRendering::Settings::EProjectionMode GetProjectionMode() const;

		bool GetClearColorBuffer() const;
		bool GetClearDepthBuffer() const;

		float GetFov() const;
		float GetSize() const;
		float GetNear() const;
		float GetFar() const;

		const glm::vec3& GetClearColor() const;

		glm::mat4& GetViewMatrix();
		glm::mat4& GetProjectionMatrix();

		const Data::Frustum& GetFrustum() const { return m_frustum; }

	private:
		void ComputeViewMatrix();
		void ComputeProjectionMatrix(uint16_t p_windowWidth, uint16_t p_windowHeight);
		void CacheFrustum();

	private:
		OnyxMaths::Transform& m_transform;

		glm::mat4 m_viewMatrix;
		glm::mat4 m_projectionMatrix;

		Data::Frustum m_frustum;

		glm::vec3 m_clearColor;

		float m_fov;
		float m_size;
		float m_near;
		float m_far;

		bool m_clearColorBuffer;
		bool m_clearDepthBuffer;

		OnyxRendering::Settings::EProjectionMode m_projectionMode;
	};
}
