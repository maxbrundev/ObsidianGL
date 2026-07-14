#include "OnyxRendering/Entities/Camera.h"

#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxMaths/Transform.h"

OnyxRendering::Entities::Camera::Camera(OnyxMaths::Transform& p_transform) :
m_transform(p_transform),
m_viewMatrix(1.0f),
m_projectionMatrix(1.0f),
m_clearColor(0.1f, 0.1f, 0.1f),
m_fov(60.0f),
m_size(5.0f),
m_near(0.1f),
m_far(1000.0f),
m_clearColorBuffer(true),
m_clearDepthBuffer(true),
m_projectionMode(OnyxRendering::Settings::EProjectionMode::PERSPECTIVE)
{
	SetClearColor({ 0.275f, 0.275f, 0.275f });
}

void OnyxRendering::Entities::Camera::ComputeMatrices(uint16_t p_windowWidth, uint16_t p_windowHeight)
{
	ComputeViewMatrix();
	ComputeProjectionMatrix(p_windowWidth, p_windowHeight);
	CacheFrustum();
}

void OnyxRendering::Entities::Camera::SetPosition(const glm::vec3& p_position)
{
	m_transform.SetWorldPosition(p_position);
}

void OnyxRendering::Entities::Camera::SetRotation(const glm::quat& p_rotation)
{
	m_transform.SetWorldRotation(p_rotation);
}

const glm::vec3& OnyxRendering::Entities::Camera::GetPosition() const
{
	return m_transform.GetWorldPosition();
}

const glm::quat& OnyxRendering::Entities::Camera::GetRotation() const
{
	return m_transform.GetWorldRotation();
}

void OnyxRendering::Entities::Camera::SetProjectionMode(OnyxRendering::Settings::EProjectionMode p_projectionMode)
{
	m_projectionMode = p_projectionMode;
}

void OnyxRendering::Entities::Camera::SetSize(float p_value)
{
	m_size = p_value;
}

glm::mat4& OnyxRendering::Entities::Camera::GetViewMatrix()
{
	return m_viewMatrix;
}

glm::mat4& OnyxRendering::Entities::Camera::GetProjectionMatrix()
{
	return m_projectionMatrix;
}

void OnyxRendering::Entities::Camera::SetFov(float p_value)
{
	m_fov = p_value;
}

void OnyxRendering::Entities::Camera::SetNear(float p_value)
{
	m_near = p_value;
}

void OnyxRendering::Entities::Camera::SetFar(float p_value)
{
	m_far = p_value;
}

void OnyxRendering::Entities::Camera::SetClearColorBuffer(bool p_value)
{
	m_clearColorBuffer = p_value;
}

void OnyxRendering::Entities::Camera::SetClearDepthBuffer(bool p_value)
{
	m_clearDepthBuffer = p_value;
}

bool OnyxRendering::Entities::Camera::GetClearColorBuffer() const
{
	return m_clearColorBuffer;
}

bool OnyxRendering::Entities::Camera::GetClearDepthBuffer() const
{
	return m_clearDepthBuffer;
}

void OnyxRendering::Entities::Camera::SetClearColor(const glm::vec3& p_clearColor)
{
	m_clearColor = p_clearColor;
}

OnyxRendering::Settings::EProjectionMode OnyxRendering::Entities::Camera::GetProjectionMode() const
{
	return m_projectionMode;
}

float OnyxRendering::Entities::Camera::GetFov() const
{
	return m_fov;
}

float OnyxRendering::Entities::Camera::GetSize() const
{
	return m_size;
}

float OnyxRendering::Entities::Camera::GetNear() const
{
	return m_near;
}

float OnyxRendering::Entities::Camera::GetFar() const
{
	return m_far;
}

const glm::vec3& OnyxRendering::Entities::Camera::GetClearColor() const
{
	return m_clearColor;
}

void OnyxRendering::Entities::Camera::ComputeViewMatrix()
{
	const glm::vec3& position = m_transform.GetWorldPosition();
	const glm::quat& rotation = m_transform.GetWorldRotation();

	const glm::vec3 up = rotation * glm::vec3(0.0f, 1.0f, 0.0f);
	const glm::vec3 forward = rotation * glm::vec3(0.0f, 0.0f, 1.0f);

	m_viewMatrix = glm::lookAt(position, position + forward, up);
}

void OnyxRendering::Entities::Camera::CacheFrustum()
{
	m_frustum.CalculateFrustum(m_projectionMatrix * m_viewMatrix);
}

void OnyxRendering::Entities::Camera::ComputeProjectionMatrix(uint16_t p_windowWidth, uint16_t p_windowHeight)
{
	const auto ratio = p_windowWidth / static_cast<float>(p_windowHeight);

	switch (m_projectionMode)
	{
	case OnyxRendering::Settings::EProjectionMode::PERSPECTIVE:
		m_projectionMatrix = glm::perspective(glm::radians(m_fov), ratio, m_near, m_far);
		break;
	case OnyxRendering::Settings::EProjectionMode::ORTHOGRAPHIC:
	{
		const auto right = m_size * ratio;
		const auto left = -right;

		const auto top = m_size;
		const auto bottom = -top;
		m_projectionMatrix = glm::ortho(left, right, bottom, top, m_near, m_far);
	}
	break;
	}
}