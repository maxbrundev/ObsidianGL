#include "OnyxCore/CameraController.h"

#include <algorithm>
#include <cmath>

#include "OnyxCore/Global/ServiceLocator.h"

#define GLM_ENABLE_EXPERIMENTAL
#include <glm/gtx/compatibility.hpp>

OnyxCore::CameraController::CameraController(OnyxRendering::Entities::Camera& p_camera) :
	m_window(OnyxCore::Global::ServiceLocator::Get<OnyxWindowing::Context::Window>()),
	m_inputManager(OnyxCore::Global::ServiceLocator::Get<OnyxWindowing::Inputs::InputManager>()),
	m_camera(p_camera)
{
}

void OnyxCore::CameraController::HandleInputs(float p_deltaTime)
{
	HandleMouseReleased();
	HandleMousePressed();
	HandleCameraFPSMouse();
	HandleCameraZoom();
	HandleCameraFPSKeyboard(p_deltaTime);
}

glm::vec3 RemoveRoll(const glm::vec3& p_ypr)
{
	glm::vec3 result = p_ypr;

	if (result.z >= 179.0f || result.z <= -179.0f)
	{
		result.x += result.z;
		result.y = 180.0f - result.y;
		result.z = 0.0f;
	}

	if (result.x > 180.0f)
	{
		result.x -= 360.0f;
	}

	if (result.x < -180.0f)
	{
		result.x += 360.0f;
	}

	return result;
}

void OnyxCore::CameraController::HandleMousePressed()
{
	if (m_inputManager.IsMouseButtonPressed(OnyxWindowing::Inputs::EMouseButton::MOUSE_BUTTON_RIGHT))
	{
		m_rightMousePressed = true;
		m_inputManager.LockMouse();
		m_window.SetCursorMode(OnyxWindowing::Context::Settings::ECursorMode::HIDE);
	}

	if (m_inputManager.IsMouseButtonPressed(OnyxWindowing::Inputs::EMouseButton::MOUSE_BUTTON_MIDDLE))
	{
		m_middleMousePressed = true;
		m_inputManager.LockMouse();
		m_window.SetCursorMode(OnyxWindowing::Context::Settings::ECursorMode::HIDE);
	}
}

void OnyxCore::CameraController::HandleMouseReleased()
{
	if (m_rightMousePressed && m_inputManager.IsMouseButtonReleased(OnyxWindowing::Inputs::EMouseButton::MOUSE_BUTTON_RIGHT))
	{
		m_rightMousePressed = false;
		m_firstMouse = true;
		m_window.SetCursorMode(OnyxWindowing::Context::Settings::ECursorMode::SHOW);
		m_inputManager.UnlockMouse();
	}

	if (m_middleMousePressed && m_inputManager.IsMouseButtonReleased(OnyxWindowing::Inputs::EMouseButton::MOUSE_BUTTON_MIDDLE))
	{
		m_middleMousePressed = false;
		m_firstMouse = true;
		m_window.SetCursorMode(OnyxWindowing::Context::Settings::ECursorMode::SHOW);
		m_inputManager.UnlockMouse();
	}
}

void OnyxCore::CameraController::HandleCameraFPSMouse()
{
	if (!m_rightMousePressed && !m_middleMousePressed)
	{
		return;
	}

	const auto [xPos, yPos] = m_inputManager.GetMouseRelativeMovement();

	if (m_firstMouse)
	{
		m_ypr = glm::degrees(glm::eulerAngles(m_camera.GetRotation()));
		m_ypr = RemoveRoll(m_ypr);
		m_firstMouse = false;
	}

	const glm::vec2 mouseOffset
	{
		static_cast<float>(xPos),
		static_cast<float>(yPos)
	};

	if (m_rightMousePressed)
	{
		const glm::vec2 mouseDelta = mouseOffset * m_mouseSensitivity;

		m_ypr.y -= mouseDelta.x;
		m_ypr.x += mouseDelta.y;
		m_ypr.x = std::max(std::min(m_ypr.x, 90.0f), -90.0f);

		m_camera.SetRotation(glm::qua(glm::radians(m_ypr)));
	}

	if (m_middleMousePressed)
	{
		const glm::vec2 mouseDelta = mouseOffset * 0.01f;

		const glm::quat rotation = m_camera.GetRotation();
		const glm::vec3 right = rotation * glm::vec3(1.0f, 0.0f, 0.0f);
		const glm::vec3 up = rotation * glm::vec3(0.0f, 1.0f, 0.0f);

		const glm::vec3 delta = right * mouseDelta.x + up * mouseDelta.y;

		m_camera.SetPosition(m_camera.GetPosition() + delta * m_cameraMoveSpeed);
	}
}

void OnyxCore::CameraController::HandleCameraZoom()
{
	const glm::quat rotation = m_camera.GetRotation();

	m_camera.SetPosition(m_camera.GetPosition() + rotation * glm::vec3(0.0f, 0.0f, 1.0f) * static_cast<float>(m_inputManager.GetMouseWheel()));
}

void OnyxCore::CameraController::HandleCameraFPSKeyboard(float p_deltaTime)
{
	m_targetSpeed = glm::vec3(0.0f, 0.0f, 0.0f);

	if (m_rightMousePressed)
	{
		const bool run = m_inputManager.GetKeyState(OnyxWindowing::Inputs::EKey::KEY_LSHIFT) == OnyxWindowing::Inputs::EKeyState::KEY_DOWN;
		const float speed = m_cameraMoveSpeed * (run ? 2.0f : 1.0f);
		const glm::quat rotation = m_camera.GetRotation();

		if (m_inputManager.GetKeyState(OnyxWindowing::Inputs::EKey::KEY_W) == OnyxWindowing::Inputs::EKeyState::KEY_DOWN)
		{
			m_targetSpeed += rotation * glm::vec3(0.0f, 0.0f, 1.0f) * speed;
		}

		if (m_inputManager.GetKeyState(OnyxWindowing::Inputs::EKey::KEY_A) == OnyxWindowing::Inputs::EKeyState::KEY_DOWN)
		{
			m_targetSpeed += rotation * glm::vec3(1.0f, 0.0f, 0.0f) * speed;
		}

		if (m_inputManager.GetKeyState(OnyxWindowing::Inputs::EKey::KEY_S) == OnyxWindowing::Inputs::EKeyState::KEY_DOWN)
		{
			m_targetSpeed += rotation * glm::vec3(0.0f, 0.0f, 1.0f) * -speed;
		}

		if (m_inputManager.GetKeyState(OnyxWindowing::Inputs::EKey::KEY_D) == OnyxWindowing::Inputs::EKeyState::KEY_DOWN)
		{
			m_targetSpeed += rotation * glm::vec3(1.0f, 0.0f, 0.0f) * -speed;
		}

		if (m_inputManager.GetKeyState(OnyxWindowing::Inputs::EKey::KEY_E) == OnyxWindowing::Inputs::EKeyState::KEY_DOWN)
		{
			m_targetSpeed += glm::vec3(0.0f, speed, 0.0f);
		}

		if (m_inputManager.GetKeyState(OnyxWindowing::Inputs::EKey::KEY_Q) == OnyxWindowing::Inputs::EKeyState::KEY_DOWN)
		{
			m_targetSpeed += glm::vec3(0.0f, -speed, 0.0f);
		}
	}

	const float smoothing = 1.0f - std::exp(-10.0f * p_deltaTime);
	m_currentMovementSpeed = glm::lerp(m_currentMovementSpeed, m_targetSpeed, smoothing);

	m_camera.SetPosition(m_camera.GetPosition() + m_currentMovementSpeed * p_deltaTime);
}

void OnyxCore::CameraController::SetSpeed(float p_speed)
{
	m_cameraMoveSpeed = p_speed;
}

float OnyxCore::CameraController::GetSpeed() const
{
	return m_cameraMoveSpeed;
}

void OnyxCore::CameraController::SetPosition(const glm::vec3& p_position)
{
	m_camera.SetPosition(p_position);
}

void OnyxCore::CameraController::SetPosition(float p_posX, float p_posY, float p_posZ)
{
	m_camera.SetPosition(glm::vec3(p_posX, p_posY, p_posZ));
}

void OnyxCore::CameraController::SetRotation(const glm::quat& p_rotation)
{
	m_camera.SetRotation(p_rotation);
}

const glm::vec3& OnyxCore::CameraController::GetPosition() const
{
	return m_camera.GetPosition();
}

const glm::quat& OnyxCore::CameraController::GetRotation() const
{
	return m_camera.GetRotation();
}

bool OnyxCore::CameraController::IsRightMousePressed() const
{
	return m_rightMousePressed;
}
