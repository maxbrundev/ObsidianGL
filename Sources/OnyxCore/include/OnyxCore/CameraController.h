#pragma once

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxWindowing/Context/Window.h"
#include "OnyxWindowing/Inputs/InputManager.h"
#include "OnyxRendering/Entities/Camera.h"

namespace OnyxCore
{
	class CameraController
	{
	public:
		CameraController(OnyxRendering::Entities::Camera& p_camera);
		~CameraController() = default;

		void HandleInputs(float p_deltaTime);

		void SetSpeed(float p_speed);
		float GetSpeed() const;

		void SetPosition(const glm::vec3& p_position);
		void SetPosition(float p_posX, float p_posY, float p_posZ);
		void SetRotation(const glm::quat& p_rotation);

		const glm::vec3& GetPosition() const;
		const glm::quat& GetRotation() const;

		bool IsRightMousePressed() const;

	private:
		void HandleMousePressed();
		void HandleMouseReleased();
		void HandleCameraFPSMouse();
		void HandleCameraFPSKeyboard(float p_deltaTime);
		void HandleCameraZoom();

	private:
		OnyxWindowing::Context::Window& m_window;
		OnyxWindowing::Inputs::InputManager& m_inputManager;

		OnyxRendering::Entities::Camera& m_camera;

		bool m_firstMouse = true;
		bool m_rightMousePressed = false;
		bool m_middleMousePressed = false;

		glm::vec3 m_ypr = glm::vec3(0.0f);
		glm::vec3 m_targetSpeed = glm::vec3(0.0f);
		glm::vec3 m_currentMovementSpeed = glm::vec3(0.0f);

		float m_mouseSensitivity = 0.1f;
		float m_cameraMoveSpeed = 1.0f;
	};
}
