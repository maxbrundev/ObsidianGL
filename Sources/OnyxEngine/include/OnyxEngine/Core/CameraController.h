#pragma once

#include "OnyxEngine/Context/Window.h"

#include "OnyxEngine/Entities/Camera.h"

#include "OnyxEngine/Inputs/InputManager.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Core
{
	class ONYXENGINE_API CameraController
	{
	public:
		CameraController(Entities::Camera& p_camera, glm::vec3& p_position, glm::quat& p_rotation);
		~CameraController() = default;

		void Update(float p_deltaTime);

		void SetPosition(const glm::vec3& p_position) const;
		void SetPosition(float p_posX, float p_posY, float p_posZ) const;

		void SetRotation(const glm::quat& p_rotation) const;
		const glm::quat& GetRotation() const;
		void SetSpeed(float p_value);
		float GetSpeed() const;
		const glm::vec3& GetPosition() const;
		bool IsRightMousePressed() const;

	private:
		void HandleInputs(float p_deltaTime);
		void HandleMouse();
		void HandleCameraZoom() const;

	private:
		OnyxEngine::Context::Window& m_window;
		OnyxEngine::Inputs::InputManager& m_inputManager;

		Entities::Camera& m_camera;
		glm::vec3 m_eulerRotation;
		glm::vec3& m_position;
		glm::quat& m_rotation;

		float m_mouseSensitivity = 0.1f;
		float m_moveSpeed = 1.0f;

		bool m_isFirstMouse = true;
		bool m_rightMousePressed = false;
		bool m_middleMousePressed = false;

		glm::vec3 m_targetVelocity;
		glm::vec3 m_currentVelocity;
	};
}
