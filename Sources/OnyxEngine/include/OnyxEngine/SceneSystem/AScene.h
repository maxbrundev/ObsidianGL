#pragma once

#include <string>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxEngine/Core/CameraController.h"
#include "OnyxEngine/Entities/Camera.h"
#include "OnyxEngine/Maths/Transform.h"
#include "OnyxEngine/Resources/Material.h"
#include "OnyxEngine/Resources/Mesh.h"

namespace OnyxEngine::SceneSystem
{
	struct SceneNode
	{
		Resources::IMesh* Mesh = nullptr;
		Resources::Material* Material = nullptr;
		Maths::Transform Transform;
	};

	class AScene
	{
	public:
		AScene(const std::string& p_name);
		virtual ~AScene();

		virtual void Load() = 0;
		virtual void Unload() = 0;
		virtual void Update(float p_deltaTime) = 0;

		Entities::Camera* GetCamera() { return &m_camera; }
		const glm::vec3& GetCameraPosition() const { return m_cameraPosition; }
		const glm::quat& GetCameraRotation() const { return m_cameraRotation; }
		std::vector<SceneNode>& GetNodes() { return m_nodes; }

	public:
		const std::string Name;

	protected:
		std::vector<SceneNode> m_nodes;

		Entities::Camera m_camera;
		Core::CameraController m_cameraController;
		glm::vec3 m_cameraPosition;
		glm::quat m_cameraRotation;
	};
}
