#pragma once

#include <memory>
#include <string>
#include <vector>

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>

#include "OnyxCore/CameraController.h"
#include "OnyxCore/ECS/Entity.h"
#include "OnyxCore/ECS/Components/CCamera.h"
#include "OnyxRendering/Entities/Camera.h"
#include "OnyxMaths/Transform.h"
#include "OnyxRendering/Resources/Material.h"
#include "OnyxRendering/Resources/Mesh.h"

namespace OnyxCore::ECS::Components
{
	class CModelRenderer;
	class CLight;
}

namespace OnyxCore::SceneSystem
{
	struct FastAccessComponents
	{
		std::vector<ECS::Components::CModelRenderer*> ModelRenderers;
		std::vector<ECS::Components::CCamera*> Cameras;
		std::vector<ECS::Components::CLight*> Lights;
	};

	class AScene
	{
	public:
		AScene(const std::string& p_name);
		virtual ~AScene();

		virtual void Load() = 0;
		virtual void Unload() = 0;
		virtual void OnUpdate(float p_deltaTime) = 0;

		void Update(float p_deltaTime);

		ECS::Components::CCamera* FindMainCamera() const;

		OnyxRendering::Entities::Camera* GetCamera()
		{
			ECS::Components::CCamera* camera = FindMainCamera();
			return camera ? &camera->GetCamera() : nullptr;
		}

		glm::vec3 GetCameraPosition() const
		{
			ECS::Components::CCamera* camera = FindMainCamera();
			return camera ? camera->GetCamera().GetPosition() : glm::vec3(0.0f);
		}

		glm::quat GetCameraRotation() const
		{
			ECS::Components::CCamera* camera = FindMainCamera();
			return camera ? camera->GetCamera().GetRotation() : glm::quat(1.0f, 0.0f, 0.0f, 0.0f);
		}

		ECS::Entity& CreateEntity(const std::string& p_name);

		std::vector<std::unique_ptr<ECS::Entity>>& GetEntities() { return m_entities; }
		const FastAccessComponents& GetFastAccessComponents() const { return m_fastAccessComponents; }

	public:
		const std::string Name;

	private:
		void OnComponentAdded(ECS::Components::AComponent& p_component);
		void OnComponentRemoved(ECS::Components::AComponent& p_component);

	protected:
		std::vector<std::unique_ptr<ECS::Entity>> m_entities;
		int64_t m_nextEntityID = 1;
		FastAccessComponents m_fastAccessComponents;

		std::unique_ptr<OnyxCore::CameraController> m_cameraController;
	};
}
