#include "OnyxCore/SceneSystem/AScene.h"

#include "OnyxCore/ECS/Entity.h"
#include "OnyxCore/ECS/Components/AComponent.h"
#include "OnyxCore/ECS/Components/CModelRenderer.h"
#include "OnyxCore/ECS/Components/CCamera.h"
#include "OnyxCore/ECS/Components/CLight.h"

OnyxCore::SceneSystem::AScene::AScene(const std::string& p_name) :
Name(p_name)
{
	ECS::Entity& camera = CreateEntity("Camera");
	ECS::Components::CCamera& cameraComponent = camera.AddComponent<ECS::Components::CCamera>();
	m_cameraController = std::make_unique<OnyxCore::CameraController>(cameraComponent.GetCamera());

	ECS::Entity& light = CreateEntity("DirectionalLight");
	light.AddComponent<ECS::Components::CLight>().SetIntensity(3.0f);
	light.Transform.SetWorldRotation(glm::quat(glm::vec3(glm::radians(90.0f), glm::radians(90.0f), 0.0f)));
}

OnyxCore::SceneSystem::AScene::~AScene() = default;

void OnyxCore::SceneSystem::AScene::Update(float p_deltaTime)
{
	static float angle = 0.0f;
	angle += glm::radians(45.0f) * p_deltaTime; // 45° per second

	std::vector<ECS::Components::CLight*>& lights = m_fastAccessComponents.Lights;

	for (auto* light : lights)
	{
		auto* component = static_cast<ECS::Components::AComponent*>(light);

		component->Owner.Transform.SetWorldRotation(
			glm::quat(glm::vec3(
				angle,
				angle,
				0.0f
			)));
	}

	for (std::unique_ptr<ECS::Entity>& entity : m_entities)
	{
		entity->OnUpdate(p_deltaTime);
	}

	OnUpdate(p_deltaTime);
}

OnyxCore::ECS::Components::CCamera* OnyxCore::SceneSystem::AScene::FindMainCamera() const
{
	for (ECS::Components::CCamera* camera : m_fastAccessComponents.Cameras)
	{
		if (camera->Owner.IsActive())
		{
			return camera;
		}
	}

	return nullptr;
}

OnyxCore::ECS::Entity& OnyxCore::SceneSystem::AScene::CreateEntity(const std::string& p_name)
{
	auto entity = std::make_unique<ECS::Entity>(m_nextEntityID++, p_name);
	ECS::Entity& reference = *entity;

	reference.ComponentAddedEvent += [this](ECS::Components::AComponent& p_component) { OnComponentAdded(p_component); };
	reference.ComponentRemovedEvent += [this](ECS::Components::AComponent& p_component) { OnComponentRemoved(p_component); };

	m_entities.push_back(std::move(entity));

	return reference;
}

void OnyxCore::SceneSystem::AScene::OnComponentAdded(ECS::Components::AComponent& p_component)
{
	ECS::Entity& entity = p_component.Owner;

	if (entity.GetComponent<ECS::Components::CModelRenderer>() == &p_component)
	{
		m_fastAccessComponents.ModelRenderers.push_back(static_cast<ECS::Components::CModelRenderer*>(&p_component));
	}

	if (entity.GetComponent<ECS::Components::CCamera>() == &p_component)
	{
		m_fastAccessComponents.Cameras.push_back(static_cast<ECS::Components::CCamera*>(&p_component));
	}

	if (entity.GetComponent<ECS::Components::CLight>() == &p_component)
	{
		m_fastAccessComponents.Lights.push_back(static_cast<ECS::Components::CLight*>(&p_component));
	}
}

void OnyxCore::SceneSystem::AScene::OnComponentRemoved(ECS::Components::AComponent& p_component)
{
	std::vector<ECS::Components::CModelRenderer*>& modelRenderers = m_fastAccessComponents.ModelRenderers;

	for (auto it = modelRenderers.begin(); it != modelRenderers.end(); ++it)
	{
		if (static_cast<ECS::Components::AComponent*>(*it) == &p_component)
		{
			modelRenderers.erase(it);

			break;
		}
	}

	std::vector<ECS::Components::CCamera*>& cameras = m_fastAccessComponents.Cameras;

	for (auto it = cameras.begin(); it != cameras.end(); ++it)
	{
		if (static_cast<ECS::Components::AComponent*>(*it) == &p_component)
		{
			cameras.erase(it);

			break;
		}
	}

	std::vector<ECS::Components::CLight*>& lights = m_fastAccessComponents.Lights;

	for (auto it = lights.begin(); it != lights.end(); ++it)
	{
		if (static_cast<ECS::Components::AComponent*>(*it) == &p_component)
		{
			lights.erase(it);

			break;
		}
	}
}
