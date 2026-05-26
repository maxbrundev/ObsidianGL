#include "OnyxEngine/Rendering/SceneRenderer.h"

#include <glm/glm.hpp>

#include "OnyxEngine/Resources/Material.h"
#include "OnyxEngine/SceneSystem/AScene.h"

OnyxEngine::Rendering::SceneRenderer::SceneRenderer(Driver& p_driver, Context::IDisplay& p_display) :
Renderer(p_driver, p_display)
{
}

void OnyxEngine::Rendering::SceneRenderer::DrawFrame(SceneSystem::AScene* p_scene)
{
	m_sceneDescriptor.Scene = p_scene;

	if (p_scene)
	{
		m_sceneDrawables = ParseScene(m_sceneDescriptor);
	}
	else
	{
		m_sceneDrawables.Opaques.clear();
		m_sceneDrawables.Transparents.clear();
	}

	Renderer::DrawFrame(p_scene);
}

OnyxEngine::Rendering::SceneRenderer::SceneDrawables OnyxEngine::Rendering::SceneRenderer::ParseScene(const SceneDescriptor& p_descriptor)
{
	SceneDrawables drawables;

	if (!p_descriptor.Scene)
	{
		return drawables;
	}

	const glm::vec3 cameraPosition = m_frameDescriptor.CameraPosition;

	for (auto& node : p_descriptor.Scene->GetNodes())
	{
		Resources::Material* material = p_descriptor.OverrideMaterial ? p_descriptor.OverrideMaterial : node.Material;

		if (!material)
		{
			material = p_descriptor.FallbackMaterial;
		}

		if (!node.Mesh || !material)
		{
			continue;
		}

		const glm::mat4 worldMatrix = node.Transform.GetWorldMatrix();
		const float distanceToCamera = glm::distance(glm::vec3(worldMatrix[3]), cameraPosition);

		Entities::Drawable drawable;
		drawable.Mesh = node.Mesh;
		drawable.Material = material;
		drawable.EngineDescriptor.ModelMatrix = worldMatrix;

		if (material->IsBlendable())
		{
			drawables.Transparents.emplace(distanceToCamera, drawable);
		}
		else
		{
			drawables.Opaques.emplace(distanceToCamera, drawable);
		}
	}

	return drawables;
}
