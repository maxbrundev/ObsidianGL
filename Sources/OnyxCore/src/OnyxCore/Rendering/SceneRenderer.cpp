#include "OnyxCore/Rendering/SceneRenderer.h"

#include <glm/glm.hpp>


#include "OnyxRendering/Data/Frustum.h"
#include "OnyxRendering/Entities/Camera.h"
#include "OnyxRendering/Resources/Material.h"
#include "OnyxRendering/Resources/Model.h"
#include "OnyxRendering/Resources/Mesh.h"
#include "OnyxMaths/Transform.h"
#include "OnyxCore/SceneSystem/AScene.h"
#include "OnyxCore/ECS/Entity.h"
#include "OnyxCore/ECS/Components/CModelRenderer.h"
#include "OnyxCore/ECS/Components/CMaterialRenderer.h"
#include "OnyxCore/ECS/Components/CLight.h"
#include "OnyxRendering/Features/LightingRenderFeature.h"

OnyxCore::Rendering::SceneRenderer::SceneRenderer(OnyxRendering::Driver& p_driver, OnyxWindowing::Context::IDisplay& p_display) :
OnyxRendering::Core::Renderer(p_driver),
m_display(p_display)
{
}

void OnyxCore::Rendering::SceneRenderer::DrawScene(SceneSystem::AScene* p_scene)
{

	m_sceneDescriptor.Scene = p_scene;

	if (p_scene)
	{
		m_sceneDrawables = ParseScene(m_sceneDescriptor);
		UploadSceneLights(p_scene);
	}
	else
	{
		m_sceneDrawables.Opaques.clear();
		m_sceneDrawables.Transparents.clear();
	}

	OnyxRendering::Core::Renderer::DrawFrame();
}

void OnyxCore::Rendering::SceneRenderer::UploadSceneLights(SceneSystem::AScene* p_scene)
{
	if (!HasFeature<OnyxRendering::Features::LightingRenderFeature>())
	{
		return;
	}

	std::vector<glm::mat4> lightMatrices;

	for (ECS::Components::CLight* light : p_scene->GetFastAccessComponents().Lights)
	{
		if (light->Owner.IsActive())
		{
			lightMatrices.push_back(light->GetLight().GenerateMatrix());
		}
	}

	GetFeature<OnyxRendering::Features::LightingRenderFeature>().UploadLights(lightMatrices);
}

void OnyxCore::Rendering::SceneRenderer::DisplayCompose() const
{
	m_display.Compose();
}

void OnyxCore::Rendering::SceneRenderer::DisplayPresent() const
{
	m_display.Present();
}

void OnyxCore::Rendering::SceneRenderer::DisplayClear() const
{
	m_display.Clear();
}

OnyxCore::Rendering::SceneRenderer::SceneDrawables OnyxCore::Rendering::SceneRenderer::ParseScene(const SceneDescriptor& p_descriptor)
{

	SceneDrawables drawables;

	if (!p_descriptor.Scene)
	{
		return drawables;
	}

	for (ECS::Components::CModelRenderer* modelRenderer : p_descriptor.Scene->GetFastAccessComponents().ModelRenderers)
	{
		ECS::Entity& entity = modelRenderer->Owner;

		if (!entity.IsActive())
		{
			continue;
		}

		OnyxRendering::Resources::Model* model = modelRenderer->GetModel();

		if (!model)
		{
			continue;
		}

		ECS::Components::CMaterialRenderer* materialRenderer = entity.GetComponent<ECS::Components::CMaterialRenderer>();

		if (!materialRenderer)
		{
			continue;
		}

		const bool frustumCull = modelRenderer->GetFrustumBehaviour() == ECS::Components::CModelRenderer::EFrustumBehaviour::MESH_BOUNDS;

		for (OnyxRendering::Resources::Mesh* mesh : model->GetMeshes())
		{
			OnyxRendering::Resources::Material* material = p_descriptor.OverrideMaterial ? p_descriptor.OverrideMaterial : materialRenderer->GetMaterialAtIndex(static_cast<uint8_t>(mesh->GetMaterialIndex()));

			if (!material)
			{
				material = p_descriptor.FallbackMaterial;
			}

			if (!material)
			{
				continue;
			}

			CollectDrawable(drawables, mesh, material, entity.Transform.GetTransform(), frustumCull);
		}
	}

	return drawables;
}

void OnyxCore::Rendering::SceneRenderer::CollectDrawable(SceneDrawables& p_drawables, OnyxRendering::Resources::IMesh* p_mesh, OnyxRendering::Resources::Material* p_material, OnyxMaths::Transform& p_transform, bool p_frustumCull) const
{
	if (p_frustumCull && m_frameDescriptor.Camera)
	{
		const OnyxRendering::Data::Frustum& frustum = m_frameDescriptor.Camera->GetFrustum();
		const OnyxRendering::Geometry::BoundingSphere& boundingSphere = p_mesh->GetBoundingSphere();

		if (boundingSphere.Radius > 0.0f && !frustum.BoundingSphereInFrustum(boundingSphere, p_transform))
		{
			return;
		}
	}

	const glm::mat4 worldMatrix = p_transform.GetWorldMatrix();
	const float distanceToCamera = glm::distance(glm::vec3(worldMatrix[3]), m_frameDescriptor.CameraPosition);

	OnyxRendering::Entities::Drawable drawable;
	drawable.Mesh = p_mesh;
	drawable.Material = p_material;
	drawable.EngineDescriptor.ModelMatrix = worldMatrix;

	const int drawOrder = p_material->GetDrawOrder();

	if (p_material->IsBlendable())
	{
		p_drawables.Transparents.emplace(TransparentDrawOrder{ drawOrder, distanceToCamera }, drawable);
	}
	else
	{
		const uintptr_t materialKey = reinterpret_cast<uintptr_t>(p_material);
		p_drawables.Opaques.emplace(OpaqueDrawOrder{ drawOrder, materialKey, distanceToCamera }, drawable);
	}
}
