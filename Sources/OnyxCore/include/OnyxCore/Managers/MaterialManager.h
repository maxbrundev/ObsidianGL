#pragma once

#include "OnyxCore/Managers/AResourceManager.h"
#include "OnyxRendering/Resources/Material.h"

namespace OnyxRendering::Resources
{
	class Model;
	class AShader;
	class Texture;
}

namespace OnyxCore::ECS::Components
{
	class CMaterialRenderer;
}

namespace OnyxCore::Managers
{
	class MaterialManager : public AResourceManager<OnyxRendering::Resources::Material>
	{
	public:
		MaterialManager() = default;
		~MaterialManager() override = default;

		OnyxRendering::Resources::Material* CreateMaterial(const std::string& p_id)
		{
			if (auto* existing = GetResource(p_id, false))
				return existing;

			return RegisterResource(p_id, new OnyxRendering::Resources::Material());
		}

		void GenerateModelMaterials(OnyxRendering::Resources::Model& p_model, OnyxCore::ECS::Components::CMaterialRenderer& p_materialRenderer, OnyxRendering::Resources::AShader* p_shader, OnyxRendering::Resources::Texture* p_fallbackNormal = nullptr);

	protected:
		OnyxRendering::Resources::Material* CreateResource(const std::string& p_path) override;
		void DestroyResource(OnyxRendering::Resources::Material* p_resource) override;
		void ReloadResource(OnyxRendering::Resources::Material* p_resource, const std::string& p_path) override;
	};
}
