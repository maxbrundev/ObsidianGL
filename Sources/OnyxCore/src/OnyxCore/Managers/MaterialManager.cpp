#include "OnyxCore/Managers/MaterialManager.h"

#include "OnyxCore/Global/ServiceLocator.h"
#include "OnyxCore/Managers/TextureManager.h"
#include "OnyxCore/ECS/Components/CMaterialRenderer.h"

#include "OnyxRendering/Resources/Model.h"
#include "OnyxRendering/Resources/Parsers/MaterialData.h"
#include "OnyxRendering/Settings/ETextureFilteringMode.h"
#include "OnyxRendering/Settings/EWrapMode.h"

void OnyxCore::Managers::MaterialManager::GenerateModelMaterials(OnyxRendering::Resources::Model& p_model, OnyxCore::ECS::Components::CMaterialRenderer& p_materialRenderer, OnyxRendering::Resources::AShader* p_shader, OnyxRendering::Resources::Texture* p_fallbackNormal)
{
	OnyxCore::Managers::TextureManager& textureManager = OnyxCore::Global::ServiceLocator::Get<OnyxCore::Managers::TextureManager>();

	auto loadTexture = [&textureManager](const std::string& p_path)
	{
		return textureManager.LoadTexture(
			p_path,
			OnyxRendering::Settings::ETextureFilteringMode::LINEAR_MIPMAP_LINEAR,
			OnyxRendering::Settings::ETextureFilteringMode::LINEAR,
			OnyxRendering::Settings::EWrapMode::REPEAT,
			OnyxRendering::Settings::EWrapMode::REPEAT,
			true,
			true
		);
	};

	uint8_t materialIndex = 0;

	for (const OnyxRendering::Resources::Parsers::MaterialData& materialData : p_model.GetMaterialData())
	{
		OnyxRendering::Resources::Material* material = CreateMaterial(p_model.GetPath() + "/" + materialData.Name);
		material->SetShader(p_shader);

		material->SetUniform("uAlbedo", materialData.DiffuseColor);
		material->SetUniform("uDiffuseColor", materialData.DiffuseColor);

		if (!materialData.DiffuseTexturePath.empty())
		{
			if (OnyxRendering::Resources::Texture* texture = loadTexture(materialData.DiffuseTexturePath))
			{
				material->SetUniform("uDiffuse", texture);
			}
		}

		if (!materialData.MetallicRoughnessTexturePath.empty())
		{
			if (OnyxRendering::Resources::Texture* texture = loadTexture(materialData.MetallicRoughnessTexturePath))
			{
				material->SetUniform("uMetallicRoughness", texture);
			}
		}

		if (!materialData.EmissiveTexturePath.empty())
		{
			if (OnyxRendering::Resources::Texture* texture = loadTexture(materialData.EmissiveTexturePath))
			{
				material->SetUniform("uEmissive", texture);
			}
		}

		if (!materialData.AOTexturePath.empty())
		{
			if (OnyxRendering::Resources::Texture* texture = loadTexture(materialData.AOTexturePath))
			{
				material->SetUniform("uAmbientOcclusion", texture);
			}
		}

		if (!materialData.MaskTexturePath.empty())
		{
			if (OnyxRendering::Resources::Texture* texture = loadTexture(materialData.MaskTexturePath))
			{
				material->SetUniform("uMask", texture);
			}

			material->SetUniform("uAlphaClippingThreshold", 0.5f);
		}

		OnyxRendering::Resources::Texture* normalTexture = p_fallbackNormal;
		const std::string normalPath = materialData.NormalTexturePath.empty() ? materialData.DisplacementTexturePath : materialData.NormalTexturePath;

		if (!normalPath.empty())
		{
			if (OnyxRendering::Resources::Texture* texture = loadTexture(normalPath))
			{
				normalTexture = texture;
			}
		}

		if (normalTexture)
		{
			material->SetUniform("uNormal", normalTexture);
		}

		p_materialRenderer.SetMaterialAtIndex(materialIndex, *material);
		++materialIndex;
	}
}

OnyxRendering::Resources::Material* OnyxCore::Managers::MaterialManager::CreateResource(const std::string& p_path)
{
	return nullptr;
}

void OnyxCore::Managers::MaterialManager::DestroyResource(OnyxRendering::Resources::Material* p_resource)
{
	delete p_resource;
}

void OnyxCore::Managers::MaterialManager::ReloadResource(OnyxRendering::Resources::Material* p_resource, const std::string& p_path)
{
}
