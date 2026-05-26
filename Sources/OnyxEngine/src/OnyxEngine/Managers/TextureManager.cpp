#include "OnyxEngine/Managers/TextureManager.h"

#include "OnyxEngine/Rendering/Settings/ETextureFilteringMode.h"
#include "OnyxEngine/Rendering/Settings/EWrapMode.h"
#include "OnyxEngine/Resources/Loaders/TextureLoader.h"

OnyxEngine::Resources::Texture* OnyxEngine::Managers::TextureManager::CreateResource(const std::string& p_path)
{
	return Resources::Loaders::TextureLoader::Create(
		p_path,
		Rendering::Settings::ETextureFilteringMode::LINEAR,
		Rendering::Settings::ETextureFilteringMode::LINEAR,
		Rendering::Settings::EWrapMode::REPEAT,
		Rendering::Settings::EWrapMode::REPEAT,
		false);
}

void OnyxEngine::Managers::TextureManager::DestroyResource(Resources::Texture* p_resource)
{
	Resources::Loaders::TextureLoader::Destroy(p_resource);
}

void OnyxEngine::Managers::TextureManager::ReloadResource(Resources::Texture* p_resource, const std::string& p_path)
{
	if (!p_resource) return;

	Resources::Loaders::TextureLoader::Reload(
		*p_resource,
		p_path,
		Rendering::Settings::ETextureFilteringMode::LINEAR,
		Rendering::Settings::ETextureFilteringMode::LINEAR,
		Rendering::Settings::EWrapMode::REPEAT,
		Rendering::Settings::EWrapMode::REPEAT,
		false);
}
