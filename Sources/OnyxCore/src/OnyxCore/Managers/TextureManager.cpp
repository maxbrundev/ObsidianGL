#include "OnyxCore/Managers/TextureManager.h"

#include "OnyxRendering/Settings/ETextureFilteringMode.h"
#include "OnyxRendering/Settings/EWrapMode.h"
#include "OnyxRendering/Resources/Loaders/TextureLoader.h"

OnyxRendering::Resources::Texture* OnyxCore::Managers::TextureManager::LoadTexture(
	const std::string& p_path,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
	bool p_flipVertically,
	bool p_generateMipmap)
{
	if (OnyxRendering::Resources::Texture* existing = GetResource(p_path, false))
	{
		return existing;
	}

	OnyxRendering::Resources::Texture* texture = OnyxRendering::Resources::Loaders::TextureLoader::Create(
		GetRealPath(p_path), p_minFilter, p_magFilter, p_wrapS, p_wrapT, p_flipVertically, p_generateMipmap);

	if (!texture)
	{
		return nullptr;
	}

	return RegisterResource(p_path, texture);
}

OnyxRendering::Resources::Texture* OnyxCore::Managers::TextureManager::LoadCubemap(
	const std::array<std::string, 6>& p_facePaths,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap)
{
	if (OnyxRendering::Resources::Texture* existing = GetResource(p_facePaths[0], false))
	{
		return existing;
	}

	std::array<std::string, 6> realFaces;

	for (size_t face = 0; face < 6; ++face)
	{
		realFaces[face] = GetRealPath(p_facePaths[face]);
	}

	OnyxRendering::Resources::Texture* texture = OnyxRendering::Resources::Loaders::TextureLoader::CreateCubemap(
		realFaces, p_minFilter, p_magFilter, p_wrapS, p_wrapT, p_generateMipmap);

	if (!texture)
	{
		return nullptr;
	}

	return RegisterResource(p_facePaths[0], texture);
}

OnyxRendering::Resources::Texture* OnyxCore::Managers::TextureManager::CreateResource(const std::string& p_path)
{
	return OnyxRendering::Resources::Loaders::TextureLoader::Create(
		p_path,
		OnyxRendering::Settings::ETextureFilteringMode::LINEAR,
		OnyxRendering::Settings::ETextureFilteringMode::LINEAR,
		OnyxRendering::Settings::EWrapMode::REPEAT,
		OnyxRendering::Settings::EWrapMode::REPEAT,
		false,
		false);
}

void OnyxCore::Managers::TextureManager::DestroyResource(OnyxRendering::Resources::Texture* p_resource)
{
	OnyxRendering::Resources::Loaders::TextureLoader::Destroy(p_resource);
}

void OnyxCore::Managers::TextureManager::ReloadResource(OnyxRendering::Resources::Texture* p_resource, const std::string& p_path)
{
	if (!p_resource) return;

	OnyxRendering::Resources::Loaders::TextureLoader::Reload(
		*p_resource,
		p_path,
		OnyxRendering::Settings::ETextureFilteringMode::LINEAR,
		OnyxRendering::Settings::ETextureFilteringMode::LINEAR,
		OnyxRendering::Settings::EWrapMode::REPEAT,
		OnyxRendering::Settings::EWrapMode::REPEAT,
		false);
}
