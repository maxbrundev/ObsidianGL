#pragma once

#include <array>
#include <string>

#include "OnyxCore/Managers/AResourceManager.h"
#include "OnyxRendering/Resources/Texture.h"
#include "OnyxRendering/Settings/ETextureFilteringMode.h"
#include "OnyxRendering/Settings/EWrapMode.h"

namespace OnyxCore::Managers
{
	class TextureManager : public AResourceManager<OnyxRendering::Resources::Texture>
	{
	public:
		TextureManager() = default;
		~TextureManager() override = default;

		OnyxRendering::Resources::Texture* LoadTexture(
			const std::string& p_path,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_flipVertically,
			bool p_generateMipmap);

		OnyxRendering::Resources::Texture* LoadCubemap(
			const std::array<std::string, 6>& p_facePaths,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap);

	protected:
		OnyxRendering::Resources::Texture* CreateResource(const std::string& p_path) override;
		void DestroyResource(OnyxRendering::Resources::Texture* p_resource) override;
		void ReloadResource(OnyxRendering::Resources::Texture* p_resource, const std::string& p_path) override;
	};
}
