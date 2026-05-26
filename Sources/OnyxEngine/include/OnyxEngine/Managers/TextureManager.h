#pragma once

#include "OnyxEngine/Managers/AResourceManager.h"
#include "OnyxEngine/Resources/Texture.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Managers
{
	class ONYXENGINE_API TextureManager : public AResourceManager<Resources::Texture>
	{
	public:
		TextureManager() = default;
		~TextureManager() override = default;

	protected:
		Resources::Texture* CreateResource(const std::string& p_path) override;
		void DestroyResource(Resources::Texture* p_resource) override;
		void ReloadResource(Resources::Texture* p_resource, const std::string& p_path) override;
	};
}
