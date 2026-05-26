#pragma once

#include "OnyxEngine/Managers/AResourceManager.h"
#include "OnyxEngine/Resources/Model.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Managers
{
	class ONYXENGINE_API ModelManager : public AResourceManager<Resources::Model>
	{
	public:
		ModelManager() = default;
		~ModelManager() override = default;

	protected:
		Resources::Model* CreateResource(const std::string& p_path) override;
		void DestroyResource(Resources::Model* p_resource) override;
		void ReloadResource(Resources::Model* p_resource, const std::string& p_path) override;
	};
}
