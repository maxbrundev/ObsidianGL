#pragma once

#include "OnyxCore/Managers/AResourceManager.h"
#include "OnyxRendering/Resources/Model.h"

namespace OnyxCore::Managers
{
	class ModelManager : public AResourceManager<OnyxRendering::Resources::Model>
	{
	public:
		ModelManager() = default;
		~ModelManager() override = default;

	protected:
		OnyxRendering::Resources::Model* CreateResource(const std::string& p_path) override;
		void DestroyResource(OnyxRendering::Resources::Model* p_resource) override;
		void ReloadResource(OnyxRendering::Resources::Model* p_resource, const std::string& p_path) override;
	};
}
