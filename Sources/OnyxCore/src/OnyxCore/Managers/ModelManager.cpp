#include "OnyxCore/Managers/ModelManager.h"

#include "OnyxRendering/Resources/Loaders/ModelLoader.h"

OnyxRendering::Resources::Model* OnyxCore::Managers::ModelManager::CreateResource(const std::string& p_path)
{
	return OnyxRendering::Resources::Loaders::ModelLoader::Create(p_path);
}

void OnyxCore::Managers::ModelManager::DestroyResource(OnyxRendering::Resources::Model* p_resource)
{
	if (p_resource)
	{
		delete p_resource;
	}
}

void OnyxCore::Managers::ModelManager::ReloadResource(OnyxRendering::Resources::Model* p_resource, const std::string& p_path)
{
	if (p_resource)
	{
		OnyxRendering::Resources::Loaders::ModelLoader::Reload(*p_resource, p_path);
	}
}
