#include "OnyxEngine/Managers/ModelManager.h"

#include "OnyxEngine/Resources/Loaders/ModelLoader.h"

OnyxEngine::Resources::Model* OnyxEngine::Managers::ModelManager::CreateResource(const std::string& p_path)
{
	return Resources::Loaders::ModelLoader::Create(p_path);
}

void OnyxEngine::Managers::ModelManager::DestroyResource(Resources::Model* p_resource)
{
	if (p_resource)
	{
		delete p_resource;
	}
}

void OnyxEngine::Managers::ModelManager::ReloadResource(Resources::Model* p_resource, const std::string& p_path)
{
	if (p_resource)
	{
		Resources::Loaders::ModelLoader::Reload(*p_resource, p_path);
	}
}
