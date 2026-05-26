#include "OnyxEngine/Managers/ShaderManager.h"

#include "OnyxEngine/Rendering/Driver.h"
#include "OnyxEngine/Resources/Loaders/ShaderLoader.h"

OnyxEngine::Managers::ShaderManager::ShaderManager(Rendering::Driver& p_driver) : m_driver(p_driver)
{
}

OnyxEngine::Resources::AShader* OnyxEngine::Managers::ShaderManager::CreateShaderFromSource(const std::string& p_id, const std::string& p_vertexSource, const std::string& p_fragmentSource)
{
	if (auto* existing = GetResource(p_id, false))
		return existing;

	auto* shader = Resources::Loaders::ShaderLoader::CreateFromSource(p_vertexSource, p_fragmentSource);

	if (!shader)
		return nullptr;

	return RegisterResource(p_id, shader);
}

OnyxEngine::Resources::AShader* OnyxEngine::Managers::ShaderManager::CreateResource(const std::string& p_path)
{
	return nullptr;
}

void OnyxEngine::Managers::ShaderManager::DestroyResource(Resources::AShader* p_resource)
{
	delete p_resource;
}

void OnyxEngine::Managers::ShaderManager::ReloadResource(Resources::AShader* p_resource, const std::string& p_path)
{
}
