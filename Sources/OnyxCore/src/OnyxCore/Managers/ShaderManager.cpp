#include "OnyxCore/Managers/ShaderManager.h"

#include "OnyxRendering/Driver.h"
#include "OnyxRendering/Resources/Loaders/ShaderLoader.h"

OnyxCore::Managers::ShaderManager::ShaderManager(OnyxRendering::Driver& p_driver) : m_driver(p_driver)
{
}

OnyxRendering::Resources::AShader* OnyxCore::Managers::ShaderManager::CreateShaderFromSource(const std::string& p_id, const std::string& p_vertexSource, const std::string& p_fragmentSource)
{
	if (auto* existing = GetResource(p_id, false))
		return existing;

	auto* shader = OnyxRendering::Resources::Loaders::ShaderLoader::CreateFromSource(p_vertexSource, p_fragmentSource);

	if (!shader)
		return nullptr;

	return RegisterResource(p_id, shader);
}

OnyxRendering::Resources::AShader* OnyxCore::Managers::ShaderManager::CreateResource(const std::string& p_path)
{
	return OnyxRendering::Resources::Loaders::ShaderLoader::CreateFromFile(p_path);
}

void OnyxCore::Managers::ShaderManager::DestroyResource(OnyxRendering::Resources::AShader* p_resource)
{
	delete p_resource;
}

void OnyxCore::Managers::ShaderManager::ReloadResource(OnyxRendering::Resources::AShader* p_resource, const std::string& p_path)
{
}
